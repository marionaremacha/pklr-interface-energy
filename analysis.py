#!/usr/bin/env python
"""
analysis.py

Energy analysis of the protein-protein interfaces of human erythrocyte
pyruvate kinase (PDB 2vgb).

Interaction energy between two chains of a complex:

    dG(A-B) = dGelec(A-B) + dGvdw(A-B) + dGsolv(AB) - dGsolv(A) - dGsolv(B)

Structure loading and parameter assignment follow basic_setup.py.
The energy functions follow the equations of the project statement and the
Good-Hope combination rules for the Lennard-Jones parameters.

Usage:
    python analysis.py --vdw 2vgb_amberff.vdwprm \
        --naccess ../NACCESS/naccess \
        --ch1 A --ch2 B --dist 6.0 \
        2vgb_amberff.pdbqt
"""

import argparse
import copy
import csv
import math
import os
import sys

import numpy as np

from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.NACCESS import NACCESS_atomic
from Bio.PDB.NeighborSearch import NeighborSearch

from forcefield import VdwParamset

COULOMB_K = 332.16          # kcal/mol * A / e^2

# Atoms kept when a residue is mutated to Ala. The Ala side chain is only CB,
# so every atom beyond CB disappears. Gly has no CB and is skipped instead.
ALA_ATOMS = {
    'N', 'H', 'H1', 'H2', 'H3', 'CA', 'HA', 'HA1', 'HA2', 'HA3',
    'C', 'O', 'OXT', 'CB', 'HB', 'HB1', 'HB2', 'HB3',
}


# --------------------------------------------------------------- energies
def mh_diel(r):
    """
    Mehler-Solmajer distance dependent dielectric. Accepts a float or a
    NumPy array.

    With the plus sign in the denominator the function goes from about 1.4 at
    contact distance to about 78 at long distance, which is the curve shown
    in the project statement. A minus sign makes it negative at short range
    and produces a singularity near 6.5 A.
    """
    if isinstance(r, np.ndarray):
        return 86.9525 / (1 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525
    return 86.9525 / (1 + 7.7839 * math.exp(-0.3153 * r)) - 8.5525


def elec_int(at1, at2, r):
    """Electrostatic interaction energy between two atoms, kcal/mol."""
    return COULOMB_K * at1.xtra['charge'] * at2.xtra['charge'] / mh_diel(r) / r


def vdw_int(at1, at2, r):
    """
    Lennard-Jones interaction energy between two atoms, kcal/mol.

    Good-Hope combination rules: eps_ij = sqrt(eps_i*eps_j) and
    sigma_ij = sqrt(sigma_i*sigma_j), so that sigma_ij^12 = (sig_i*sig_j)^6
    and sigma_ij^6 = (sig_i*sig_j)^3.
    """
    eps12 = math.sqrt(at1.xtra['vdw'].eps * at2.xtra['vdw'].eps)
    sig12_2 = at1.xtra['vdw'].sig * at2.xtra['vdw'].sig
    return 4 * eps12 * (sig12_2 ** 6 / r ** 12 - sig12_2 ** 3 / r ** 6)


# ----------------------------------------------- vectorised version of both
def chain_arrays(model, chain_id):
    """Coordinates, charges and vdw parameters of a chain, as NumPy arrays."""
    coords, q, eps, sig = [], [], [], []
    for at in model[chain_id].get_atoms():
        coords.append(at.coord)
        q.append(at.xtra['charge'])
        eps.append(at.xtra['vdw'].eps)
        sig.append(at.xtra['vdw'].sig)
    return {
        'coords': np.asarray(coords, dtype=float),
        'q': np.asarray(q, dtype=float),
        'eps': np.asarray(eps, dtype=float),
        'sig': np.asarray(sig, dtype=float),
    }


def calc_int_energies(res, other):
    """
    Interaction energy of one residue against all atoms of the other chain.

    Returns elec, elec_ala, vdw, vdw_ala. The '_ala' values add up only the
    atoms that remain after a mutation to Ala, so the alanine scanning needs
    no extra calculation.

    This is the same sum as looping with elec_int() and vdw_int() over every
    atom pair, written with NumPy so that it runs in seconds instead of
    minutes. Use --check to verify that both give the same number.
    """
    coords, q, eps, sig, ala = [], [], [], [], []
    for at in res.get_atoms():
        coords.append(at.coord)
        q.append(at.xtra['charge'])
        eps.append(at.xtra['vdw'].eps)
        sig.append(at.xtra['vdw'].sig)
        ala.append(at.id in ALA_ATOMS)

    coords = np.asarray(coords, dtype=float)
    q = np.asarray(q, dtype=float)
    eps = np.asarray(eps, dtype=float)
    sig = np.asarray(sig, dtype=float)
    ala = np.asarray(ala, dtype=bool)

    diff = coords[:, None, :] - other['coords'][None, :, :]
    r = np.sqrt((diff * diff).sum(axis=2))

    e = COULOMB_K * (q[:, None] * other['q'][None, :]) / (mh_diel(r) * r)

    eps12 = np.sqrt(eps[:, None] * other['eps'][None, :])
    sig12_2 = sig[:, None] * other['sig'][None, :]
    v = 4.0 * eps12 * (sig12_2 ** 6 / r ** 12 - sig12_2 ** 3 / r ** 6)

    return (float(e.sum()), float(e[ala].sum()),
            float(v.sum()), float(v[ala].sum()))


def calc_int_energies_slow(res, model, own_chain_id):
    """Explicit atom-pair loop, used by --check to validate the fast version."""
    elec = vdw = 0.0
    for at1 in res.get_atoms():
        for ch in model:
            if ch.id == own_chain_id:
                continue
            for at2 in ch.get_atoms():
                r = at1 - at2
                elec += elec_int(at1, at2, r)
                vdw += vdw_int(at1, at2, r)
    return elec, vdw


def calc_solvation(res, key='EXP_NACCESS'):
    """
    Surface based solvation energy of one residue: sum of sigma_i * ASA_i.
    Returns the whole residue and the Ala atoms only.
    """
    solv = solv_ala = 0.0
    for at in res.get_atoms():
        if key not in at.xtra:
            continue
        s = float(at.xtra[key]) * at.xtra['vdw'].fsrf
        solv += s
        if at.id in ALA_ATOMS:
            solv_ala += s
    return solv, solv_ala


# -------------------------------------------------------------- interface
def get_interface(model, dist, chains):
    """
    Interface residues: residues with at least one heavy atom closer than
    dist to a heavy atom of the other chain.
    """
    select_ats = [at for at in model.get_atoms()
                  if at.element != 'H'
                  and not at.id.startswith('H')
                  and at.get_parent().get_parent().id in chains]
    nbsearch = NeighborSearch(select_ats)

    interface = {ch: set() for ch in chains}
    for at1, at2 in nbsearch.search_all(dist):
        res1, res2 = at1.get_parent(), at2.get_parent()
        ch1, ch2 = res1.get_parent(), res2.get_parent()
        if ch1 is not ch2:
            interface[ch1.id].add(res1)
            interface[ch2.id].add(res2)
    return interface


# ------------------------------------------------------------------ setup
def load_system(pdbqt_path, vdwprm_path):
    """
    Load the structure and assign charge, atom type and vdw parameters.
    Same procedure as basic_setup.py.
    """
    ff_params = VdwParamset(vdwprm_path)
    print(f"Parameters file: {vdwprm_path} ({ff_params.ntypes} atom types)")

    parser = PDBParser(PERMISSIVE=1, QUIET=True)
    st = parser.get_structure('STR', pdbqt_path)

    # charges and atom types come from the extra columns of the PDBQT
    params = [{}]
    with open(pdbqt_path) as fh:
        for line in fh:
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            params.append({'charge': line[69:76],
                           'type': line[77:].strip()})

    # renumber atoms so that the serial number indexes the params list
    for i, at in enumerate(st.get_atoms(), start=1):
        at.serial_number = i

    total_charge = 0.0
    for at in st.get_atoms():
        p = params[at.serial_number]
        at.xtra['atom_type'] = p['type']
        at.xtra['charge'] = float(p['charge'])
        at.xtra['vdw'] = ff_params.at_types[at.xtra['atom_type']]
        total_charge += at.xtra['charge']

    print(f"Structure: {pdbqt_path}")
    print(f"Chains: {', '.join(ch.id for ch in st[0])}")
    print(f"Total charge: {total_charge:8.2f}")
    return st


def asa_of_chains(st, chains, naccess_bin):
    """
    Run NACCESS on a structure containing only the given chains and return
    {(chain, resid, atom_name): ASA}.
    """
    st2 = copy.deepcopy(st)
    for ch in list(st2[0]):
        if ch.id not in chains:
            st2[0].detach_child(ch.id)

    NACCESS_atomic(st2[0], naccess_binary=naccess_bin)

    asa = {}
    for at in st2.get_atoms():
        if 'EXP_NACCESS' not in at.xtra:
            continue
        res = at.get_parent()
        asa[(res.get_parent().id, res.id, at.id)] = at.xtra['EXP_NACCESS']
    return asa


def put_asa(st, asa, key):
    """Copy ASA values back into the main structure under xtra[key]."""
    n = 0
    for at in st.get_atoms():
        res = at.get_parent()
        k = (res.get_parent().id, res.id, at.id)
        if k in asa:
            at.xtra[key] = asa[k]
            n += 1
    return n


# ------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(
        prog='analysis',
        description='Interaction energy between two chains of a complex')
    ap.add_argument('pdbqt_file', help='input PDBQT')
    ap.add_argument('--vdw', dest='vdwprm_file', required=True,
                    help='vdw parameters file')
    ap.add_argument('--naccess', dest='naccess_bin', required=True,
                    help='path to the naccess binary')
    ap.add_argument('--ch1', default='A')
    ap.add_argument('--ch2', default='B')
    ap.add_argument('--dist', type=float, default=6.0,
                    help='interface cut-off in A; 0 uses all residues')
    ap.add_argument('--prefix', default=None,
                    help='prefix for the output csv files')
    ap.add_argument('--check', action='store_true',
                    help='validate the fast energy routine against the '
                         'explicit atom-pair loop on one residue')
    args = ap.parse_args()

    ch1, ch2 = args.ch1, args.ch2
    prefix = args.prefix or f'{ch1}{ch2}'

    st = load_system(args.pdbqt_file, args.vdwprm_file)

    # keep only the two chains of interest: the complex is the A-B dimer
    for ch in list(st[0]):
        if ch.id not in (ch1, ch2):
            st[0].detach_child(ch.id)
    print(f"Working on the {ch1}-{ch2} complex")

    print("Running NACCESS on the complex ...")
    put_asa(st, asa_of_chains(st, (ch1, ch2), args.naccess_bin), 'ASA_AB')
    for chid in (ch1, ch2):
        print(f"Running NACCESS on chain {chid} alone ...")
        put_asa(st, asa_of_chains(st, (chid,), args.naccess_bin),
                f'ASA_{chid}')

    if args.dist > 0:
        interface = get_interface(st[0], args.dist, (ch1, ch2))
        print(f"Interface at {args.dist} A: "
              f"{len(interface[ch1])} residues in {ch1}, "
              f"{len(interface[ch2])} residues in {ch2}")
    else:
        interface = None
        print("Using all residues of both chains")

    arrays = {c: chain_arrays(st[0], c) for c in (ch1, ch2)}
    other_of = {ch1: arrays[ch2], ch2: arrays[ch1]}

    if args.check:
        res = next(iter(st[0][ch1].get_residues()))
        fast = calc_int_energies(res, other_of[ch1])
        slow = calc_int_energies_slow(res, st[0], ch1)
        print(f"\nCheck on {res.get_resname()} {ch1}{res.id[1]}:")
        print(f"  fast: elec {fast[0]:12.6f}   vdw {fast[2]:12.6f}")
        print(f"  loop: elec {slow[0]:12.6f}   vdw {slow[1]:12.6f}\n")

    tot_elec = tot_vdw = tot_solv_ab = 0.0
    tot_solv_mon = {ch1: 0.0, ch2: 0.0}
    rows = []

    print("Computing interaction energies ...")
    for ch in st[0]:
        for res in ch.get_residues():
            if interface is not None and res not in interface[ch.id]:
                continue

            elec, elec_ala, vdw, vdw_ala = calc_int_energies(
                res, other_of[ch.id])
            solv_ab, solv_ab_ala = calc_solvation(res, 'ASA_AB')
            solv_x, solv_x_ala = calc_solvation(res, f'ASA_{ch.id}')

            tot_elec += elec
            tot_vdw += vdw
            tot_solv_ab += solv_ab
            tot_solv_mon[ch.id] += solv_x

            # ddG of the mutation to Ala
            if res.get_resname() in ('ALA', 'GLY'):
                ddg = 0.0
            else:
                ddg = ((elec_ala - elec) + (vdw_ala - vdw)
                       + (solv_ab_ala - solv_ab) - (solv_x_ala - solv_x))

            rows.append({
                'chain': ch.id,
                'resnum': res.id[1],
                'resname': res.get_resname(),
                'elec': elec,
                'vdw': vdw,
                'solvAB': solv_ab,
                'solvX': solv_x,
                'total': elec + vdw + solv_ab - solv_x,
                'ddG_ala': ddg,
            })

    # Each residue's energy above is its interaction with the WHOLE other
    # chain, so looping over the residues of both chains adds every atom
    # pair twice. The pair terms are therefore halved to obtain the
    # interaction energy of the complex, in which each pair counts once.
    # The solvation term is not affected: every residue contributes its own
    # buried surface exactly once.
    elec_pairs = tot_elec / 2.0
    vdw_pairs = tot_vdw / 2.0
    solv_term = tot_solv_ab - tot_solv_mon[ch1] - tot_solv_mon[ch2]
    total = elec_pairs + vdw_pairs + solv_term

    print(f"\nInteraction energy {ch1}-{ch2}            (kcal/mol)")
    print(f"  Sum over residues, electrostatic : {tot_elec:12.3f}  (pairs twice)")
    print(f"  Sum over residues, van der Waals : {tot_vdw:12.3f}  (pairs twice)")
    print(f"  ----------------------------------------------")
    print(f"  dG electrostatic           : {elec_pairs:12.3f}")
    print(f"  dG van der Waals           : {vdw_pairs:12.3f}")
    print(f"  Solvation complex {ch1}{ch2}       : {tot_solv_ab:12.3f}")
    print(f"  Solvation chain {ch1}          : {tot_solv_mon[ch1]:12.3f}")
    print(f"  Solvation chain {ch2}          : {tot_solv_mon[ch2]:12.3f}")
    print(f"  dG solvation               : {solv_term:12.3f}")
    print(f"  ----------------------------------------------")
    print(f"  dG interaction             : {total:12.3f}")

    out_e = f'{prefix}_energies.csv'
    with open(out_e, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=[
            'chain', 'resnum', 'resname', 'elec', 'vdw',
            'solvAB', 'solvX', 'total', 'ddG_ala'])
        w.writeheader()
        for row in sorted(rows, key=lambda r: r['total']):
            w.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v)
                        for k, v in row.items()})
    print(f"\nPer-residue energies written to {out_e}")

    out_a = f'{prefix}_ala_scanning.csv'
    with open(out_a, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['chain', 'resnum', 'resname', 'ddG_kcal_mol'])
        for row in sorted(rows, key=lambda r: -r['ddG_ala']):
            w.writerow([row['chain'], row['resnum'], row['resname'],
                        f"{row['ddG_ala']:.4f}"])
    print(f"Alanine scanning written to {out_a}")

    print("\nTen most favourable residues (kcal/mol):")
    print(f"{'residue':>12} {'elec':>9} {'vdw':>9} {'solvAB':>9} "
          f"{'solvX':>9} {'total':>9} {'ddG Ala':>9}")
    for row in sorted(rows, key=lambda r: r['total'])[:10]:
        label = f"{row['resname']} {row['chain']}{row['resnum']}"
        print(f"{label:>12} {row['elec']:9.2f} {row['vdw']:9.2f} "
              f"{row['solvAB']:9.2f} {row['solvX']:9.2f} "
              f"{row['total']:9.2f} {row['ddG_ala']:9.2f}")


if __name__ == '__main__':
    main()
