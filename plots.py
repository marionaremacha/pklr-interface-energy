#!/usr/bin/env python
"""
plots.py
Figures for the PKLR energy analysis report.

Reads the CSV written by analysis.py, whose columns are
chain, resnum, resname, elec, vdw, solvAB, solvX, total, ddG_ala

    python plots.py --energies AB_energies.csv
"""

import argparse
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read_rows(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            for k in ('elec', 'vdw', 'solvAB', 'solvX', 'total', 'ddG_ala'):
                r[k] = float(r[k])
            r['resnum'] = int(r['resnum'])
            r['solv'] = r['solvAB'] - r['solvX']
            r['label'] = f"{r['resname']}{r['resnum']}"
            rows.append(r)
    return rows


def plot_per_residue(rows, out):
    """Total interaction energy of each residue, along the sequence."""
    chains = sorted({r['chain'] for r in rows})
    fig, axes = plt.subplots(len(chains), 1, figsize=(13, 3.2 * len(chains)),
                             squeeze=False)
    for ax, ch in zip(axes[:, 0], chains):
        sub = sorted([r for r in rows if r['chain'] == ch],
                     key=lambda r: r['resnum'])
        vals = [r['total'] for r in sub]
        colors = ['crimson' if v < -5 else 'steelblue' for v in vals]
        ax.bar(range(len(sub)), vals, color=colors)
        ax.set_xticks(range(len(sub)))
        ax.set_xticklabels([r['label'] for r in sub], rotation=90, fontsize=7)
        ax.axhline(0, color='black', lw=0.8)
        ax.set_ylabel('dG (kcal/mol)')
        ax.set_title(f'Chain {ch}: interaction energy per interface residue')
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    print('written', out)


def plot_components(rows, out, top=25):
    """Electrostatic, vdw and solvation of the most relevant residues."""
    sub = sorted(rows, key=lambda r: r['total'])[:top]
    x = np.arange(len(sub))
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.bar(x - 0.26, [r['elec'] for r in sub], 0.26, label='electrostatic')
    ax.bar(x, [r['vdw'] for r in sub], 0.26, label='van der Waals')
    ax.bar(x + 0.26, [r['solv'] for r in sub], 0.26, label='solvation')
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['label']}{r['chain']}" for r in sub],
                       rotation=90, fontsize=8)
    ax.axhline(0, color='black', lw=0.8)
    ax.set_ylabel('energy (kcal/mol)')
    ax.set_title(f'Energy components of the {top} most relevant residues')
    ax.legend()
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    print('written', out)


def plot_ala(rows, out, top=30):
    """Alanine scanning, sorted, hot spots in red."""
    sub = sorted(rows, key=lambda r: -r['ddG_ala'])[:top]
    vals = [r['ddG_ala'] for r in sub]
    colors = ['crimson' if v > 2 else 'grey' for v in vals]
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.bar(range(len(sub)), vals, color=colors)
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels([f"{r['label']}{r['chain']}" for r in sub],
                       rotation=90, fontsize=8)
    ax.axhline(0, color='black', lw=0.8)
    ax.axhline(2, color='crimson', lw=0.8, ls='--')
    ax.set_ylabel('ddG (kcal/mol)')
    ax.set_title('Alanine scanning of the interface '
                 '(red: ddG above 2 kcal/mol)')
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    print('written', out)


def plot_correlation(rows, out):
    """Direct interaction energy against the Ala scanning ddG."""
    sub = [r for r in rows if r['resname'] not in ('ALA', 'GLY')]
    x = [r['total'] for r in sub]
    y = [r['ddG_ala'] for r in sub]
    r_coef = np.corrcoef(x, y)[0, 1]

    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(x, y, s=20, alpha=0.75)
    for row in sorted(sub, key=lambda r: -r['ddG_ala'])[:6]:
        ax.annotate(f"{row['label']}{row['chain']}",
                    (row['total'], row['ddG_ala']),
                    fontsize=7, xytext=(3, 3), textcoords='offset points')
    ax.set_xlabel('direct interaction energy (kcal/mol)')
    ax.set_ylabel('alanine scanning ddG (kcal/mol)')
    ax.set_title(f'Direct energy vs alanine scanning (r = {r_coef:.2f})')
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    print('written', out, ' Pearson r =', round(float(r_coef), 3))
    return r_coef


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--energies', required=True)
    args = ap.parse_args()

    rows = read_rows(args.energies)
    print(f'{len(rows)} residues read from {args.energies}')

    plot_per_residue(rows, 'fig_per_residue.png')
    plot_components(rows, 'fig_components.png')
    plot_ala(rows, 'fig_ala_scanning.png')
    plot_correlation(rows, 'fig_correlation.png')

    hot = [r for r in rows if r['ddG_ala'] > 2]
    print(f'\nHot spots (ddG above 2 kcal/mol): {len(hot)}')
    for r in sorted(hot, key=lambda r: -r['ddG_ala']):
        print(f"  {r['resname']} {r['chain']}{r['resnum']}: "
              f"ddG {r['ddG_ala']:+6.2f}   dG {r['total']:+7.2f}")


if __name__ == '__main__':
    main()
