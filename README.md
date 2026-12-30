# Energy analysis of the protein-protein interfaces of PKLR (2VGB)

Biophysics energy analysis project, 2026-27.
Human erythrocyte pyruvate kinase, PDB entry **2VGB**. The A-B interface is
analysed in full; the A-C interface is measured for comparison.

## Repository layout

| folder | contents |
|---|---|
| (root) | the pipeline scripts |
| `data/` | prepared structure, PDBQT and van der Waals parameters |
| `results/` | per-residue energies and alanine scanning, as CSV |
| `figures/` | the eight figures used in the report |
| `foldx/` | FoldX outputs, with the per-run files in `per_run_outputs.zip` |

## Scripts

| file | what it does |
|---|---|
| `analysis.py` | interface detection, interaction energy and alanine scanning |
| `forcefield.py` | reads the vdw and solvation parameters (from the course repository) |
| `plots.py` | the four result figures |
| `run_variant.sh` | builds a sequence variant and re-evaluates the interface |
| `figures.pml` | the four PyMOL images |
| `contacts.pml` | lists the polar and hydrophobic contacts with distances |
| `individual_list.txt` | the FoldX mutation list |
| `analyse_mutants.sh` | binding ddG of the FoldX mutants |

## Requirements

```bash
conda create -n biophysics -c conda-forge -c bioconda -c salilab \
  python=3.10 biopython biobb_structure_checking=3.16.4 modeller \
  gromacs biobb_gromacs jupyterlab matplotlib pymol-open-source
```

NACCESS is built from the course repository (`csh install.scr`, needs
gfortran). FoldX 5.1 requires a separate academic licence and is not
redistributed here.

## How to reproduce

```bash
# 1. structure setup: run 2vgb_check_setup.ipynb from the course repository
#    with the add_hydrogen cells uncommented, which writes
#    2vgb_fixed.pdb, 2vgb_fixed_noH.pdb, 2vgb_fixed.gro and 2vgb_fixed.top.zip

# 2. force field parameters
unzip 2vgb_fixed.top.zip
gmx dump -p p2g.top > 2vgb_topology.txt
python prepare_files_from_gromacs.py --output_prefix 2vgb_amberff \
       2vgb_topology.txt 2vgb_fixed.gro

# 3. interaction energy and alanine scanning
NAC=path/to/NACCESS/naccess
python analysis.py --vdw data/2vgb_amberff.vdwprm --naccess $NAC \
       --ch1 A --ch2 B --dist 6.0 --check data/2vgb_amberff.pdbqt

# the second interface
python analysis.py --vdw data/2vgb_amberff.vdwprm --naccess $NAC \
       --ch1 A --ch2 C --dist 6.0 data/2vgb_amberff.pdbqt

# cut-off validation
for d in 4.0 8.0 0; do
  python analysis.py --vdw data/2vgb_amberff.vdwprm --naccess $NAC \
         --ch1 A --ch2 B --dist $d --prefix AB_d$d data/2vgb_amberff.pdbqt
done

# 4. figures
python plots.py --energies results/AB_energies.csv
pymol -cq figures.pml
pymol -cq contacts.pml

# 5. sequence variants
bash run_variant.sh R569Q "A:Arg569Gln,B:Arg569Gln"
bash run_variant.sh N566K "A:Asn566Lys,B:Asn566Lys"

# 6. FoldX
foldx --command=RepairPDB --pdb=2vgb_AB.pdb
foldx --command=AnalyseComplex --pdb=2vgb_AB_Repair.pdb
foldx --command=BuildModel --mutant-file=individual_list.txt \
      --pdb=2vgb_AB_Repair.pdb --numberOfRuns=5
bash analyse_mutants.sh
```

## Three things worth knowing about the code

**The totals are not the sum of the per-residue values.** Each residue's
energy is its interaction with the whole other chain, so adding the values
over the residues of both chains counts every atom pair twice. `analysis.py`
halves the electrostatic and van der Waals sums to obtain the interaction
energy, and leaves the solvation term as it is, because each residue
contributes its own buried surface only once. Both numbers are printed.

**The van der Waals parameters are combined geometrically**, following the
Good-Hope rules derived in the course document on combination rules:

```
eps_ij = sqrt(eps_i * eps_j)      sigma_ij = sqrt(sigma_i * sigma_j)
```

so that `sigma_ij^12 = (sigma_i * sigma_j)^6` and
`sigma_ij^6 = (sigma_i * sigma_j)^3`. The arithmetic (Lorentz-Berthelot)
rule for sigma gives a different interaction energy for the same structure.

**The Mehler-Solmajer dielectric uses a plus sign:**

```
eps(r) = 86.9525 / (1 + 7.7839 * exp(-0.3153 * r)) - 8.5525
```

With a minus sign the function becomes negative below about 6.5 A and has a
singularity there. The plus sign gives the curve shown in the project
statement, rising from about 1.4 at contact distance to about 78 in bulk
water.

## Checking the implementation

`analysis.py --check` evaluates one residue twice, once with an explicit
atom-pair loop using the equations as written and once with the vectorised
version used for the full calculation, and prints both. They agree to six
decimal places.
