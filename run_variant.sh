#!/bin/bash
# run_variant.sh
# Build a PKLR sequence variant and re-evaluate the A-B interaction energy.
#
#   bash run_variant.sh R569Q "A:Arg569Gln,B:Arg569Gln"
#
# The mutation is applied to both chains so that the two-fold symmetry of
# the interface is preserved, as the FoldX session asks.

set -e

TAG=$1
MUT=$2

if [ -z "$TAG" ] || [ -z "$MUT" ]; then
    echo "usage: bash run_variant.sh TAG MUTATION_LIST"
    echo "   eg: bash run_variant.sh R569Q \"A:Arg569Gln,B:Arg569Gln\""
    exit 1
fi

BASE=2vgb_fixed_noH.pdb
NAC=$HOME/pklr_project/BioPhysics/Energy_analysis_project/NACCESS/naccess

echo "=============================================================="
echo " Variant $TAG   mutations: $MUT"
echo "=============================================================="

echo "--- 1. building the mutant side chains"
check_structure -i $BASE -o ${TAG}.pdb mutateside --mut "$MUT"

echo "--- 2. fixing cap atom names"
sed -e 's/ CA  ACE/ CH3 ACE/' -e 's/ CA  NME/ CH3 NME/' \
    ${TAG}.pdb > ${TAG}_corrected.pdb

echo "--- 3. topology with amber99sb-ildn"
gmx -nobackup -nocopyright pdb2gmx -f ${TAG}_corrected.pdb \
    -o ${TAG}.gro -p ${TAG}.top -i ${TAG}_posre.itp \
    -water spce -ff amber99sb-ildn -ignh

echo "--- 4. plain text topology"
gmx -nobackup -nocopyright dump -p ${TAG}.top > ${TAG}_topology.txt

echo "--- 5. parameters and pdbqt"
python ../prepare_files_from_gromacs.py --output_prefix ${TAG}_amberff \
    ${TAG}_topology.txt ${TAG}.gro

echo "--- 6. interaction energy"
python analysis.py --vdw ${TAG}_amberff.vdwprm --naccess $NAC \
    --ch1 A --ch2 B --dist 6.0 --prefix ${TAG} ${TAG}_amberff.pdbqt

echo
echo "Done. Results in ${TAG}_energies.csv and ${TAG}_ala_scanning.csv"
