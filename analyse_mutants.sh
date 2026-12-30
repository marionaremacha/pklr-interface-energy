#!/bin/bash
# analyse_mutants.sh
# Interaction energy of every model produced by BuildModel.
#
# BuildModel writes, for each mutation i and each run j:
#    2vgb_AB_Repair_i_j.pdb        the mutant
#    WT_2vgb_AB_Repair_i_j.pdb     the wild type optimised the same way
#
# Running AnalyseComplex on both gives the effect of the mutation on the
# BINDING energy, which is what the project asks for, rather than on the
# folding of the whole complex.

FX=$HOME/pklr_project/foldx/foldx_20261231
cd ~/pklr_project/foldx/run || exit 1

MUT_NAMES=("K465A" "V454A" "I457A" "M568A" "L551A")

get_interaction () {
    $FX --command=AnalyseComplex --pdb="$1" 2>/dev/null \
      | awk '/interaction between A and B/{f=1} f && /^Total/{print $3; exit}'
}

printf "%-8s %-6s %12s %12s %10s\n" "mutation" "run" "mutant" "wildtype" "ddG"
echo "---------------------------------------------------------"

for i in 1 2 3 4 5; do
    name=${MUT_NAMES[$((i-1))]}
    sum=0
    n=0
    for j in 0 1 2 3 4; do
        m=$(get_interaction "2vgb_AB_Repair_${i}_${j}.pdb")
        w=$(get_interaction "WT_2vgb_AB_Repair_${i}_${j}.pdb")
        [ -z "$m" ] || [ -z "$w" ] && continue
        d=$(python -c "print(f'{$m - $w:.3f}')")
        printf "%-8s %-6s %12s %12s %10s\n" "$name" "$j" "$m" "$w" "$d"
        sum=$(python -c "print($sum + $d)")
        n=$((n+1))
    done
    if [ "$n" -gt 0 ]; then
        avg=$(python -c "print(f'{$sum / $n:.3f}')")
        echo "---> $name  mean ddG(binding) = $avg kcal/mol   ($n runs)"
    fi
    echo
done
