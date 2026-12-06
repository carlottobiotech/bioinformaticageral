#!/usr/bin/env bash
set -euo pipefail
for score in vina vinardo; do
  for lig in rigid flex; do
    outdir="docking/${score}_${lig}"
    mkdir -p "$outdir"
    for rep in 1 2 3 4 5; do
      vina --receptor prep/receptor_rigid.pdbqt --ligand "prep/ligand_${lig}.pdbqt" \
        --config prep/receptor_rigid.box.txt --scoring "$score" --exhaustiveness 32 \
        --num_modes 10 --energy_range 5 --out "${outdir}/rep_${rep}.pdbqt" > "${outdir}/rep_${rep}.log"
      mk_export.py "${outdir}/rep_${rep}.pdbqt" -s "${outdir}/rep_${rep}.sdf"
    done
  done
done

mkdir -p docking/flex_Tyr258
for rep in 1 2 3 4 5; do
  vina --receptor prep/receptor_flex_rigid.pdbqt --flex prep/receptor_flex_flex.pdbqt \
    --ligand prep/ligand_flex.pdbqt --config prep/receptor_flex.box.txt --scoring vina \
    --exhaustiveness 32 --num_modes 10 --energy_range 5 \
    --out "docking/flex_Tyr258/rep_${rep}.pdbqt" > "docking/flex_Tyr258/rep_${rep}.log"
  mk_export.py "docking/flex_Tyr258/rep_${rep}.pdbqt" -s "docking/flex_Tyr258/rep_${rep}.sdf"
done
