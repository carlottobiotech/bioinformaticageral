#!/usr/bin/env bash
set -euo pipefail
mkdir -p raw prep
curl -fL "https://files.rcsb.org/download/7QAV.pdb" -o raw/7QAV.pdb
curl -fL "https://models.rcsb.org/v1/7QAV/ligand?auth_comp_id=XBH&auth_asym_id=A&auth_seq_id=401&encoding=sdf" -o prep/ligand_XBH_A_rcsb.sdf

python3 -c '
atoms = [line[:16] + " " + line[17:] for line in open("raw/7QAV.pdb") if line[:6].strip() == "ATOM" and line[16] in (" ", "A") and line[21] == "A"]
with open("prep/receptor_A_ter.pdb", "w") as out:
    prev = None
    for l in atoms:
        r = int(l[22:26])
        if prev is not None and r - prev > 1: out.write("TER\n")
        prev = r; out.write(l)
    out.write("END\n")
'
pdbfixer prep/receptor_A_ter.pdb --add-atoms=all --ph=7.4 --output=prep/receptor_A_fixed.pdb
python3 -c '
from rdkit import Chem
mol = Chem.SDMolSupplier("prep/ligand_XBH_A_rcsb.sdf", removeHs=False)[0]
Chem.MolToMolFile(Chem.AddHs(mol, addCoords=True), "prep/ligand_crystal.sdf")
'
mk_prepare_receptor.py -i prep/receptor_A_fixed.pdb -o prep/receptor_rigid -p -v --box_center -34.782 -25.987 2.779 --box_size 20 20 20
mk_prepare_receptor.py -i prep/receptor_A_fixed.pdb -o prep/receptor_flex -p -v --box_center -34.782 -25.987 2.779 --box_size 20 20 20 -f A:258
mk_prepare_ligand.py -i prep/ligand_crystal.sdf -o prep/ligand_flex.pdbqt
mk_prepare_ligand.py -i prep/ligand_crystal.sdf -o prep/ligand_rigid.pdbqt --rigidify_bonds_smarts "[!#1]~[!#1]" --rigidify_bonds_indices 1 2
