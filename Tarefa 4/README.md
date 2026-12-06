# Projeto de Docking Molecular: Inibidores de PqsR (MvfR) em *Pseudomonas aeruginosa*

Repositório destinado ao pipeline completo e reprodutível de modelagem estrutural e *redocking* molecular. O objetivo foi validar os protocolos computacionais no domínio de ligação a ligantes (LBD) do regulador transcricional **PqsR** (*MvfR*), avaliando o impacto das funções de escore (`vina` vs. `vinardo`), da flexibilidade torsional do ligante (`TORSDOF 0` vs. `TORSDOF 6`) e da flexibilidade de cadeia lateral do receptor (`Tyr258`) na recuperação da pose bioativa experimental.

## 1. Metadados do Projeto

- **Base de Dados:** RCSB Protein Data Bank (`PDB 7QAV`, resolução **2,65 Å**, difração de raios X) e UniProt (`Q9I4X3`).
- **Tipo de Dados:** Estrutura cristalográfica tridimensional de complexo proteína-ligante (domínio LBD de PqsR co-cristalizado com o antagonista não-covalente tiazol-aminopiridínico **`XBH`**).
- **Organismo:** *Pseudomonas aeruginosa* (cepa de referência PAO1).
- **Desenho Experimental:** 5 condições experimentais avaliadas em **5 repetições estocásticas independentes** cada (totalizando **25 execuções** e 250 modos conformacionais analisados): `vina_rigid`, `vina_flex`, `vinardo_rigid`, `vinardo_flex` e `flex_Tyr258` (`Tyr258` flexível + ligante flexível).

## 2. Preparação do Ambiente e Aquisição de Dados

```bash
conda env create -f environment.yml
conda activate docking_env
mkdir -p raw prep docking results scripts

curl -fL "[https://files.rcsb.org/download/7QAV.pdb](https://files.rcsb.org/download/7QAV.pdb)" -o raw/7QAV.pdb
curl -fL "[https://models.rcsb.org/v1/7QAV/ligand?auth_comp_id=XBH&auth_asym_id=A&auth_seq_id=401&encoding=sdf](https://models.rcsb.org/v1/7QAV/ligand?auth_comp_id=XBH&auth_asym_id=A&auth_seq_id=401&encoding=sdf)" \
  -o prep/ligand_XBH_A_rcsb.sdf
```

## 3. Saneamento Estrutural e Preparação dos Ficheiros PDBQT

```bash
pdbfixer prep/receptor_A_ter.pdb --add-atoms=all --ph=7.4 --output=prep/receptor_A_fixed.pdb

mk_prepare_receptor.py -i prep/receptor_A_fixed.pdb -o prep/receptor_rigid -p -v \
  --box_center -34.782 -25.987 2.779 --box_size 20 20 20

mk_prepare_receptor.py -i prep/receptor_A_fixed.pdb -o prep/receptor_flex -p -v \
  --box_center -34.782 -25.987 2.779 --box_size 20 20 20 -f A:258

mk_prepare_ligand.py -i prep/ligand_crystal.sdf -o prep/ligand_flex.pdbqt
mk_prepare_ligand.py -i prep/ligand_crystal.sdf -o prep/ligand_rigid.pdbqt \
  --rigidify_bonds_smarts "[!#1]~[!#1]" --rigidify_bonds_indices 1 2
```

## 4. Execução do Redocking Estocástico (AutoDock Vina 1.2.7)

```bash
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
```

## 5. Cálculo de RMSD com Simetria Molecular e Estatística

Cálculo do **RMSD *in-place*** (sem alinhamento sobre o ligante, considerando apenas átomos pesados e simetria molecular via **`spyrmsd`**) e exportação de `todas_as_poses_rmsd.csv`, `resumo_condicoes.csv` e `ranking_recuperacao.csv`:

```python
import pandas as pd
from rdkit import Chem
from spyrmsd import molecule, rmsd

ref_rdkit = Chem.SDMolSupplier("prep/ligand_crystal.sdf", removeHs=True)[0]
ref_mol = molecule.Molecule.from_rdkit(ref_rdkit)

sp_pose = molecule.Molecule.from_rdkit(pose_mol)
val_rmsd = float(rmsd.symmrmsd(
    ref_mol.coordinates, sp_pose.coordinates,
    ref_mol.atomicnums, sp_pose.atomicnums,
    ref_mol.adjacency_matrix, sp_pose.adjacency_matrix,
))
```

## 6. Resultados Consolidados

| Condição | Energia Top 1 (kcal/mol) | RMSD Top 1 (Å) | Menor RMSD Médio (Å) | Menor RMSD Absoluto (Å) | Rank Médio Melhor Pose | Melhor RMSD no Top 1 | Sucesso $\le 2{,}0\text{ Å}$ (Top 1 / Top 5 / Top 10) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Vina \| Lig. Rígido** | $-10{,}63 \pm 0{,}01$ | $0{,}61 \pm 0{,}01$ | $0{,}61 \pm 0{,}01$ | $0{,}60$ | `1.0` | `5/5` | `5/5 \| 5/5 \| 5/5` |
| **Vina \| Lig. Flexível** | $-9{,}85 \pm 0{,}01$ | $1{,}47 \pm 0{,}02$ | $1{,}22 \pm 0{,}23$ | $0{,}94$ | `2.8` | `2/5` | `5/5 \| 5/5 \| 5/5` |
| **Vinardo \| Lig. Rígido** | $-6{,}99 \pm 0{,}01$ | $0{,}66 \pm 0{,}00$ | $0{,}66 \pm 0{,}00$ | $0{,}66$ | `1.0` | `5/5` | `5/5 \| 5/5 \| 5/5` |
| **Vinardo \| Lig. Flexível** | $-8{,}34 \pm 0{,}02$ | $1{,}39 \pm 0{,}04$ | $1{,}39 \pm 0{,}04$ | $1{,}35$ | `1.0` | `5/5` | `5/5 \| 5/5 \| 5/5` |
| **Vina \| Lig. Flex + Tyr258 Flex** | $-9{,}80 \pm 0{,}01$ | $1{,}47 \pm 0{,}01$ | $1{,}46 \pm 0{,}01$ | $1{,}44$ | `1.2` | `4/5` | `5/5 \| 5/5 \| 5/5` |

## 7. Visualizações e Renderizações 3D Geradas (`results/`)

- `grafico1_ranking_recuperacao.png` — Frequência da pose de menor RMSD no Top 1, Top 5 e Top 10.
- `grafico2_funnel_energia_rmsd.png` — *Funnel Plot* entre afinidade estimada (kcal/mol) e RMSD (Å).
- `grafico3_comparacao_rmsd.png` — Boxplots comparando pose Top 1 vs. pose de menor RMSD por condição.
- `fig3d_sobreposicao_melhor_pose.png` — Sobreposição 3D `XBH` cristalográfico vs. melhor pose ($\text{RMSD} = 0{,}602\text{ Å}$).
- `fig3d_tyr258_flexivel.png` — Ajuste conformacional com `Tyr258` flexível ($\text{RMSD} = 1{,}443\text{ Å}$).
