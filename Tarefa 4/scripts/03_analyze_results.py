import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from rdkit import Chem
from spyrmsd import molecule, rmsd

sns.set_theme(style="whitegrid", context="talk")
plt.rcParams["figure.dpi"] = 300
plt.rcParams["savefig.dpi"] = 300

REF_SDF, DOCK_DIR, OUT_DIR = "prep/ligand_crystal.sdf", "docking", "results"
os.makedirs(OUT_DIR, exist_ok=True)
CONDITIONS = [
    ("vina_rigid", "Vina | Lig. Rígido"),
    ("vina_flex", "Vina | Lig. Flexível"),
    ("vinardo_rigid", "Vinardo | Lig. Rígido"),
    ("vinardo_flex", "Vinardo | Lig. Flexível"),
    ("flex_Tyr258", "Vina | Lig. Flex + Tyr258 Flex"),
]

ref_rdkit = Chem.SDMolSupplier(REF_SDF, removeHs=True)[0]
ref_mol = molecule.Molecule.from_rdkit(ref_rdkit)
n_heavy_ref = ref_rdkit.GetNumHeavyAtoms()

def parse_vina_log(log_path):
    modes, in_table = [], False
    with open(log_path) as f:
        for line in f:
            if line.strip().startswith("-----+"):
                in_table = True; continue
            if in_table:
                parts = line.split()
                if len(parts) >= 4 and parts[0].isdigit():
                    modes.append((int(parts[0]), float(parts[1])))
                elif not parts:
                    break
    return modes

records = []
for cond_dir, cond_label in CONDITIONS:
    for rep in range(1, 6):
        affinities = dict(parse_vina_log(os.path.join(DOCK_DIR, cond_dir, f"rep_{rep}.log")))
        suppl = Chem.SDMolSupplier(os.path.join(DOCK_DIR, cond_dir, f"rep_{rep}.sdf"), removeHs=True)
        pose_mols = [m for m in suppl if m is not None and m.GetNumHeavyAtoms() == n_heavy_ref]
        rep_rows = []
        for idx, pm in enumerate(pose_mols, start=1):
            sp_pose = molecule.Molecule.from_rdkit(pm)
            val_rmsd = float(rmsd.symmrmsd(
                ref_mol.coordinates, sp_pose.coordinates,
                ref_mol.atomicnums, sp_pose.atomicnums,
                ref_mol.adjacency_matrix, sp_pose.adjacency_matrix,
            ))
            rep_rows.append({
                "cond_id": cond_dir, "condicao": cond_label, "repeticao": rep,
                "rank": idx, "afinidade": affinities.get(idx, np.nan),
                "rmsd": val_rmsd, "sucesso_2A": val_rmsd <= 2.0,
            })
        df_rep = pd.DataFrame(rep_rows)
        df_rep["is_best_rmsd"] = False
        df_rep.loc[df_rep["rmsd"].idxmin(), "is_best_rmsd"] = True
        records.append(df_rep)

df_all = pd.concat(records, ignore_index=True)
df_all.to_csv(os.path.join(OUT_DIR, "todas_as_poses_rmsd.csv"), index=False)

summary_rows, ranking_rows = [], []
for cond_dir, cond_label in CONDITIONS:
    sub = df_all[df_all["cond_id"] == cond_dir]
    top1, best_rep = sub[sub["rank"] == 1], sub[sub["is_best_rmsd"]]
    summary_rows.append({
        "Condição": cond_label,
        "Energia Top 1 (kcal/mol)": f"{top1['afinidade'].mean():.2f} ± {top1['afinidade'].std():.2f}",
        "RMSD Top 1 (Å)": f"{top1['rmsd'].mean():.2f} ± {top1['rmsd'].std():.2f}",
        "Menor RMSD Médio (Å)": f"{best_rep['rmsd'].mean():.2f} ± {best_rep['rmsd'].std():.2f}",
        "Menor RMSD Absoluto (Å)": f"{best_rep['rmsd'].min():.2f}",
        "Rank Médio Melhor Pose": f"{best_rep['rank'].mean():.1f}",
        "Sucesso <=2Å (Top1/Top5/Top10)": (
            f"{sub[(sub['rank'] == 1) & (sub['sucesso_2A'])]['repeticao'].nunique()}/5 | "
            f"{sub[(sub['rank'] <= 5) & (sub['sucesso_2A'])]['repeticao'].nunique()}/5 | "
            f"{sub[(sub['rank'] <= 10) & (sub['sucesso_2A'])]['repeticao'].nunique()}/5"
        ),
    })
    ranking_rows.append({
        "Condição": cond_label,
        "Melhor RMSD no Top 1": int((best_rep["rank"] == 1).sum()),
        "Melhor RMSD no Top 5": int((best_rep["rank"] <= 5).sum()),
        "Melhor RMSD no Top 10": int((best_rep["rank"] <= 10).sum()),
    })

pd.DataFrame(summary_rows).to_csv(os.path.join(OUT_DIR, "resumo_condicoes.csv"), index=False)
df_ranking = pd.DataFrame(ranking_rows)
df_ranking.to_csv(os.path.join(OUT_DIR, "ranking_recuperacao.csv"), index=False)

fig, ax = plt.subplots(figsize=(11, 5.5))
x, w = np.arange(len(df_ranking)), 0.26
b1 = ax.bar(x - w, df_ranking["Melhor RMSD no Top 1"], width=w, label="Top 1", color="#1b4965")
b2 = ax.bar(x, df_ranking["Melhor RMSD no Top 5"], width=w, label="Top 5 (cumulativo)", color="#62b6cb")
b3 = ax.bar(x + w, df_ranking["Melhor RMSD no Top 10"], width=w, label="Top 10 (cumulativo)", color="#bee9e8", edgecolor="#1b4965")
ax.set_ylabel("Número de repetições (máx. = 5)")
ax.set_title("Frequência da Pose de Menor RMSD no Ranking Energético")
ax.set_xticks(x); ax.set_xticklabels(df_ranking["Condição"], rotation=15, ha="right"); ax.set_ylim(0, 6.8)
for bars in (b1, b2, b3): ax.bar_label(bars, padding=3, fontsize=11, fontweight="bold")
ax.legend(frameon=True, loc="upper right"); plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "grafico1_ranking_recuperacao.png")); plt.close()

fig, ax = plt.subplots(figsize=(10.5, 6))
sns.scatterplot(data=df_all, x="rmsd", y="afinidade", hue="condicao", style="condicao", s=85, alpha=0.85, ax=ax)
ax.axvline(2.0, color="#d62828", linestyle="--", linewidth=2, label="Limiar de sucesso (RMSD = 2,0 Å)")
ax.set_xlabel("RMSD em relação ao ligante cristalográfico (Å)"); ax.set_ylabel("Afinidade estimada (kcal/mol)")
ax.set_title("Funnel Plot: Energia de Ligação vs. Desvio Estrutural (Todas as Poses)")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=True); plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "grafico2_funnel_energia_rmsd.png")); plt.close()

df_melt = pd.melt(
    pd.concat([
        df_all[df_all["rank"] == 1][["condicao", "rmsd"]].assign(Tipo="Pose Top 1 (melhor energia)"),
        df_all[df_all["is_best_rmsd"]][["condicao", "rmsd"]].assign(Tipo="Pose de Menor RMSD (entre 10 modos)"),
    ]), id_vars=["condicao", "Tipo"], value_vars=["rmsd"],
)
fig, ax = plt.subplots(figsize=(11, 5.5))
sns.boxplot(data=df_melt, x="condicao", y="value", hue="Tipo", palette=["#e07a5f", "#3d405b"], ax=ax)
sns.stripplot(data=df_melt, x="condicao", y="value", hue="Tipo", dodge=True, color="black", alpha=0.6, legend=False, ax=ax)
ax.axhline(2.0, color="#d62828", linestyle="--", linewidth=1.8, label="Critério RMSD ≤ 2,0 Å")
ax.set_xlabel(""); ax.set_ylabel("RMSD (Å)"); ax.set_title("Impacto da Flexibilidade e Função de Escore na Precisão Estrutural")
ax.set_xticklabels(ax.get_xticklabels(), rotation=15, ha="right"); ax.legend(frameon=True); plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "grafico3_comparacao_rmsd.png")); plt.close()
