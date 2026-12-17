# r2_fig4D_maaslin3_heatmap.py -----------------------------------------------------
# Reviewer 2: Figure 4D (number of enriched pathways per stability group and MetaCyc
# superclass) redrawn from the MaAsLin3 mixed-model results, next to the original
# LEfSe version. Reads only r2_pathway_maaslin3.R outputs plus lefse/ superclass names;
# writes a PNG and a counts table into reviewer2_pathway_results/. Run from this folder.
# Group assignment: MaAsLin3's group() test is omnibus (no per-group direction), so each
# significant pathway is assigned to the stability group with the highest mean relative
# abundance (at that time point for Model B; across all time points for Model A) - the
# same rule LEfSe uses for its class.
# ------------------------------------------------------------------------------------
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import sys
R = (sys.argv[1].rstrip("/") + "/") if len(sys.argv) > 1 else "reviewer2_pathway_results_nolog/"; Q = 0.05
print("Results folder:", R)
order = ["U-H", "U-L", "RS-H", "RS-L", "IS-H", "IS-L"]          # column order of Figure 4D
lefse2grp = {"High Stability (HS)": "U-H", "Low Stability (LS)": "U-L", "Recovered-HS": "IS-H",
             "Adaptive Stability": "IS-L", "Recovered-LS": "RS-H", "Reduced Stability": "RS-L"}
sc_lab = {"Amino acid metabolism": "Amino acid", "Lipid metabolism": "Lipid", "Sugar metabolism": "Sugar",
          "Vitamin, Energy Metabolism & Cell Wall Biosynthesis": "Vitamin"}
rows = ["Amino acid", "Lipid", "Sugar", "Vitamin"]

sc = pd.read_csv("../../lefse/all_pathway_results_frommultitp_custom.csv")[["ID", "Renamed_Class"]] \
       .dropna().drop_duplicates("ID").assign(Superclass=lambda d: d.Renamed_Class.map(sc_lab))
bt = pd.read_csv(R + "pathway_results_by_timepoint.csv")
bt["ID"] = bt.pathway.str.extract(r": (.*)$")[0]
means = pd.read_csv(R + "mean_relab_by_group_timepoint.csv")

# --- LEfSe (original): unique pathway x time point, class from LEfSe
lef = bt[bt.sig_lefse].drop_duplicates(["feature", "timepoint"]).assign(group=lambda d: d.lefse_class.map(lefse2grp))
# --- MaAsLin3 Model B (per time point): unique pathway x time point (abundance+prevalence rows collapsed)
mb = bt[bt.sig_maaslin3 & bt.q.le(Q)].drop_duplicates(["feature", "timepoint"])
top_tp = means.loc[means.groupby(["feature", "timepoints"]).mean_relab.idxmax()].set_index(["feature", "timepoints"]).stab_group
mb = mb.assign(group=[top_tp[(f, t)] for f, t in zip(mb.feature, mb.timepoint)])
# --- MaAsLin3 Model A (all time points)
import os
A_file = R + ("modelA_series_group_effect.csv" if os.path.exists(R + "modelA_series_group_effect.csv") else "modelA_group_effect.csv")
print("Model A results:", A_file)
A = pd.read_csv(A_file).drop_duplicates("feature")
A = A[A.q.le(Q)].assign(ID=lambda d: d.pathway.str.extract(r": (.*)$")[0])
top_all = means.groupby(["feature", "stab_group"]).mean_relab.mean().reset_index()
top_all = top_all.loc[top_all.groupby("feature").mean_relab.idxmax()].set_index("feature").stab_group
A = A.assign(group=A.feature.map(top_all))

def counts(df, label):
    d = df.merge(sc[["ID", "Superclass"]], on="ID", how="left")
    miss = d[d.Superclass.isna()].ID.nunique()
    m = d.dropna(subset=["Superclass"]).groupby(["Superclass", "group"]).ID.nunique().unstack(fill_value=0)
    m = m.reindex(index=rows, columns=order, fill_value=0).fillna(0).astype(int)
    print(f"{label}: {d.ID.nunique()} distinct pathways, {miss} without superclass (not shown), cells sum {m.values.sum()}")
    return m, d.ID.nunique(), miss

panels = [("LEfSe (original)\nLDA > 3, per time point", *counts(lef, "LEfSe")),
          ("MaAsLin3 Model B\nper time point, subject random effect", *counts(mb, "ModelB")),
          ("MaAsLin3 Model A\nall time points, subject + site-series random effects", *counts(A, "ModelA"))]
out = pd.concat({t.split("\n")[0]: m for t, m, _, _ in panels}, names=["analysis"]).reset_index()
out.to_csv(R + "fig4D_counts_lefse_vs_maaslin3.csv", index=False)

vmax = max(m.values.max() for _, m, _, _ in panels)
fig, axs = plt.subplots(1, 3, figsize=(12.5, 3.6), sharey=True)
for ax, (title, m, n, miss) in zip(axs, panels):
    im = ax.imshow(m.values, cmap="YlOrRd", vmin=0, vmax=vmax, aspect="auto")
    ax.set_xticks(range(6)); ax.set_xticklabels(order, rotation=90); ax.set_yticks(range(4)); ax.set_yticklabels(rows)
    ax.set_xticks(np.arange(-.5, 6), minor=True); ax.set_yticks(np.arange(-.5, 4), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5); ax.tick_params(which="minor", length=0)
    for i in range(4):
        for j in range(6):
            v = m.values[i, j]; ax.text(j, i, v, ha="center", va="center", fontsize=11, color="white" if v > .6 * vmax else "black")
    ax.set_title(title, fontsize=9.5, fontweight="bold")
    ax.set_xlabel(f"{n} pathways ({miss} without superclass not shown)", fontsize=8)
axs[0].set_ylabel("Superclass", fontweight="bold")
plt.tight_layout(); plt.savefig(R + "fig4D_lefse_vs_maaslin3.png", dpi=200); print("saved")
