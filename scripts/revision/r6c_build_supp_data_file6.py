# r6c_build_supp_data_file6.py --------------------------------------------------------
# Builds Supplementary Data File 6 (nested cross-validation version) in the layout of the
# original file, from results/ml_nested_cv/ (run r6_ml_nested_cv.R and r6b first).
# If nested_cv_top10_per_fold.csv and nested_cv_all_candidates.csv exist (r6 re-run with the
# Dec 2026 additions), the top-10 lists and the best temporal model of every fold are added.
# Run from scripts/revision:  python3 r6c_build_supp_data_file6.py
# --------------------------------------------------------------------------------------
import os, itertools
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment

R = "../../results/ml_nested_cv/"
OUT = "Supplementary_Data_File_6_nestedCV.xlsx"
pf = pd.read_csv(R + "nested_cv_per_fold.csv")
summ = pd.read_csv(R + "supp_fig16_mae_summary.csv")
def read_optional(f, need):
    """Read an optional r6 output; None if missing or empty (r6 skips parameters already done)."""
    if not os.path.exists(R + f) or os.path.getsize(R + f) < 10: return None
    d = pd.read_csv(R + f)
    return d if set(need) <= set(d.columns) and len(d) else None
top10 = read_optional("nested_cv_top10_per_fold.csv", ["target", "feature"])
cands = read_optional("nested_cv_all_candidates.csv", ["target", "strategy"])

params = [("TEWL", "tewl_mean_T4"), ("SC", "sc_thickness_mean_T4"), ("Hydration", "hydration_mean_T4")]
learner = {"lm": "Linear Regression", "rf": "Random Forest", "gbm": "Gradient Boosting"}
TPS = ["T0_Pre", "T0_Post", "T1", "T2", "T3"]
stems = {"sc": "sc_thickness_mean", "tewl": "tewl_mean", "hydration": "hydration_mean", "microbial": "all microbial features"}
cat_name = {"sc": "SC", "tewl": "TEWL", "hydration": "Hydration", "microbial": "Microbial"}

H12 = Font(name="Arial", size=12, bold=True); H11 = Font(name="Arial", size=11, bold=True); B = Font(name="Arial", size=11)
def put(ws, row, values, font=B):
    for j, v in enumerate(values, start=1):
        c = ws.cell(row=row, column=j, value=v); c.font = font; c.alignment = Alignment(wrap_text=True, vertical="top")
    return row + 1

def temporal_features(label):
    cats, tp = label.split(": ")
    upto = TPS[: TPS.index(tp) + 1]
    fs = []
    for c in cats.split("+"):
        fs += [f"{stems[c]}_{t}" for t in upto] if c != "microbial" else [f"microbial features at {', '.join(upto)}"]
    return ", ".join(fs + ["age_g", "side"])

def temporal_name(label):
    cats, tp = label.split(": ")
    return f"{', '.join(cat_name[c] for c in cats.split('+'))} till {tp.replace('_', '-')}, categorical features"

wb = Workbook(); wb.remove(wb.active)
ws = wb.create_sheet("Legend")
ws.column_dimensions["A"].width = 120
ws.cell(row=4, column=1, value=(
    "This supplementary file provides details of the machine-learning models used to predict TEWL, stratum corneum (SC) "
    "thickness and hydration values at the final timepoint of 72 h. Models were evaluated with participant-grouped nested "
    "cross-validation (outer loop: 6 participant folds x 2 repeats = 12 held-out folds; inner loop: 4 participant folds), "
    "using features measured up to 48 h only; 3,654 candidate models were compared per parameter within each outer training "
    "set. For each parameter, the sheet lists, for every outer fold, the model selected within the feature-combination and "
    "temporal strategies, its inner cross-validation error and its error on the held-out participants (MAE, % of the 0-1 scaled "
    "range). The Summary sheet gives the held-out MAE (mean and SD over folds) shown in Supplementary Figure 16, and the "
    "Temporal combinations sheet lists the 15 feature-category combinations. Refer to Supplementary Figure 17 for details on "
    "the methodology used.")).alignment = Alignment(wrap_text=True, vertical="top")
ws["A4"].font = Font(name="Aptos Narrow", size=11)
ws.row_dimensions[4].height = 140

for sheet, target in params:
    ws = wb.create_sheet(sheet)
    for col, w in zip("ABCDEFGHIJ", [8, 7, 120, 11, 20, 14, 14]): ws.column_dimensions[col].width = w
    d = pf[(pf.target == target) & (pf.variant == "all")].sort_values(["rep", "fold"])
    r = put(ws, 1, ["Optimising feature combinations"], H12); r += 1
    if top10 is not None:
        r = put(ws, r, ["Repeat", "Fold", "Top 10 features (random-forest ranking on the training participants, highest first)"], H11)
        t = top10[(top10.target == target) & (top10.variant == "all")]
        for (rep, fold), g in t.groupby(["rep", "fold"]):
            r = put(ws, r, [rep, fold, ", ".join(g.sort_values("rank").feature)])
        r += 1
    r = put(ws, r, ["Repeat", "Fold", "Selected feature combination", "Number of features", "Model",
                    "Inner-CV MAE (%)", "Held-out MAE (%)"], H11)
    for x in d.itertuples():
        if cands is not None:
            c = cands[(cands.target == target) & (cands.variant == "all") & (cands.rep == x.rep) & (cands.fold == x.fold)
                      & (cands.strategy == "Combination")]
            c = c[~c.overfit] if (~c.overfit).any() else c
            b = c.sort_values(["inner_cv_mae", "n_features"]).iloc[0]
            r = put(ws, r, [x.rep, x.fold, b.label.replace(" + ", ", "), int(b.n_features), learner[b.learner],
                            round(100 * b.inner_cv_mae, 2), round(100 * x.outer_combination, 2)])
        elif x.selected_strategy == "Combination":
            r = put(ws, r, [x.rep, x.fold, x.selected.replace(" + ", ", "), int(x.n_features), learner[x.learner],
                            round(100 * x.inner_cv_mae, 2), round(100 * x.outer_combination, 2)])
        else:
            r = put(ws, r, [x.rep, x.fold, "(temporal model selected in this fold; see below)", None, None, None,
                            round(100 * x.outer_combination, 2)])
    r += 2
    r = put(ws, r, ["Temporal modelling strategy"], H12)
    r = put(ws, r, ["Incremental addition of features (Cumulative prediction) and single-feature models"], H11); r += 1
    r = put(ws, r, ["Repeat", "Fold", "Selected feature combination / features", "Number of features", "Model",
                    "Inner-CV MAE (%)", "Held-out MAE (%)"], H11)
    for x in d.itertuples():
        if cands is not None:
            c = cands[(cands.target == target) & (cands.variant == "all") & (cands.rep == x.rep) & (cands.fold == x.fold)
                      & (cands.strategy == "Temporal")]
            c = c[~c.overfit] if (~c.overfit).any() else c
            b = c.sort_values(["inner_cv_mae", "n_features"]).iloc[0]
            r = put(ws, r, [x.rep, x.fold, f"{temporal_name(b.label)}: {temporal_features(b.label)}", int(b.n_features),
                            learner[b.learner], round(100 * b.inner_cv_mae, 2), round(100 * x.outer_temporal, 2)])
        elif x.selected_strategy == "Temporal":
            r = put(ws, r, [x.rep, x.fold, f"{temporal_name(x.selected)}: {temporal_features(x.selected)}", int(x.n_features),
                            learner[x.learner], round(100 * x.inner_cv_mae, 2), round(100 * x.outer_temporal, 2)])
        else:
            r = put(ws, r, [x.rep, x.fold, "(best temporal model; feature set recorded only in the r6 re-run)", None, None, None,
                            round(100 * x.outer_temporal, 2)])
    r += 2
    r = put(ws, r, ["Overall selection (model chosen across both strategies and single-feature models)"], H12); r += 1
    r = put(ws, r, ["Repeat", "Fold", "Selected model", "Number of features", "Model", "Inner-CV MAE (%)", "Held-out MAE (%)"], H11)
    for x in d.itertuples():
        lab = (f"{temporal_name(x.selected)}" if x.selected_strategy == "Temporal" else x.selected.replace(" + ", ", "))
        r = put(ws, r, [x.rep, x.fold, f"{x.selected_strategy}: {lab}", int(x.n_features), learner[x.learner],
                        round(100 * x.inner_cv_mae, 2), round(100 * x.outer_mae, 2)])

# Temporal combinations
ws = wb.create_sheet("Temporal combinations")
ws.column_dimensions["A"].width = 6; ws.column_dimensions["B"].width = 45; ws.column_dimensions["C"].width = 90
r = put(ws, 1, ["The 15 non-empty combinations of the four feature categories used in the temporal strategy"], H12); r += 1
r = put(ws, r, ["#", "Feature categories", "Fitted as"], H11)
k = 0
for n in range(1, 5):
    for cs in itertools.combinations(["TEWL", "SC", "Hydration", "Microbial"], n):
        k += 1
        r = put(ws, r, [k, " + ".join(cs), "cumulative features up to T0-Pre, T0-Post, T1 (6 h), T2 (24 h) and T3 (48 h), "
                                            "with age group and site; linear regression, random forest and gradient boosting"])

# Summary
ws = wb.create_sheet("Summary")
for col, w in zip("ABCDE", [16, 14, 22, 16, 12]): ws.column_dimensions[col].width = w
r = put(ws, 1, ["Held-out MAE (% of the 0-1 scaled range) over participant-grouped outer folds (Supplementary Figure 16)"], H12); r += 1
r = put(ws, r, ["Parameter", "Strategy", "Features / reference", "Mean MAE (%)", "SD (%)", "Folds"], H11)
for x in summ.itertuples():
    r = put(ws, r, [x.parameter, x.method, x.label, round(x.percentMAE, 2), round(x.sd, 2), int(x.n_folds)])

wb.save(OUT)
print("Written", OUT, "| top-10 lists:", top10 is not None, "| all candidates:", cands is not None)
