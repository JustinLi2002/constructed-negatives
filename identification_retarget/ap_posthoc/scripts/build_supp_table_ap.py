"""Supplementary Table 5 of the retarget manuscript: the post hoc AP check (three panels).

    python -I build_supp_table_ap.py AP_POSTHOC_DIR

Reads results/ap_ptm_means.tsv, results/ap_ptm_splits.tsv, results/ap_ppi.tsv and
results/ap_vep.tsv in AP_POSTHOC_DIR and writes ../supplementary/supp_table_5.md (the
caption and the three panels, ready to paste into the manuscript's Supplementary
Information). Table values are copied from those files. The caption's notes quote
numbers from them; each quoted number is checked against the files, and the script
stops if one differs.
"""
import csv
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ROOT = Path(sys.argv[1])
RES = ROOT / "results"
OUT = ROOT.parent / "supplementary" / "supp_table_5.md"
MINUS, DASH = "−", "–"
PTM_NAMES = {"phosphorylation_st": "Phosphorylation S/T", "phosphorylation_y": "Phosphorylation Y",
             "ubiquitination_k": "Ubiquitination K", "sumoylation_k": "Sumoylation K",
             "acetylation_k": "Acetylation K", "methylation_k": "Methylation K/R",
             "methylation_r": "Methylation R", "glycosylation_n": "N-Glycosylation N"}
VEP_NAMES = {("pg_BayesDel (addAF)", "pg_BayesDel (noAF)"): "BayesDel addAF vs noAF",
             ("am", "ESM1b_comb"): "AlphaMissense vs ESM1b", ("am", "revel"): "AlphaMissense vs REVEL"}

CAPTION = (
    "**Supplementary Table 5.** Post hoc average-precision (AP) check of the measured model comparisons "
    "(Methods). Within each comparison, the eligible region O, the excluded region U and the target keep the "
    "same positives at the same positive class proportion π: the positive share of each modification-site test "
    "split (the range over the three splits is shown), 0.5 for interaction pairs and each predictor pair's share "
    "among its jointly scored variants. Δ is the AP or AUROC of the first-named model minus that of the second; "
    "for modification sites, the ESM2-augmented model minus its baseline. The target is all reconstruction "
    "negatives for modification sites, the declared target with the eligible and excluded samples weighted to "
    "*W* = 0.9204 for interaction pairs, and all jointly scored benign controls for variants. "
    "*G_AP* = ΔAP_target − ΔAP_O is the paired change from the eligible region to the target. Intervals are 95% "
    "percentiles over the replicate draws of the AUROC analyses: 2,000 protein-cluster replicates per split, "
    "averaged over the three splits replicate by replicate, for modification sites; 2,000 protein-endpoint "
    "replicates for interaction pairs; and 1,000 gene replicates for variants. ΔAUROC values are those of "
    "Table 1(C), Extended Data Table 4 and Table 4, recomputed from the same draws. The last column states "
    "whether ΔAP_O and ΔAP_target have the same sign, and likewise for AUROC; for modification sites it counts "
    "splits by point estimates. "
    # The two notes below are the author's wording (2026-12-02); their numbers are checked in check_notes().
    "For phosphorylation Y, the target AP difference was positive in two of three splits. All three target "
    "intervals included zero, as did the interval for the split mean (+0.0126, 95% interval −0.0062 to +0.0335). "
    "For methylation K/R, the one split with matching signs had negative AP differences in both regions of "
    "comparison: −0.0072 on eligible negatives (95% interval −0.1344 to +0.4243) and −0.2264 on all "
    "reconstruction negatives."
)


def rows(name):
    with open(RES / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(x, d=4, signed=True):
    s = f"{float(x):+.{d}f}" if signed else f"{float(x):.{d}f}"
    return s.replace("-", MINUS)


def iv(r, k):
    return f"{num(r[k])} ({num(r[k + '_lo'])}, {num(r[k + '_hi'])})"


def yes(v):
    return "yes" if str(v) == "True" else "no"


def check_notes(ptm_splits, ptm_means):
    """Every number quoted in the two notes, recomputed from the result files."""
    def get(rows_, task, split=None):
        return next(r for r in rows_ if r["task"] == task and (split is None or r["split"] == str(split)))
    y = [get(ptm_splits, "phosphorylation_y", s) for s in range(3)]
    assert sum(float(r["dAP_target"]) > 0 for r in y) == 2
    assert all(float(r["dAP_target_lo"]) < 0 < float(r["dAP_target_hi"]) for r in y)
    m = get(ptm_means, "phosphorylation_y")
    assert (num(m["dAP_target"]), num(m["dAP_target_lo"]), num(m["dAP_target_hi"])) == \
        ("+0.0126", MINUS + "0.0062", "+0.0335")
    assert float(m["dAP_target_lo"]) < 0 < float(m["dAP_target_hi"])
    k = [get(ptm_splits, "methylation_k", s) for s in range(3)]
    same = [r for r in k if r["same_sign_dAP_O_target"] == "True"]
    assert len(same) == 1 and same[0]["split"] == "1"
    s1 = same[0]
    assert float(s1["dAP_O"]) < 0 and float(s1["dAP_target"]) < 0
    assert (num(s1["dAP_O"]), num(s1["dAP_O_lo"]), num(s1["dAP_O_hi"]), num(s1["dAP_target"])) == \
        (MINUS + "0.0072", MINUS + "0.1344", "+0.4243", MINUS + "0.2264")
    print("notes: every quoted number matches the result files")


def line(cells):
    return "| " + " | ".join(cells) + " |"


HEAD = ("ΔAP_O (95% interval)", "ΔAP_target (95% interval)", "*G_AP* (95% interval)",
        "ΔAUROC_O", "ΔAUROC_target", "Same sign as AUROC (O; target)", "Same sign in O and target (AP; AUROC)")

ptm_means, ptm_splits = rows("ap_ptm_means.tsv"), rows("ap_ptm_splits.tsv")
check_notes(ptm_splits, ptm_means)
out = ["<!-- generated by identification_retarget/ap_posthoc/scripts/build_supp_table_ap.py -->", "", CAPTION, "",
       "(a) Modification-site tasks (Table 1(C)), means over three splits", ""]
cols = ("Task", "π") + HEAD
out += [line(cols), line(["---"] * len(cols))]
for r in ptm_means:
    share = f"{float(r['share_min']):.3f}{DASH}{float(r['share_max']):.3f}"
    out.append(line([PTM_NAMES[r["task"]], share, iv(r, "dAP_O"), iv(r, "dAP_target"), iv(r, "G_AP"),
                     num(r["dAUROC_O"]), num(r["dAUROC_target"]),
                     f"{yes(r['same_sign_AP_AUROC_O'])}; {yes(r['same_sign_AP_AUROC_target'])}",
                     f"{r['splits_same_sign_dAP_O_target']}/3; {r['splits_same_sign_dAUROC_O_target']}/3"]))
out += ["", "(b) Released interaction predictors (Extended Data Table 4)", ""]
cols = ("Comparison", "π") + HEAD
out += [line(cols), line(["---"] * len(cols))]
for r in rows("ap_ppi.tsv"):
    name = r["comparison"].replace(" - ", f" {MINUS} ") + (" (primary)" if r["role"] == "primary" else "")
    same_auroc = (float(r["dAUROC_O"]) > 0) == (float(r["dAUROC_target"]) > 0)
    out.append(line([name, num(r["share"], 1, False), iv(r, "dAP_O"), iv(r, "dAP_target"), iv(r, "G_AP"),
                     num(r["dAUROC_O"]), num(r["dAUROC_target"]),
                     f"{yes(r['same_sign_AP_AUROC_O'])}; {yes(r['same_sign_AP_AUROC_target'])}",
                     f"{yes(r['same_sign_dAP_O_target'])}; {'yes' if same_auroc else 'no'}"]))
out += ["", "(c) Variant-predictor pairs (Table 4)", ""]
cols = ("Pair (A vs B)", "Rule", "π") + HEAD
out += [line(cols), line(["---"] * len(cols))]
last = None
for r in rows("ap_vep.tsv"):
    key = (r["model_A"], r["model_B"])
    same_auroc = (float(r["dAUROC_O"]) > 0) == (float(r["dAUROC_target"]) > 0)
    out.append(line([VEP_NAMES[key] if key != last else "", r["rule"],
                     num(r["share"], 3, False) if key != last else "",
                     iv(r, "dAP_O"), iv(r, "dAP_target"), iv(r, "G_AP"),
                     num(r["dAUROC_O"]), num(r["dAUROC_target"]),
                     f"{yes(r['same_sign_AP_AUROC_O'])}; {yes(r['same_sign_AP_AUROC_target'])}",
                     f"{yes(r['same_sign_dAP_O_target'])}; {'yes' if same_auroc else 'no'}"]))
    last = key
OUT.write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"wrote {OUT}")
