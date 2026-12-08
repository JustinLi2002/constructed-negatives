"""Build Supplementary Table 6 of the retarget manuscript: whether the eligible region identifies the
modification-site ordering after R's negatives are restricted by annotation depth.

Reads only (path relative to the Downloads folder given as the first argument):
  identification/results_scope_review_perrun.tsv   the archived 792-row minimum-depth scan
                                                   (8 tasks x 3 splits x 3 score versions x depths 0-10)

Writes into identification_retarget/supplementary/:
  supp_table_6.md    the summary table by minimum depth, with the caption's numbers
  Supplementary_Table_6.tsv   one row per task, split and depth for the ensemble scores (y_pred)

For each task, split and minimum depth d, the scan keeps the positives and R's negatives of depth >= d.
The identification interval (3) is [(1 - W_R) D_O - W_R, (1 - W_R) D_O + W_R], with D_O the
eligible-region AUROC difference (augmentation minus baseline), which the restriction leaves unchanged.
As in negscope, an endpoint within 1e-12 of zero counts as zero; the interval excludes zero only if it
lies strictly on one side. The measured sign persists when D_R has the sign of D_O.

Usage: python -I build_supp_table6.py <Downloads folder>
"""
import csv
import sys
from pathlib import Path

import numpy as np

TASKS = {  # file name -> name in Table 1, in Table 1's order
    "phosphorylation_st": "Phosphorylation S/T", "phosphorylation_y": "Phosphorylation Y",
    "ubiquitination_k": "Ubiquitination K", "sumoylation_k": "Sumoylation K",
    "acetylation_k": "Acetylation K", "methylation_k": "Methylation K/R",
    "methylation_r": "Methylation R", "glycosylation_n": "N-Glycosylation N"}
TOL = 1e-12
NUM = ["n_O", "n_U", "W_R", "delta_O", "delta_U", "delta_R"]


def interval(w, d_o):
    lo, hi = (1 - w) * d_o - w, (1 - w) * d_o + w
    return (0.0 if abs(lo) <= TOL else lo), (0.0 if abs(hi) <= TOL else hi)


def main(root):
    sys.stdout.reconfigure(encoding="utf-8")  # the summary uses Δ and ≥ on any console
    root = Path(root)
    src = root / "identification" / "results_scope_review_perrun.tsv"
    with open(src, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 792, len(rows)
    for r in rows:
        for k in NUM:
            r[k] = float(r[k]) if r[k] not in ("", "nan", "NaN") else float("nan")
        r["split"], r["d_min"] = int(r["split"]), int(r["d_min"])
        r["lo"], r["hi"] = interval(r["W_R"], r["delta_O"])
        r["excludes_zero"] = r["lo"] > 0 or r["hi"] < 0
        r["sign_persists"] = np.sign(r["delta_R"]) == np.sign(r["delta_O"]) != 0
    key = {(r["score"], r["task"], r["split"], r["d_min"]): r for r in rows}
    assert {r["task"] for r in rows} == set(TASKS)

    # depth >= 1 equals the unrestricted reconstruction (R has no depth-zero negatives);
    # depth >= 10 leaves no excluded negatives (the donor threshold is 10)
    for (score, task, split, d), r in key.items():
        if d == 1:
            r0 = key[(score, task, split, 0)]
            assert all(r[k] == r0[k] or (np.isnan(r[k]) and np.isnan(r0[k])) for k in NUM), (task, split)
        if d == 10:
            assert r["W_R"] == 0, (task, split)
        assert r["delta_O"] > 0  # the augmentation leads in the eligible region everywhere

    y = [r for r in rows if r["score"] == "y_pred"]
    out = root / "identification_retarget" / "supplementary"
    out.mkdir(exist_ok=True)
    with open(out / "Supplementary_Table_6.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("task\tsplit\tmin_depth\tn_O\tn_U\tW_R\tdelta_O\tid_lo\tid_hi\texcludes_zero\tdelta_U\tdelta_R"
                 "\tsign_persists\n")
        for r in sorted(y, key=lambda r: (list(TASKS).index(r["task"]), r["split"], r["d_min"])):
            if 1 <= r["d_min"] <= 9:
                fh.write("\t".join([TASKS[r["task"]], str(r["split"]), str(r["d_min"]), f"{r['n_O']:.0f}",
                                    f"{r['n_U']:.0f}"] + [repr(r[k]) for k in ("W_R", "delta_O", "lo", "hi")] +
                                   [str(r["excludes_zero"]).lower(), repr(r["delta_U"]), repr(r["delta_R"]),
                                    str(bool(r["sign_persists"])).lower()]) + "\n")

    def summary(score, depths):
        sel = [r for r in rows if r["score"] == score and r["d_min"] in depths and r["W_R"] > 0]
        return sel, sum(r["excludes_zero"] for r in sel)

    lines = ["| Minimum depth of R's negatives | Task–splits with excluded negatives | *W_R* (range) | "
             "Identification interval excludes zero | Measured sign of Δ_O,R persists |",
             "|---|---|---|---|---|"]
    for d in range(1, 10):
        sel = [r for r in y if r["d_min"] == d]
        assert all(r["W_R"] > 0 for r in sel) and len(sel) == 24
        ws = [r["W_R"] for r in sel]
        label = "≥1 (unrestricted: R has no depth-zero negatives)" if d == 1 else f"≥{d}"
        lines.append(f"| {label} | {len(sel)} | {min(ws):.3f}–{max(ws):.3f} | "
                     f"{sum(r['excludes_zero'] for r in sel)} | {sum(bool(r['sign_persists']) for r in sel)} |")
    restricted, n_id = summary("y_pred", range(2, 10))
    unrestricted, n_id0 = summary("y_pred", [1])
    hits = [r for r in restricted if r["excludes_zero"]]
    short = max(abs(r["delta_O"]) - r["W_R"] / (1 - r["W_R"]) for r in unrestricted)
    per_init = {s: summary(s, range(2, 10)) for s in ("init_0", "init_1")}

    report = [f"restricted target–splits with W_R > 0 (depths 2–9, ensemble): {len(restricted)}; "
              f"interval excludes zero: {n_id}",
              f"unrestricted (depth ≥ 1 = depth ≥ 0): {len(unrestricted)}; excludes zero: {n_id0}; "
              f"largest |D_O| − W_R/(1 − W_R): {short:.4f}",
              "excluding zero: " + "; ".join(
                  f"{TASKS[r['task']]} split {r['split']} at depth ≥{r['d_min']}: W_R {r['W_R']:.3f}, "
                  f"D_O {r['delta_O']:+.4f}, interval [{r['lo']:+.4f}, {r['hi']:+.4f}], D_R {r['delta_R']:+.4f}"
                  for r in hits)]
    for s, (sel, n) in per_init.items():
        report.append(f"{s}: {len(sel)} restricted, {n} exclude zero: " + "; ".join(
            f"{TASKS[r['task']]} split {r['split']} depth ≥{r['d_min']}" for r in sel if r["excludes_zero"]))
    with open(out / "supp_table_6.md", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n\n" + "\n".join(report) + "\n")
    print("\n".join(lines))
    print("\n".join(report))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
