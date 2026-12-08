"""Post hoc AP check, VEP (../POSTHOC_AP_PLAN.md). Mirrors s04_regional_auroc.py.

    python -I ap_vep.py VEP_ROOT OUT_DIR
    python -I ap_vep.py --self-test

VEP_ROOT is identification_vep: work/target.parquet, work/s04_results.tsv and
work/s04_stdout.txt. Only the three confirmatory pairs (indices 0-2 in s04's list)
under R1-R3 are analysed. Pass 1 recomputes s04's AUROC values from the same gene
bootstrap and must reproduce s04_results.tsv (the gate). Only then does pass 2
compute AP from the same draws. Delta = model A - model B, as in s04.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from ap_core import Thresholds, ap_at_share, auroc, excludes_zero, percentile_ci  # noqa: E402

SEED, B = 20261201, 1000
PAIRS = [("pg_BayesDel (addAF)", "pg_BayesDel (noAF)"), ("am", "ESM1b_comb"), ("am", "revel")]
RULE_NAMES = ("R1", "R2", "R3")
RULES = {  # rule -> U mask over rows (applied to negatives), as in s04
    "R1": lambda d: d.k <= 3,
    "R2": lambda d: d.stars == 1,
    "R3": lambda d: (d.k == 5) | ~d.mendelian,
}
TOL = 1e-10
GATE_COLS = ["W_S", "D_O", "D_U", "D_target"]


def prepare(t):
    t = t.copy()
    genes, gidx = np.unique(t.gene.to_numpy(), return_inverse=True)
    t["gidx"] = gidx
    t["ESM1b_comb"] = t["pg_ESM1b"].fillna(t["esm1b"])
    orient, rho = {"am": 1.0, "revel": 1.0}, {}
    for c in sorted({c for p in PAIRS for c in p} - {"am", "revel"}):
        m = t[c].notna() & t.revel.notna()
        rho[c] = t.loc[m, c].rank().corr(t.loc[m, "revel"].rank())
        orient[c] = 1.0 if rho[c] > 0 else -1.0
    return t, len(genes), orient, rho


class PairRule:
    """One model pair on its joint support, one rule; rows stored as positives | O | U."""

    def __init__(self, t, a, b, rule, orient):
        sa, sb = orient[a] * t[a].to_numpy(float), orient[b] * t[b].to_numpy(float)
        keep = ~np.isnan(sa) & ~np.isnan(sb)
        d = t.loc[keep].reset_index(drop=True)
        y = d.y.to_numpy()
        self.n_other_label = int((~np.isin(y, (0, 1))).sum())
        pos, neg = y == 1, y == 0
        u = RULES[rule](d).to_numpy() & neg
        o = neg & ~u
        order = np.r_[np.flatnonzero(pos), np.flatnonzero(o), np.flatnonzero(u)]
        n_pos, n_o, n_u = int(pos.sum()), int(o.sum()), int(u.sum())
        self.n = {"pos": n_pos, "O": n_o, "U": n_u}
        self.share = n_pos / (n_pos + n_o + n_u)
        bounds = [(0, n_pos), (n_pos, n_pos + n_o), (n_pos + n_o, n_pos + n_o + n_u)]
        self.th = [Thresholds(s[keep][order], bounds) for s in (sa, sb)]
        self.g = d.gidx.to_numpy()[order]
        self.genes = int(d.gene.nunique())

    def auroc_stats(self, w):
        (pa, oa, ua), (pb, ob, ub) = self.th[0].sums(w), self.th[1].sums(w)
        res = {"W_S": ua.sum() / (oa.sum() + ua.sum())}
        for reg, na, nb in (("O", oa, ob), ("U", ua, ub), ("target", oa + ua, ob + ub)):
            res[f"A_{reg}"], res[f"B_{reg}"] = auroc(pa, na), auroc(pb, nb)
            res[f"D_{reg}"] = res[f"A_{reg}"] - res[f"B_{reg}"]
        return res

    def ap_stats(self, w):
        (pa, oa, ua), (pb, ob, ub) = self.th[0].sums(w), self.th[1].sums(w)
        res = {}
        for reg, na, nb in (("O", oa, ob), ("U", ua, ub), ("target", oa + ua, ob + ub)):
            res[f"AP_A_{reg}"], res[f"AP_B_{reg}"] = ap_at_share(pa, na, self.share), ap_at_share(pb, nb, self.share)
            res[f"dAP_{reg}"] = res[f"AP_A_{reg}"] - res[f"AP_B_{reg}"]
        res["G_AP"] = res["dAP_target"] - res["dAP_O"]
        return res

    def point_and_boot(self, fn, G, seed):
        point = fn(np.ones(len(self.g)))
        rng = np.random.default_rng(seed)
        boot = []
        for _ in range(B):
            cnt = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
            boot.append(fn(cnt[self.g]))
        bt = pd.DataFrame(boot)
        return point, {k: percentile_ci(bt[k]) for k in point}, bt


def sign(x):
    return int(np.sign(x))


def main(root, out_dir):
    work = os.path.join(root, "work")
    t, G, orient, rho = prepare(pd.read_parquet(os.path.join(work, "target.parquet")))
    rec = pd.read_csv(os.path.join(work, "s04_results.tsv"), sep="\t")
    stdout = open(os.path.join(work, "s04_stdout.txt"), encoding="utf-8").read()
    os.makedirs(out_dir, exist_ok=True)
    failures, max_diff, cases = [], 0.0, []
    for c, r in rho.items():
        m = re.search(r"orientation " + re.escape(c) + r"\s+Spearman with REVEL ([+-][0-9.]+) .*-> ([+-]1)", stdout)
        if not m or int(m.group(2)) != int(orient[c]) or abs(float(m.group(1)) - r) > 5e-4:
            failures.append(f"orientation {c}: {r:+.4f} -> {orient[c]:+.0f} vs {m.group(0) if m else 'missing'}")
    # Pass 1: AUROC gate for all 9 rows before any AP is computed.
    for i, (a, b) in enumerate(PAIRS):
        for j, rule in enumerate(RULE_NAMES):
            pr = PairRule(t, a, b, rule, orient)
            point, ci, _ = pr.point_and_boot(pr.auroc_stats, G, SEED + 100 * i + j)
            row = rec[(rec.A == a) & (rec.B == b) & (rec.rule == rule)]
            if len(row) != 1:
                failures.append(f"{a} vs {b} {rule}: recorded row missing")
                continue
            row = row.iloc[0]
            for k in ("pos", "O", "U"):
                if pr.n[k] != int(row["n_" + k]):
                    failures.append(f"{a} vs {b} {rule}: n_{k} {pr.n[k]} vs {row['n_' + k]}")
            if pr.genes != int(row.genes):
                failures.append(f"{a} vs {b} {rule}: genes {pr.genes} vs {row.genes}")
            for k in GATE_COLS:
                diffs = [abs(point[k] - row[k]), abs(ci[k][0] - row[k + "_lo"]), abs(ci[k][1] - row[k + "_hi"])]
                max_diff = max(max_diff, max(diffs))
                if max(diffs) > TOL:
                    failures.append(f"{a} vs {b} {rule} {k}: {max(diffs):.3g}")
            if pr.n_other_label:
                failures.append(f"{a} vs {b}: {pr.n_other_label} rows with a label other than 0/1")
            cases.append((i, j, a, b, rule, pr, point, ci))
            print(f"gate {a} vs {b} {rule}: max |difference| so far {max_diff:.2e}", flush=True)
    passed = not failures
    with open(os.path.join(out_dir, "ap_vep_gate.txt"), "w", encoding="utf-8") as fh:
        fh.write(f"passed {passed}\nmax_abs_diff {max_diff:.3e}\n" + "\n".join(failures) + "\n")
    print(f"VEP AUROC gate: {'PASSED' if passed else 'FAILED'}; max |difference| from s04_results.tsv {max_diff:.2e}")
    if not passed:
        print("\n".join(failures))
        sys.exit("gate failed: AP not computed")
    # Pass 2: AP from the same draws.
    rows = []
    for i, j, a, b, rule, pr, a_point, a_ci in cases:
        p_point, p_ci, bt = pr.point_and_boot(pr.ap_stats, G, SEED + 100 * i + j)
        row = {"domain": "VEP", "model_A": a, "model_B": b, "rule": rule, "share": pr.share,
               "n_pos": pr.n["pos"], "n_O": pr.n["O"], "n_U": pr.n["U"], "genes": pr.genes, "W_S": a_point["W_S"],
               "replicates": B, "seed": SEED + 100 * i + j}
        for k in ("AP_A_O", "AP_B_O", "AP_A_U", "AP_B_U", "AP_A_target", "AP_B_target"):
            row[k] = p_point[k]
        for k in ("dAP_O", "dAP_U", "dAP_target", "G_AP"):
            row[k], (row[k + "_lo"], row[k + "_hi"]) = p_point[k], p_ci[k]
        for src, k in (("D_O", "dAUROC_O"), ("D_U", "dAUROC_U"), ("D_target", "dAUROC_target")):
            row[k], (row[k + "_lo"], row[k + "_hi"]) = a_point[src], a_ci[src]
        row["same_sign_AP_AUROC_O"] = sign(row["dAP_O"]) == sign(row["dAUROC_O"])
        row["same_sign_AP_AUROC_target"] = sign(row["dAP_target"]) == sign(row["dAUROC_target"])
        row["same_sign_dAP_O_target"] = sign(row["dAP_O"]) == sign(row["dAP_target"])
        row["dAP_O_excludes_0"] = excludes_zero(p_ci["dAP_O"])
        row["dAP_target_excludes_0"] = excludes_zero(p_ci["dAP_target"])
        row["G_AP_excludes_0"] = excludes_zero(p_ci["G_AP"])
        row["nan_replicates"] = int(bt["G_AP"].isna().sum())
        rows.append(row)
        print(f"{a} vs {b} {rule} (share {pr.share:.4f}, W_S {row['W_S']:.3f}): "
              f"dAP_O {row['dAP_O']:+.4f} [{row['dAP_O_lo']:+.4f}, {row['dAP_O_hi']:+.4f}]  "
              f"dAP_target {row['dAP_target']:+.4f} [{row['dAP_target_lo']:+.4f}, {row['dAP_target_hi']:+.4f}]  "
              f"G_AP {row['G_AP']:+.4f} [{row['G_AP_lo']:+.4f}, {row['G_AP_hi']:+.4f}]  |  "
              f"dAUROC_O {row['dAUROC_O']:+.4f}  dAUROC_target {row['dAUROC_target']:+.4f}  |  same sign AP/AUROC "
              f"O {row['same_sign_AP_AUROC_O']} target {row['same_sign_AP_AUROC_target']}; "
              f"dAP O/target {row['same_sign_dAP_O_target']}", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "ap_vep.tsv"), sep="\t", index=False)


def self_test():
    """Toy table through the same classes: O/target AP against scikit-learn with explicit weights."""
    from sklearn.metrics import average_precision_score
    rng = np.random.default_rng(5)
    n = 400
    t = pd.DataFrame({"gene": rng.choice([f"G{i}" for i in range(30)], n), "y": (rng.random(n) < .4).astype("int8"),
                      "k": rng.integers(0, 6, n).astype("int8"), "stars": rng.integers(1, 4, n).astype("int32"),
                      "mendelian": rng.random(n) < .7})
    for c in ("am", "revel", "esm1b", "pg_ESM1b", "pg_BayesDel (addAF)", "pg_BayesDel (noAF)"):
        v = np.round(rng.normal(t.y * 1.0, 1), 1)
        v[rng.random(n) < .1] = np.nan
        t[c] = v
    t, G, orient, _ = prepare(t)
    pr = PairRule(t, "am", "revel", "R1", orient)
    r = pr.ap_stats(np.ones(len(pr.g)))
    keep = t.am.notna() & t.revel.notna()
    d = t.loc[keep]
    y = d.y.to_numpy()
    u = (d.k <= 3).to_numpy() & (y == 0)
    o = (y == 0) & ~u
    share = (y == 1).sum() / len(d)
    w = np.where(y == 1, 1.0, np.where(o, (y == 1).sum() * (1 - share) / share / o.sum(), 0.0))
    np.testing.assert_allclose(r["AP_A_O"], average_precision_score(y, d.am, sample_weight=w), atol=1e-12)
    np.testing.assert_allclose(r["AP_B_target"], average_precision_score(y, d.revel), atol=1e-12)
    a = pr.auroc_stats(np.ones(len(pr.g)))
    np.testing.assert_allclose(a["W_S"], u.sum() / (y == 0).sum(), atol=1e-12)
    print("ap_vep self-tests passed: O and target AP against scikit-learn; W_S")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    else:
        main(*sys.argv[1:3])
