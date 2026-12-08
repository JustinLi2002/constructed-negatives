"""Regional AUROC decomposition for the pre-registered comparisons (prereg/PREREG_phase0.md).

Usage: python -I s04_regional_auroc.py <project_root> [replicates]
Input: work/target.parquet (s03). Outputs (work/): s04_results.tsv, s04_ranking.tsv,
s04_summary.txt. Every score is oriented so that higher means more likely pathogenic;
the orientation of each source is fixed in ORIENT below from label-free checks (s03).
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = sys.argv[1]
B = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
SEED = 20261201
W = os.path.join(ROOT, "work")

t = pd.read_parquet(os.path.join(W, "target.parquet"))
genes, gidx = np.unique(t.gene.to_numpy(), return_inverse=True)
t["gidx"] = gidx
G = len(genes)
# Confirmatory pair 2: ProteinGym ESM1b where available, otherwise the ESM1b table
# (the two agree: Pearson 0.9996, s03).
t["ESM1b_comb"] = t["pg_ESM1b"].fillna(t["esm1b"])

# Orientation (Amendment 1): +1 means higher = more pathogenic. Set without labels, by the
# sign of each score's Spearman correlation with the Zenodo REVEL score on target rows.
PG_COLS = [c for c in t.columns if c.startswith("pg_") and c != "pg_label"]
ORIENT = {"am": 1.0, "revel": 1.0}
for c in PG_COLS + ["esm1b", "eve", "ESM1b_comb"]:
    m = t[c].notna() & t.revel.notna()
    rho = t.loc[m, c].rank().corr(t.loc[m, "revel"].rank())
    ORIENT[c] = 1.0 if rho > 0 else -1.0
    print(f"orientation {c:28s} Spearman with REVEL {rho:+.3f} (n={int(m.sum()):,}) -> {ORIENT[c]:+.0f}")


def oriented(col):
    return ORIENT[col] * t[col].to_numpy(dtype=float)


RULES = {  # rule -> (U mask over negatives, list of (tier name, mask) within O)
    "R1": (lambda d: d.k <= 3, lambda d: [("k4", d.k == 4), ("k5", d.k == 5)]),
    "R2": (lambda d: d.stars == 1, lambda d: [("2star", d.stars == 2), ("3+star", d.stars >= 3)]),
    "R3": (lambda d: (d.k == 5) | ~d.mendelian,
           lambda d: [(f"k{k}", (d.k == k) & d.mendelian) for k in range(5)]),
}


class Pair:
    """Precomputed tie groups for one model pair on its common support."""

    def __init__(self, a, b):
        sa, sb = oriented(a), oriented(b)
        keep = ~np.isnan(sa) & ~np.isnan(sb)
        self.d = t.loc[keep].reset_index(drop=True)
        self.y = self.d.y.to_numpy()
        self.g = self.d.gidx.to_numpy()
        self.inv = []
        for s in (sa[keep], sb[keep]):
            _, inv = np.unique(s, return_inverse=True)
            self.inv.append(inv)

    def auroc(self, m, w, negmask):
        """Weighted AUROC of model m (0 or 1): all positives vs negatives in negmask."""
        inv = self.inv[m]
        ng = inv.max() + 1
        pos = self.y == 1
        neg = (self.y == 0) & negmask
        pw = np.bincount(inv[pos], weights=w[pos], minlength=ng)
        nw = np.bincount(inv[neg], weights=w[neg], minlength=ng)
        gt = np.cumsum(pw[::-1])[::-1] - pw
        den = pw.sum() * nw.sum()
        return float(np.dot(nw, gt + 0.5 * pw) / den) if den > 0 else np.nan


def analyse(a, b, rule, rng_seed):
    p = Pair(a, b)
    d = p.d
    negall = d.y.to_numpy() == 0
    umask = RULES[rule][0](d).to_numpy() & negall
    omask = negall & ~umask
    tiers = [(n, m.to_numpy() & omask) for n, m in RULES[rule][1](d)]
    tiers = [(n, m) for n, m in tiers if m.sum() > 0]

    def stats(w):
        ws = w[negall].sum()
        wu = w[umask].sum() / ws
        res = {"W_S": wu}
        for reg, msk in (("O", omask), ("U", umask), ("target", negall)):
            aa, bb = p.auroc(0, w, msk), p.auroc(1, w, msk)
            res[f"A_{reg}"], res[f"B_{reg}"], res[f"D_{reg}"] = aa, bb, aa - bb
        hs = [abs(p.auroc(0, w, m) - p.auroc(1, w, m) - res["D_O"]) for _, m in tiers]
        res["h"] = max(hs) if hs else np.nan
        res["c"] = abs(res["D_U"] - res["D_O"])
        res["c_star"] = abs(res["D_O"]) / wu if wu > 0 else np.inf
        res["identity_err"] = res["D_target"] - ((1 - wu) * res["D_O"] + wu * res["D_U"])
        return res

    w1 = np.ones(len(d))
    point = stats(w1)
    rng = np.random.default_rng(rng_seed)
    boot = []
    for _ in range(B):
        cnt = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
        boot.append(stats(cnt[p.g]))
    bt = pd.DataFrame(boot)
    row = {"A": a, "B": b, "rule": rule, "n_pos": int((d.y == 1).sum()), "n_O": int(omask.sum()),
           "n_U": int(umask.sum()), "genes": int(d.gene.nunique()),
           "tiers_in_O": ",".join(n for n, _ in tiers)}
    for k, v in point.items():
        row[k] = v
        if k in ("D_O", "D_U", "D_target", "c", "c_star", "h", "W_S"):
            row[k + "_lo"], row[k + "_hi"] = np.nanpercentile(bt[k], [2.5, 97.5])
    do, dt = row["D_O"], row["D_target"]
    if np.sign(dt) != np.sign(do) and (row["D_target_lo"] > 0 or row["D_target_hi"] < 0):
        lab = "reversal"
    elif abs(dt) <= 0.5 * abs(do):
        lab = "shrinkage"
    elif np.sign(dt) == np.sign(do) and abs(dt) > abs(do) and \
            row["c"] > (row["D_O_hi"] - row["D_O_lo"]) / 2:
        lab = "amplification"
    else:
        lab = "stable"
    row["outcome"] = lab
    row["c_gt_cstar"] = row["c"] > row["c_star"]
    row["c_gt_h"] = row["c"] > row["h"]
    return row


def ranking():
    """Exploratory: rank AlphaMissense and every ProteinGym predictor by AUROC within O
    and on the target, on the variants scored by all of them (point estimates only)."""
    cols = ["am"] + PG_COLS
    d = t.dropna(subset=cols).reset_index(drop=True)
    y = d.y.to_numpy()
    rows = []
    for rule in ("R1", "R2", "R3"):
        u = RULES[rule][0](d).to_numpy() & (y == 0)
        o = (y == 0) & ~u
        for c in cols:
            s = ORIENT[c] * d[c].to_numpy(dtype=float)
            _, inv = np.unique(s, return_inverse=True)
            ng = inv.max() + 1
            pw = np.bincount(inv[y == 1], minlength=ng).astype(float)
            gt = np.cumsum(pw[::-1])[::-1] - pw
            res = {"rule": rule, "predictor": c, "n_pos": int((y == 1).sum()), "n_O": int(o.sum()),
                   "n_U": int(u.sum())}
            for reg, msk in (("O", o), ("U", u), ("target", y == 0)):
                nw = np.bincount(inv[msk], minlength=ng).astype(float)
                res["auroc_" + reg] = float(np.dot(nw, gt + 0.5 * pw) / (pw.sum() * nw.sum()))
            rows.append(res)
    r = pd.DataFrame(rows)
    lines = []
    for rule, g in r.groupby("rule"):
        tau = g.auroc_O.corr(g.auroc_target, method="kendall")
        a, b = g.auroc_O.to_numpy(), g.auroc_target.to_numpy()
        flips = sum(1 for i in range(len(a)) for j in range(i + 1, len(a))
                    if (a[i] - a[j]) * (b[i] - b[j]) < 0)
        npairs = len(a) * (len(a) - 1) // 2
        lines.append(f"ranking {rule}: {len(d):,} variants, {len(a)} predictors, Kendall tau(O, target) "
                     f"= {tau:.3f}, pairwise order changes {flips} of {npairs}")
    r.to_csv(os.path.join(W, "s04_ranking.tsv"), sep="\t", index=False)
    return lines


if __name__ == "__main__":
    PAIRS = [
        ("pg_BayesDel (addAF)", "pg_BayesDel (noAF)", "confirmatory"),
        ("am", "ESM1b_comb", "confirmatory"),
        ("am", "revel", "confirmatory"),
        ("pg_ClinPred", "pg_ESM1b", "exploratory"),
        ("pg_MetaRNN", "pg_EVE", "exploratory"),
        ("pg_ESM1b", "pg_EVE", "exploratory"),
    ]
    rows = []
    for i, (a, b, kind) in enumerate(PAIRS):
        for j, rule in enumerate(("R1", "R2", "R3")):
            r = analyse(a, b, rule, SEED + 100 * i + j)
            r["kind"] = kind
            rows.append(r)
            print(f"{kind:13s} {a} vs {b} {rule}: W_S={r['W_S']:.3f} D_O={r['D_O']:+.4f} "
                  f"D_U={r['D_U']:+.4f} D_target={r['D_target']:+.4f} "
                  f"[{r['D_target_lo']:+.4f}, {r['D_target_hi']:+.4f}] c={r['c']:.4f} "
                  f"c*={r['c_star']:.4f} h={r['h']:.4f} -> {r['outcome']}", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(W, "s04_results.tsv"), sep="\t", index=False)
    for line in ranking():
        print(line, flush=True)
