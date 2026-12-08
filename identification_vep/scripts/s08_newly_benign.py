"""VEP phase 1a, step 3 (secondary): the three confirmatory comparisons on newly benign VUS.

Pre-registration: prereg/PREREG_phase1a_vus_cohort.md (sha256 in prereg/PREREG_phase1a.sha256).
Usage: python -I s08_newly_benign.py <project_root> [replicates] [min_negatives] [min_genes]
Inputs (work/): target.parquet (s03), s04_results.tsv, s05_vus_target.tsv,
                s07_cohort_followup.tsv.gz
Outputs (work/): s08_results.tsv, s08_summary.txt
Scores, the orientation rule, common support, the AUROC and the gene bootstrap follow s04/s05.
The defaults (1,000 replicates; a set needs >= 100 negatives scored by both models from >= 20
genes) are the pre-registered values; other values are for toy checks only.
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = sys.argv[1]
B = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
MIN_NEG = int(sys.argv[3]) if len(sys.argv) > 3 else 100
MIN_GENES = int(sys.argv[4]) if len(sys.argv) > 4 else 20
SEED = 20261203
W = os.path.join(ROOT, "work")
K = 6
OUT = []


def say(s=""):
    print(s, flush=True)
    OUT.append(s)


def strata(af):
    af = pd.Series(af, dtype=float)
    return np.select([af.isna() | (af <= 0), af <= 1e-4, af <= 1e-3, af <= 1e-2, af <= 5e-2],
                     [0, 1, 2, 3, 4], 5).astype(int)


# ---------------- newly benign cohort records (s07) ----------------
c = pd.read_csv(os.path.join(W, "s07_cohort_followup.tsv.gz"), sep="\t", dtype=str, keep_default_na=False,
                usecols=["vid", "stars", "region", "cat_primary"])
c = c[(c.stars.astype(int) >= 1) & (c.cat_primary == "BLB_1plus")]
nb_region = dict(zip(c.vid, c.region))
say(f"Newly benign cohort records (baseline VUS >=1 star, B/LB >=1 star at follow-up): {len(c):,} "
    f"(O {int((c.region == 'O').sum()):,}, U {int((c.region == 'U').sum()):,})")

# ---------------- target and orientation (as s04/s05) ----------------
t = pd.read_parquet(os.path.join(W, "target.parquet"))
assert (strata(t.af_max.to_numpy()) == t.k.to_numpy()).all(), "strata differ from s03"
genes, gidx = np.unique(t.gene.to_numpy(), return_inverse=True)
t["gidx"] = gidx
G = len(genes)
t["ESM1b_comb"] = t["pg_ESM1b"].fillna(t["esm1b"])
t["nb"] = t.vid.astype(str).map(nb_region).fillna("")
assert (t.y[t.nb != ""] == 0).all(), "a newly benign record is a target positive"
for reg in ("O", "U"):
    n_in = int(((t.nb == reg) & (t.y == 0)).sum())
    n_all = int((c.region == reg).sum())
    say(f"   {reg}: in the 2026 target negatives {n_in:,}; not in the target (dropouts) {n_all - n_in:,}")
ORIENT = {"am": 1.0, "revel": 1.0}
for col in ("pg_BayesDel (addAF)", "pg_BayesDel (noAF)", "ESM1b_comb"):
    m = t[col].notna() & t.revel.notna()
    rho = t.loc[m, col].rank().corr(t.loc[m, "revel"].rank())
    ORIENT[col] = 1.0 if rho > 0 else -1.0
    say(f"orientation {col:22s} Spearman with REVEL {rho:+.3f} -> {ORIENT[col]:+.0f}")


class Pair:  # copied from s05
    def __init__(self, a, b):
        sa = ORIENT[a] * t[a].to_numpy(dtype=float)
        sb = ORIENT[b] * t[b].to_numpy(dtype=float)
        keep = ~np.isnan(sa) & ~np.isnan(sb)
        self.d = t.loc[keep].reset_index(drop=True)
        self.y = self.d.y.to_numpy()
        self.g = self.d.gidx.to_numpy()
        self.k = self.d.k.to_numpy()
        self.inv = [np.unique(s, return_inverse=True)[1] for s in (sa[keep], sb[keep])]

    def auroc(self, m, w, negmask):
        inv = self.inv[m]
        ng = inv.max() + 1
        pos = self.y == 1
        neg = (self.y == 0) & negmask
        pw = np.bincount(inv[pos], weights=w[pos], minlength=ng)
        nw = np.bincount(inv[neg], weights=w[neg], minlength=ng)
        gt = np.cumsum(pw[::-1])[::-1] - pw
        den = pw.sum() * nw.sum()
        return float(np.dot(nw, gt + 0.5 * pw) / den) if den > 0 else np.nan


PAIRS = [("pg_BayesDel (addAF)", "pg_BayesDel (noAF)"), ("am", "ESM1b_comb"), ("am", "revel")]
s04 = pd.read_csv(os.path.join(W, "s04_results.tsv"), sep="\t")
s05 = pd.read_csv(os.path.join(W, "s05_vus_target.tsv"), sep="\t")
rows = []
for a, b in PAIRS:
    p = Pair(a, b)
    neg = p.y == 0
    nb = p.d.nb.to_numpy()
    sets = {"O": neg & (nb == "O"), "U": neg & (nb == "U"), "all": neg & (nb != "")}
    o_r1 = neg & (p.k >= 4)
    info = {}
    for s, m in sets.items():
        n, ng = int(m.sum()), int(len(np.unique(p.g[m])))
        info[s] = (n, ng, n >= MIN_NEG and ng >= MIN_GENES)
    run = [s for s in sets if info[s][2]]

    def stats(w, point=False):
        r = {"D_O_R1": p.auroc(0, w, o_r1) - p.auroc(1, w, o_r1)}
        if point:
            r["D_target"] = p.auroc(0, w, neg) - p.auroc(1, w, neg)
        for s in run:
            r[f"A_{s}"], r[f"B_{s}"] = p.auroc(0, w, sets[s]), p.auroc(1, w, sets[s])
            r[f"D_{s}"] = r[f"A_{s}"] - r[f"B_{s}"]
        return r

    point = stats(np.ones(len(p.d)), point=True)
    ref = s04[(s04.A == a) & (s04.B == b) & (s04.rule == "R1")].iloc[0]
    dvus = s05[(s05.A == a) & (s05.B == b) & (s05.row == "D_vus")].iloc[0]
    say()
    say(f"== {a} vs {b}: positives scored by both {int((p.y == 1).sum()):,}")
    say(f"   checks: D_target {point['D_target']:+.6f} (s04 {ref.D_target:+.6f}); "
        f"D_O(R1) {point['D_O_R1']:+.6f} (s04 {ref.D_O:+.6f})")
    rng = np.random.default_rng(SEED)
    boot = []
    for _ in range(B):
        cnt = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
        boot.append(stats(cnt[p.g]))
    bt = pd.DataFrame(boot)

    def ci(key):
        x = bt[key].to_numpy(dtype=float)
        x = x[~np.isnan(x)]
        return (np.percentile(x, 2.5), np.percentile(x, 97.5), len(x)) if len(x) else (np.nan, np.nan, 0)

    do, do_lo, do_hi = point["D_O_R1"], *ci("D_O_R1")[:2]
    rows.append(dict(A=a, B=b, row="D_O_R1 (s04)", delta=do, lo=do_lo, hi=do_hi, replicates=B))
    rows.append(dict(A=a, B=b, row="D_target (s04)", delta=point["D_target"]))
    rows.append(dict(A=a, B=b, row="D_vus (s05)", delta=dvus.delta, lo=dvus.lo, hi=dvus.hi))
    say(f"   reference: Delta_O (R1) {do:+.4f} [{do_lo:+.4f}, {do_hi:+.4f}]; Delta_target "
        f"{point['D_target']:+.4f}; Delta_VUS (s05) {dvus.delta:+.4f} [{dvus.lo:+.4f}, {dvus.hi:+.4f}]")
    for s in sets:
        n, ng, ok = info[s]
        row = dict(A=a, B=b, row=f"newly_benign_{s}", n_neg=n, genes=ng, analysed=ok)
        if ok:
            lo, hi, nb_def = ci(f"D_{s}")
            row.update(auroc_A=point[f"A_{s}"], auroc_B=point[f"B_{s}"], delta=point[f"D_{s}"], lo=lo, hi=hi,
                       replicates=nb_def)
            say(f"   newly benign {s:3}: {n:,} negatives in {ng:,} genes; AUROC A {point[f'A_{s}']:.4f}, "
                f"B {point[f'B_{s}']:.4f}; Delta_new {point[f'D_{s}']:+.4f} [{lo:+.4f}, {hi:+.4f}]")
        else:
            say(f"   newly benign {s:3}: {n:,} negatives in {ng:,} genes; below the minimum "
                f"({MIN_NEG} negatives, {MIN_GENES} genes): counts only")
        rows.append(row)
    if info["all"][2]:
        dv, dv_lo, dv_hi = point["D_all"], *ci("D_all")[:2]
        if np.sign(dv) != np.sign(do) and (dv_lo > 0 or dv_hi < 0):
            lab = "reversal"
        elif abs(dv) <= 0.5 * abs(do):
            lab = "shrinkage"
        elif np.sign(dv) == np.sign(do) and abs(dv) > abs(do) and abs(dv - do) > (do_hi - do_lo) / 2:
            lab = "amplification"
        else:
            lab = "stable"
        rows.append(dict(A=a, B=b, row="label_all_vs_R1_O", label=lab))
        say(f"   label (all newly benign vs R1's Delta_O): {lab}")
    if info["O"][2] and info["U"][2]:
        cn = abs(point["D_U"] - point["D_O"])
        x = (bt["D_U"] - bt["D_O"]).abs().to_numpy(dtype=float)
        x = x[~np.isnan(x)]
        rows.append(dict(A=a, B=b, row="c_new", delta=cn, lo=np.percentile(x, 2.5), hi=np.percentile(x, 97.5),
                         replicates=len(x)))
        say(f"   c_new = |Delta_new,U - Delta_new,O| = {cn:.4f}")

pd.DataFrame(rows).to_csv(os.path.join(W, "s08_results.tsv"), sep="\t", index=False)
with open(os.path.join(W, "s08_summary.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
