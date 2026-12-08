"""VEP phase 0b: the three confirmatory comparisons under a VUS-matched target.

Pre-registration: prereg/PREREG_phase0b_vus_target.md (sha256 in prereg/PREREG_phase0b.sha256).
Usage: python -I s05_vus_target.py <project_root> [replicates]
Inputs (work/): target.parquet (s03), clinvar_missense_snv.tsv.gz (s01).
Outputs (work/): s05_vus_target.tsv, s05_summary.txt.
Scores, orientation rule, common support and the weighted AUROC follow s04.
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = sys.argv[1]
B = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
SEED = 20261202
W = os.path.join(ROOT, "work")
K = 6
OUT = []


def say(s=""):
    print(s)
    OUT.append(s)


def strata(af):
    af = pd.Series(af, dtype=float)
    return np.select([af.isna() | (af <= 0), af <= 1e-4, af <= 1e-3, af <= 1e-2, af <= 5e-2],
                     [0, 1, 2, 3, 4], 5).astype(int)


# ---------------- VUS frequency profile (label-free) ----------------
c = pd.read_csv(os.path.join(W, "clinvar_missense_snv.tsv.gz"), sep="\t",
                usecols=["cls", "stars", "af_max"], low_memory=False)
v_all = c[c.cls == "VUS"]
v = v_all[v_all.stars >= 1]
pi_vus = np.bincount(strata(v.af_max), minlength=K) / len(v)
say(f"VUS (>=1 star) n={len(v):,}; stratum shares " +
    "  ".join(f"k{k} {pi_vus[k]:.6f}" for k in range(K)))
say(f"VUS all review levels n={len(v_all):,}; af_max > 1%: {int((v_all.af_max > 0.01).sum())}; "
    f">=1 star af_max > 1%: {int((v.af_max > 0.01).sum())}")
say(f"R1 W under the VUS-matched target: {1 - pi_vus[4] - pi_vus[5]:.6f}")

# ---------------- target and orientation (as s04) ----------------
t = pd.read_parquet(os.path.join(W, "target.parquet"))
assert (strata(t.af_max.to_numpy()) == t.k.to_numpy()).all(), "strata differ from s03"
genes, gidx = np.unique(t.gene.to_numpy(), return_inverse=True)
t["gidx"] = gidx
G = len(genes)
t["ESM1b_comb"] = t["pg_ESM1b"].fillna(t["esm1b"])
ORIENT = {"am": 1.0, "revel": 1.0}
for col in ("pg_BayesDel (addAF)", "pg_BayesDel (noAF)", "ESM1b_comb"):
    m = t[col].notna() & t.revel.notna()
    rho = t.loc[m, col].rank().corr(t.loc[m, "revel"].rank())
    ORIENT[col] = 1.0 if rho > 0 else -1.0
    say(f"orientation {col:22s} Spearman with REVEL {rho:+.3f} -> {ORIENT[col]:+.0f}")


class Pair:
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
rows = []
for a, b in PAIRS:
    p = Pair(a, b)
    neg = p.y == 0
    n_k = np.array([int(np.sum(neg & (p.k == k))) for k in range(K)])
    avail = n_k > 0
    lost = float(pi_vus[~avail].sum())
    piv = np.where(avail, pi_vus, 0.0)
    piv = piv / piv.sum()

    def stats(cnt):
        w = cnt.astype(float)
        wv = w.copy()
        for k in range(K):
            m = neg & (p.k == k)
            s = w[m].sum()
            wv[m] = w[m] * piv[k] / s if s > 0 else 0.0
        r = {}
        for k in range(K):
            m = neg & (p.k == k)
            aa, bb = p.auroc(0, w, m), p.auroc(1, w, m)
            r[f"A_k{k}"], r[f"B_k{k}"], r[f"D_k{k}"] = aa, bb, aa - bb
        r["D_target"] = p.auroc(0, w, neg) - p.auroc(1, w, neg)
        o = neg & (p.k >= 4)
        r["D_O_R1"] = p.auroc(0, w, o) - p.auroc(1, w, o)
        r["A_vus"], r["B_vus"] = p.auroc(0, wv, neg), p.auroc(1, wv, neg)
        r["D_vus"] = r["A_vus"] - r["B_vus"]
        return r

    point = stats(np.ones(len(p.d)))
    d_sum = sum(piv[k] * point[f"D_k{k}"] for k in range(K) if avail[k])
    ref = s04[(s04.A == a) & (s04.B == b) & (s04.rule == "R1")].iloc[0]
    say()
    say(f"== {a} vs {b}: positives {int((p.y == 1).sum()):,}, negatives {int(neg.sum()):,}, "
        f"genes {p.d.gene.nunique():,}")
    say(f"   checks: D_target {point['D_target']:+.6f} (s04 {ref.D_target:+.6f}); D_O(R1) "
        f"{point['D_O_R1']:+.6f} (s04 {ref.D_O:+.6f}); D_VUS weighted {point['D_vus']:+.8f} vs "
        f"sum over strata {d_sum:+.8f}; VUS weight lost to empty strata {lost:.6f}")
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

    pi_b = n_k / n_k.sum()
    say(f"   {'stratum':8} {'neg (both scored)':>17} {'share target':>12} {'share VUS':>10} "
        f"{'AUROC A':>8} {'AUROC B':>8} {'Delta_k':>8}  95% interval")
    for k in range(K):
        lo, hi, nb = ci(f"D_k{k}")
        say(f"   k{k:<7} {n_k[k]:>17,} {pi_b[k]:>12.4f} {pi_vus[k]:>10.6f} "
            f"{point[f'A_k{k}']:>8.4f} {point[f'B_k{k}']:>8.4f} {point[f'D_k{k}']:>+8.4f}  "
            f"[{lo:+.4f}, {hi:+.4f}]" + ("" if nb == B else f" ({nb} replicates defined)"))
        rows.append(dict(A=a, B=b, row=f"k{k}", n_neg=n_k[k], share_target=pi_b[k],
                         share_vus=pi_vus[k], auroc_A=point[f"A_k{k}"], auroc_B=point[f"B_k{k}"],
                         delta=point[f"D_k{k}"], lo=lo, hi=hi, replicates=nb))
    out = {}
    for key in ("D_target", "D_O_R1", "D_vus"):
        lo, hi, _ = ci(key)
        out[key] = (point[key], lo, hi)
        rows.append(dict(A=a, B=b, row=key, delta=point[key], lo=lo, hi=hi, replicates=B,
                         auroc_A=point.get("A_vus") if key == "D_vus" else np.nan,
                         auroc_B=point.get("B_vus") if key == "D_vus" else np.nan))
    do, do_lo, do_hi = out["D_O_R1"]
    dv, dv_lo, dv_hi = out["D_vus"]
    if np.sign(dv) != np.sign(do) and (dv_lo > 0 or dv_hi < 0):
        lab = "reversal"
    elif abs(dv) <= 0.5 * abs(do):
        lab = "shrinkage"
    elif np.sign(dv) == np.sign(do) and abs(dv) > abs(do) and abs(dv - do) > (do_hi - do_lo) / 2:
        lab = "amplification"
    else:
        lab = "stable"
    rows.append(dict(A=a, B=b, row="label_vs_R1_O", delta=np.nan, label=lab))
    for key, name in (("D_O_R1", "Delta_O (R1, k4+k5)"), ("D_target", "Delta_target (uniform)"),
                      ("D_vus", "Delta_VUS (VUS-matched)")):
        x = out[key]
        say(f"   {name:25s} {x[0]:+.4f} [{x[1]:+.4f}, {x[2]:+.4f}]")
    say(f"   AUROC under the VUS-matched target: A {point['A_vus']:.4f}, B {point['B_vus']:.4f}; "
        f"label relative to R1's Delta_O: {lab}")

pd.DataFrame(rows).to_csv(os.path.join(W, "s05_vus_target.tsv"), sep="\t", index=False)
with open(os.path.join(W, "s05_summary.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
