"""Build the declared target, compute W for each rule, check coverage and score sources.

Usage: python -I s03_target_W_coverage.py <project_root>
Label-free except for class membership: computes no predictor performance.
Outputs (work/): target.parquet (target rows with all scores), s03_summary.txt
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = sys.argv[1]
W = os.path.join(ROOT, "work")
out = []


def say(msg=""):
    print(msg, flush=True)
    out.append(msg)


cols = ["chrom", "pos", "ref", "alt", "vid", "gene", "n_genes", "cls", "stars", "af_max",
        "uniprot", "protein_variant", "am", "revel", "esm1b", "eve", "esmcsv_common"]
cv = pd.read_csv(os.path.join(W, "clinvar_missense_scored.tsv.gz"), sep="\t", usecols=cols,
                 dtype={"chrom": str, "pos": str, "vid": str, "gene": str, "uniprot": str,
                        "protein_variant": str, "esmcsv_common": str}, keep_default_na=False,
                 na_values={"am": [""], "revel": [""], "esm1b": [""], "eve": [""], "af_max": [""]})
cv["stars"] = cv.stars.astype(int)
t = cv[cv.cls.isin(["P", "B"]) & (cv.stars >= 1)].copy()
t["y"] = (t.cls == "P").astype(np.int8)
af = t.af_max.astype(float)
t["k"] = np.select([af.isna() | (af <= 0), af <= 1e-4, af <= 1e-3, af <= 1e-2, af <= 5e-2],
                   [0, 1, 2, 3, 4], default=5).astype(np.int8)
mend = set(open(os.path.join(W, "mendelian_genes.txt"), encoding="utf-8").read().split())
t["mendelian"] = t.gene.isin(mend)

# ProteinGym scores, attached by (UniProt, protein change).
pg = pd.read_csv(os.path.join(W, "proteingym_mapped.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
score_cols = list(pg.columns[pg.columns.get_loc("clinvar_keys") + 1:])
pg = pg[pg.uniprot != ""].drop_duplicates(["uniprot", "mutant"])
pgs = pg.set_index(["uniprot", "mutant"])[score_cols + ["label"]]
pgs = pgs.rename(columns={c: "pg_" + c for c in score_cols}).rename(columns={"label": "pg_label"})
t = t.join(pgs, on=["uniprot", "protein_variant"])
for c in score_cols:
    t["pg_" + c] = pd.to_numeric(t["pg_" + c].replace("", np.nan), errors="coerce")

neg = t[t.y == 0]
pos = t[t.y == 1]
say(f"Declared target: {len(pos):,} positives, {len(neg):,} negatives (>=1 star missense SNVs, ClinVar 2026-11-29)")
say(f"Genes: {t.gene.nunique():,} in the target; Mendelian genes listed: {len(mend):,}")
say("Negatives by frequency stratum k (k0 unobserved ... k5 > 5%): " +
    ", ".join(f"k{k}={int((neg.k == k).sum()):,}" for k in range(6)))
say("Positives by frequency stratum k: " + ", ".join(f"k{k}={int((pos.k == k).sum()):,}" for k in range(6)))

rules = {
    "R1 common-variant benign (O = AF > 1%)": neg.k <= 3,
    "R2 benign >= 2 stars (U = 1 star)": neg.stars == 1,
    "R3 CAGI6 (O = AF <= 5% in a Mendelian gene)": (neg.k == 5) | ~neg.mendelian,
}
say()
say("Excluded share W of the full target negatives:")
for name, u in rules.items():
    say(f"  {name}: W = {u.mean():.4f}  (U = {int(u.sum()):,}, O = {int((~u).sum()):,})")

# Coverage of each score source on the target.
src = {"AlphaMissense": t.am, "REVEL (Zenodo)": t.revel, "ESM1b (ESM1b table)": t.esm1b,
       "EVE (ESM1b table)": t.eve}
src.update({f"{c} (ProteinGym)": t["pg_" + c] for c in score_cols})
say()
say("Coverage on the target (positives / negatives with a score):")
for name, s in src.items():
    ok = s.notna()
    say(f"  {name:32s} {int((ok & (t.y == 1)).sum()):>7,} / {int((ok & (t.y == 0)).sum()):>7,}")

# Feasibility check 2: R1's U with scores from at least three predictors.
t["esm1b_any"] = t["pg_ESM1b"].notna() | t.esm1b.notna()
t["eve_any"] = t["pg_EVE"].notna() | t.eve.notna()
n_core = t.am.notna().astype(int) + t.revel.notna().astype(int) + t.esm1b_any.astype(int) + t.eve_any.astype(int)
n_all = n_core + t[["pg_" + c for c in score_cols if c not in ("ESM1b", "EVE", "REVEL")]].notna().sum(axis=1)
u1 = (t.y == 0) & (t.k <= 3)
for label, cnt in (("AlphaMissense/REVEL/ESM1b/EVE", n_core), ("any of the 31+ sources", n_all)):
    m = u1 & (cnt >= 3)
    say(f"R1 U benign with >=3 predictors ({label}): {int(m.sum()):,} variants in {t.gene[m].nunique():,} genes")

# Score-source consistency (label-free): the same predictor from two sources.
say()
say("Same predictor, two sources (rows with both):")
for a, b, name in (("pg_ESM1b", "esm1b", "ESM1b ProteinGym vs ESM1b table"),
                   ("pg_EVE", "eve", "EVE ProteinGym vs ESM1b table"),
                   ("pg_REVEL", "revel", "REVEL ProteinGym vs Zenodo")):
    m = t[a].notna() & t[b].notna()
    x, y = t.loc[m, a].to_numpy(), t.loc[m, b].to_numpy()
    if m.sum() > 2:
        r = np.corrcoef(x, y)[0, 1]
        rs = pd.Series(x).rank().corr(pd.Series(y).rank())
        same = np.mean(np.isclose(x, y, atol=1e-3))
        flip = np.mean(np.isclose(x, -y, atol=1e-3))
        say(f"  {name}: n={int(m.sum()):,}, Pearson {r:+.4f}, Spearman {rs:+.4f}, "
            f"equal within 1e-3: {same:.3f}, equal to minus: {flip:.3f}")
lab = t.pg_label.notna()
agree = ((t.pg_label == "Pathogenic") & (t.y == 1)) | ((t.pg_label == "Benign") & (t.y == 0))
say(f"ProteinGym label agrees with the current ClinVar class: {int(agree[lab].sum()):,} of {int(lab.sum()):,}")

t.to_parquet(os.path.join(W, "target.parquet"), index=False)
open(os.path.join(W, "s03_summary.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
