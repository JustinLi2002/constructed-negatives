"""VEP phase 1a, step 2: link the baseline VUS cohort to the follow-up release (2026-11-29).

Pre-registration: prereg/PREREG_phase1a_vus_cohort.md (sha256 in prereg/PREREG_phase1a.sha256).
Usage: python -I s07_link_followup.py <project_root> [replicates]
Inputs: work/s06_baseline_missense_snv.tsv.gz (s06), data/clinvar/clinvar.vcf.gz
Outputs (work/):
  s07_cohort_followup.tsv.gz  one row per baseline missense VUS with a unique VariationID (any
                              review level): baseline fields, region, stratum, follow-up fields,
                              primary and S1 categories
  s07_main.tsv                main table (primary, S1, S2): counts by category and event share
  s07_derived.tsv             p_O, p_U, p_O/p_U, p_O - p_U, s_U with intervals
  s07_strata.tsv              baseline stratum x follow-up category (primary)
  s07_revstat_followup.tsv    CLNREVSTAT values over all follow-up records
  s07_summary.txt
Parsing, classify() and the star map are copied unchanged from s01.
"""
import collections
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import beta

ROOT = sys.argv[1]
B = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
SEED = 20261203
VCF = os.path.join(ROOT, "data", "clinvar", "clinvar.vcf.gz")
W = os.path.join(ROOT, "work")
OUT = []


def say(s=""):
    print(s, flush=True)
    OUT.append(s)


# ---- copied unchanged from s01 ----
P_SET = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
B_SET = {"Benign", "Likely_benign", "Benign/Likely_benign"}
STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
}


def classify(clnsig):
    primary = clnsig.split("|")[0]
    if primary in P_SET:
        return "P"
    if primary in B_SET:
        return "B"
    if primary == "Uncertain_significance":
        return "VUS"
    if primary.startswith("Conflicting"):
        return "CONF"
    return "OTHER"


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None
# ---- end of the s01 copy ----


def strata(af):
    af = pd.Series(af, dtype=float)
    return np.select([af.isna() | (af <= 0), af <= 1e-4, af <= 1e-3, af <= 1e-2, af <= 5e-2],
                     [0, 1, 2, 3, 4], 5).astype(int)


CATS = ["BLB_1plus", "BLB_0", "PLP_1plus", "PLP_0", "VUS", "CONF", "OTHER", "UNMATCHED"]
CAT_NAME = {"BLB_1plus": "B/LB >=1*", "BLB_0": "B/LB 0*", "PLP_1plus": "P/LP >=1*", "PLP_0": "P/LP 0*",
            "VUS": "VUS", "CONF": "conflicting", "OTHER": "other", "UNMATCHED": "unmatched"}


def category(cls, stars):
    if cls == "B":
        return "BLB_1plus" if stars >= 1 else "BLB_0"
    if cls == "P":
        return "PLP_1plus" if stars >= 1 else "PLP_0"
    if cls in ("VUS", "CONF"):
        return cls
    return "OTHER"


def conf_side(conf):
    terms = {re.sub(r"\(\d+\)$", "", t) for t in conf.split("|") if t}
    ben = any(t in B_SET for t in terms)
    pat = any(t.startswith("Pathogenic") or t.startswith("Likely_pathogenic") for t in terms)
    return "both" if ben and pat else "benign_only" if ben else "pathogenic_only" if pat else "neither"


def cp(x, n):
    if n == 0:
        return np.nan, np.nan
    lo = 0.0 if x == 0 else float(beta.ppf(0.025, x, n - x + 1))
    hi = 1.0 if x == n else float(beta.ppf(0.975, x + 1, n - x))
    return lo, hi


# ---------------- 1. baseline (s06) ----------------
b = pd.read_csv(os.path.join(W, "s06_baseline_missense_snv.tsv.gz"), sep="\t", dtype=str,
                keep_default_na=False)
n_dup_base = int(((b.cls == "VUS") & (b.vid_dup == "1")).sum())
b = b[(b.cls == "VUS") & (b.vid_dup == "0")].reset_index(drop=True)
b["stars"] = b.stars.astype(int)
af0 = pd.to_numeric(b.af_max.replace("", np.nan))
b["region"] = np.where(af0 > 0.01, "O", "U")
b["k"] = strata(af0.to_numpy())
b["key"] = b.chrom + ":" + b.pos + ":" + b.ref + ":" + b.alt
b["cluster"] = np.where(b.gene != "", b.gene, "__nogene__" + b.vid)
want_vid = set(b.vid)
want_key = set(b.key)
say(f"Baseline missense VUS with a unique VariationID (any review level): {len(b):,}; "
    f">=1 star (the cohort): {int((b.stars >= 1).sum()):,}; excluded as duplicated VariationIDs: {n_dup_base:,}")

# ---------------- 2. follow-up release ----------------
F = collections.defaultdict(list)   # column lists for follow-up lines with a wanted VariationID or key
vid_idx, key_idx = {}, {}
revstat_n = collections.Counter()
n_total = 0


def add(index, k, i):
    prev = index.get(k)
    if prev is None:
        index[k] = i
    elif isinstance(prev, list):
        prev.append(i)
    else:
        index[k] = [prev, i]


with gzip.open(VCF, "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        n_total += 1
        chrom, pos, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")
        d = {}
        for kv in info.split(";"):
            k, _, v = kv.partition("=")
            d[k] = v
        revstat = d.get("CLNREVSTAT", "")
        revstat_n[revstat] += 1
        key = chrom + ":" + pos + ":" + ref + ":" + alt
        hv, hk = vid in want_vid, key in want_key
        if not (hv or hk):
            continue
        clnsig = d.get("CLNSIG", "")
        cls = classify(clnsig) if clnsig else "NONE"
        afs = [fnum(d.get(x)) for x in ("AF_EXAC", "AF_ESP", "AF_TGP")]
        known = [a for a in afs if a is not None]
        i = len(F["vid"])
        F["vid"].append(vid)
        F["key"].append(key)
        F["clnsig"].append(clnsig)
        F["cls"].append(cls)
        F["stars"].append(STARS.get(revstat, 0))
        F["revstat"].append(revstat)
        F["missense_snv"].append(d.get("CLNVC") == "single_nucleotide_variant"
                                 and "missense_variant" in d.get("MC", ""))
        F["af_max"].append(max(known) if known else np.nan)
        F["conf"].append(d.get("CLNSIGCONF", "") if cls == "CONF" else "")
        if hv:
            add(vid_idx, vid, i)
        if hk:
            add(key_idx, key, i)
say(f"Follow-up release: {VCF}; records read: {n_total:,}; lines kept (cohort VariationID or key): "
    f"{len(F['vid']):,}")

# ---------------- 3. categories ----------------
prim_i = np.full(len(b), -1)
s1_i = np.full(len(b), -1)
fu_lines = np.zeros(len(b), dtype=int)
for j, (vid, key) in enumerate(zip(b.vid, b.key)):
    v = vid_idx.get(vid)
    if isinstance(v, int):
        prim_i[j] = v
        fu_lines[j] = 1
        continue
    fu_lines[j] = 0 if v is None else len(v)
    kk = key_idx.get(key)
    if isinstance(kk, int):
        s1_i[j] = kk
for col in ("vid", "key", "clnsig", "cls", "stars", "revstat", "missense_snv", "af_max", "conf"):
    arr = np.array(F[col], dtype=object)
    b["fu_" + col] = np.where(prim_i >= 0, arr[np.maximum(prim_i, 0)] if len(arr) else None, None)
    b["s1_" + col] = np.where(s1_i >= 0, arr[np.maximum(s1_i, 0)] if len(arr) else None, None)
b["fu_vid_lines"] = fu_lines
b["cat_primary"] = [category(c, s) if i >= 0 else "UNMATCHED"
                    for c, s, i in zip(b.fu_cls, b.fu_stars, prim_i)]
s1cat = np.array([category(c, s) if i >= 0 else "UNMATCHED"
                  for c, s, i in zip(b.s1_cls, b.s1_stars, s1_i)], dtype=object)
b["cat_s1"] = np.where(prim_i >= 0, b.cat_primary.to_numpy(dtype=object), s1cat)
b["conf_side"] = [conf_side(c) if cat == "CONF" else "" for c, cat in zip(b.fu_conf, b.cat_primary)]

coh = b[b.stars >= 1].reset_index(drop=True)


# ---------------- 4. main table, derived quantities, bootstrap ----------------
def analyse(df, catcol, event, name):
    rows = []
    for reg in ("O", "U", "total"):
        m = np.ones(len(df), bool) if reg == "total" else (df.region == reg).to_numpy()
        n = int(m.sum())
        cnt = {c: int(((df[catcol] == c).to_numpy() & m).sum()) for c in CATS}
        x = sum(cnt[c] for c in event)
        lo, hi = cp(x, n)
        rows.append(dict(analysis=name, region=reg, n=n, **cnt, events=x, p=x / n if n else np.nan,
                         cp_lo=lo, cp_hi=hi))
    ev = df[catcol].isin(event).to_numpy()
    o = (df.region == "O").to_numpy()
    cl, ci = np.unique(df.cluster.to_numpy(), return_inverse=True)
    G = len(cl)
    nO = np.bincount(ci, weights=o.astype(float), minlength=G)
    xO = np.bincount(ci, weights=(o & ev).astype(float), minlength=G)
    nU = np.bincount(ci, weights=(~o).astype(float), minlength=G)
    xU = np.bincount(ci, weights=(~o & ev).astype(float), minlength=G)

    def q(a, c, d, e):
        pO = c / a if a > 0 else np.nan
        pU = e / d if d > 0 else np.nan
        return dict(p_O=pO, p_U=pU, ratio=pO / pU if pU > 0 else np.nan, diff=pO - pU,
                    s_U=e / (c + e) if c + e > 0 else np.nan)

    point = q(nO.sum(), xO.sum(), nU.sum(), xU.sum())
    rng = np.random.default_rng(SEED)
    boot = []
    for _ in range(B):
        w = np.bincount(rng.integers(0, G, G), minlength=G)
        boot.append(q(w @ nO, w @ xO, w @ nU, w @ xU))
    bt = pd.DataFrame(boot)
    der = []
    for key in ("p_O", "p_U", "ratio", "diff", "s_U"):
        x = bt[key].to_numpy(dtype=float)
        x = x[~np.isnan(x)]
        lo, hi = (np.percentile(x, 2.5), np.percentile(x, 97.5)) if len(x) else (np.nan, np.nan)
        c_lo, c_hi = np.nan, np.nan
        if key == "p_O":
            c_lo, c_hi = cp(int(xO.sum()), int(nO.sum()))
        elif key == "p_U":
            c_lo, c_hi = cp(int(xU.sum()), int(nU.sum()))
        elif key == "s_U":
            c_lo, c_hi = cp(int(xU.sum()), int(xO.sum() + xU.sum()))
        der.append(dict(analysis=name, quantity=key, estimate=point[key], boot_lo=lo, boot_hi=hi,
                        boot_defined=len(x), clusters=G, cp_lo=c_lo, cp_hi=c_hi))
    return rows, der


main_rows, der_rows = [], []
for df, catcol, event, name in ((coh, "cat_primary", ["BLB_1plus"], "primary"),
                                (coh, "cat_s1", ["BLB_1plus"], "S1_position_match"),
                                (b, "cat_primary", ["BLB_1plus", "BLB_0"], "S2_any_review_level")):
    r, dd = analyse(df, catcol, event, name)
    main_rows += r
    der_rows += dd
main = pd.DataFrame(main_rows)
der = pd.DataFrame(der_rows)
main.to_csv(os.path.join(W, "s07_main.tsv"), sep="\t", index=False)
der.to_csv(os.path.join(W, "s07_derived.tsv"), sep="\t", index=False)

say()
say("Follow-up window: 2023-12-03 to 2026-11-29 (1,092 days). Event: B/LB >=1 star in the follow-up "
    "release (S2: B/LB at any review level). Region R1 from baseline af_max.")
for name in ("primary", "S1_position_match", "S2_any_review_level"):
    say()
    say(f"== {name}")
    say(f"   {'region':6} {'baseline VUS':>12} " + " ".join(f"{CAT_NAME[c]:>11}" for c in CATS) +
        f" {'event %':>8}  Clopper-Pearson")
    for _, r in main[main.analysis == name].iterrows():
        say(f"   {r['region']:6} {int(r['n']):>12,} " + " ".join(f"{int(r[c]):>11,}" for c in CATS) +
            f" {100 * r['p']:>8.3f}  [{100 * r['cp_lo']:.3f}, {100 * r['cp_hi']:.3f}]")
    for _, r in der[der.analysis == name].iterrows():
        scale, unit = {"ratio": (1, ""), "diff": (100, " pp")}.get(r["quantity"], (100, " %"))
        extra = ("" if np.isnan(r["cp_lo"]) else
                 f"; Clopper-Pearson [{scale * r['cp_lo']:.4f}, {scale * r['cp_hi']:.4f}]")
        say(f"   {r['quantity']:6} {scale * r['estimate']:.4f}{unit}  gene-cluster 95% "
            f"[{scale * r['boot_lo']:.4f}, {scale * r['boot_hi']:.4f}] ({int(r['boot_defined'])} of {B} "
            f"replicates defined, {int(r['clusters']):,} clusters)" + extra)

# ---------------- 5. descriptive tables (primary) ----------------
x_all = int((coh.cat_primary == "BLB_1plus").sum())
srows = []
for k in range(6):
    m = (coh.k == k).to_numpy()
    cnt = {c: int(((coh.cat_primary == c).to_numpy() & m).sum()) for c in CATS}
    n = int(m.sum())
    srows.append(dict(k=f"k{k}", region="O" if k >= 4 else "U", n=n, **cnt,
                      p=cnt["BLB_1plus"] / n if n else np.nan,
                      share_of_events=cnt["BLB_1plus"] / x_all if x_all else np.nan))
st = pd.DataFrame(srows)
st.to_csv(os.path.join(W, "s07_strata.tsv"), sep="\t", index=False)
say()
say("By baseline stratum (primary):")
say(f"   {'k':3} {'R1':2} {'baseline VUS':>12} " + " ".join(f"{CAT_NAME[c]:>11}" for c in CATS) +
    f" {'event %':>8} {'share of events':>16}")
for _, r in st.iterrows():
    say(f"   {r['k']:3} {r['region']:2} {int(r['n']):>12,} " + " ".join(f"{int(r[c]):>11,}" for c in CATS) +
        f" {100 * r['p']:>8.3f} {100 * r['share_of_events']:>15.2f}%")

say()
say("Conflicting at follow-up (primary), by CLNSIGCONF terms:")
for reg in ("O", "U"):
    m = (coh.cat_primary == "CONF") & (coh.region == reg)
    c = collections.Counter(coh.conf_side[m])
    say(f"   {reg}: " + ", ".join(f"{s} {c[s]:,}" for s in ("benign_only", "pathogenic_only", "both", "neither")))
say("Other at follow-up (primary), first CLNSIG term:")
m = coh.cat_primary == "OTHER"
first = coh.fu_clnsig.fillna("").str.split("|").str[0].replace("", "(no CLNSIG)")
for t, n in first[m].value_counts().items():
    say(f"   {t}: {n:,} (O {int((m & (first == t) & (coh.region == 'O')).sum()):,})")
z = b[b.stars == 0]
say(f"Baseline missense VUS with 0 stars (outside the cohort): O {int((z.region == 'O').sum()):,}, "
    f"U {int((z.region == 'U').sum()):,}")

# ---------------- 6. diagnostics ----------------
mt = coh[coh.cat_primary != "UNMATCHED"]
fu_af = pd.to_numeric(mt.fu_af_max, errors="coerce")
b_af = pd.to_numeric(mt.af_max.replace("", np.nan))
af_diff = (fu_af.isna() != b_af.isna()) | (fu_af.notna() & b_af.notna() & (fu_af != b_af))
reg_fu = np.where(fu_af > 0.01, "O", "U")
say()
say("Diagnostics (cohort):")
say(f"   matched by VariationID: {len(mt):,} of {len(coh):,}; unmatched: {int((coh.cat_primary == 'UNMATCHED').sum()):,} "
    f"(VariationID absent {int(((coh.cat_primary == 'UNMATCHED') & (coh.fu_vid_lines == 0)).sum()):,}, "
    f"on more than one follow-up line {int((coh.fu_vid_lines > 1).sum()):,})")
um = coh.cat_primary == "UNMATCHED"
say(f"   S1: unmatched records with exactly one follow-up record at the same position: "
    f"{int((um & (coh.cat_s1 != 'UNMATCHED')).sum()):,} (" +
    ", ".join(f"{CAT_NAME[c]} {int((um & (coh.cat_s1 == c)).sum()):,}" for c in CATS[:-1]) + ")")
say(f"   matched records no longer a missense SNV at follow-up: {int((~mt.fu_missense_snv.astype(bool)).sum()):,}; "
    f"position or alleles changed: {int((mt.fu_key != mt.key).sum()):,}")
say(f"   matched records whose af_max differs between releases: {int(af_diff.sum()):,}; would change R1 "
    f"region under follow-up af_max: {int((reg_fu != mt.region.to_numpy()).sum()):,} "
    f"(O->U {int(((mt.region == 'O').to_numpy() & (reg_fu == 'U')).sum()):,}, "
    f"U->O {int(((mt.region == 'U').to_numpy() & (reg_fu == 'O')).sum()):,}); not used in any result")
say("   CLNREVSTAT values outside the star map (all follow-up records; counted as 0 stars):")
for rv, n in revstat_n.most_common():
    if rv not in STARS:
        say(f"     {rv or '(absent)'}: {n:,}")
with open(os.path.join(W, "s07_revstat_followup.tsv"), "w", encoding="utf-8") as g:
    g.write("revstat\trecords\tstars\tin_star_map\n")
    for rv, n in revstat_n.most_common():
        g.write(f"{rv}\t{n}\t{STARS.get(rv, 0)}\t{int(rv in STARS)}\n")

keep = ["vid", "chrom", "pos", "ref", "alt", "gene", "clnsig", "stars", "revstat", "af_max", "region", "k",
        "fu_vid_lines", "fu_key", "fu_clnsig", "fu_cls", "fu_stars", "fu_revstat", "fu_missense_snv",
        "fu_af_max", "fu_conf", "cat_primary", "conf_side", "s1_vid", "s1_clnsig", "s1_stars", "cat_s1"]
b[keep].to_csv(os.path.join(W, "s07_cohort_followup.tsv.gz"), sep="\t", index=False)
with open(os.path.join(W, "s07_summary.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
