"""Attach predictor scores to ClinVar missense SNVs and map ProteinGym's clinical set.

Usage: python -I s02_join_scores.py <project_root>
Inputs: work/clinvar_missense_snv.tsv.gz (s01) and the downloaded score files.
Outputs (work/):
  clinvar_missense_scored.tsv.gz  s01 columns + AlphaMissense, REVEL, ESM1b, EVE
  am_sequences.tsv.gz             canonical UniProt sequences rebuilt from AlphaMissense
                                  ('?' where no row gives the reference residue)
  proteingym_mapped.tsv.gz        ProteinGym clinical variants with all their scores,
                                  the UniProt entry their sequence matches, and the
                                  ClinVar records with the same protein change
  s02_summary.txt
Computes no predictor performance.
"""
import collections
import csv
import gzip
import io
import os
import sys
import time
import zipfile

import numpy as np
import pandas as pd

ROOT = sys.argv[1]
D = os.path.join(ROOT, "data")
W = os.path.join(ROOT, "work")
log = []


def say(msg):
    print(msg, flush=True)
    log.append(msg)


t0 = time.time()
cv = pd.read_csv(os.path.join(W, "clinvar_missense_snv.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
n = len(cv)
keys = (cv.chrom + ":" + cv.pos + ":" + cv.ref + ":" + cv.alt).tolist()
index = {k: i for i, k in enumerate(keys)}
say(f"ClinVar missense SNVs: {n:,} ({len(index):,} distinct keys); loaded in {time.time() - t0:.0f} s")

# 1. AlphaMissense (canonical transcripts): scores for ClinVar keys + rebuilt sequences.
am = np.full(n, np.nan)
am_n = np.zeros(n, dtype=np.int16)
uniprot = [""] * n
transcript = [""] * n
pvar = [""] * n
seqs = {}
last = None
rows = 0
t0 = time.time()
with gzip.open(os.path.join(D, "alphamissense", "AlphaMissense_hg38.tsv.gz"), "rt", encoding="utf-8") as f:
    for line in f:
        if line[0] == "#":
            continue
        rows += 1
        c, p, r, a, _g, u, tx, pv, score, _cls = line.rstrip("\n").split("\t")
        i = index.get(c[3:] + ":" + p + ":" + r + ":" + a)
        if i is not None:
            s = float(score)
            if am_n[i] == 0 or s > am[i]:
                am[i] = s
                uniprot[i], transcript[i], pvar[i] = u, tx, pv
            am_n[i] += 1
        pre = (u, pv[:-1])
        if pre != last:
            last = pre
            pos = int(pv[1:-1])
            b = seqs.get(u)
            if b is None:
                b = seqs[u] = bytearray()
            if len(b) < pos:
                b.extend(b"?" * (pos - len(b)))
            b[pos - 1] = ord(pv[0])
say(f"AlphaMissense rows: {rows:,}; ClinVar keys scored: {(am_n > 0).sum():,}; "
    f"keys with >1 row: {(am_n > 1).sum():,}; proteins rebuilt: {len(seqs):,}; {time.time() - t0:.0f} s")

with gzip.open(os.path.join(W, "am_sequences.tsv.gz"), "wt", encoding="utf-8") as g:
    g.write("uniprot\tlength\tunknown\tsequence\n")
    for u, b in seqs.items():
        s = b.decode()
        g.write(f"{u}\t{len(s)}\t{s.count('?')}\t{s}\n")

# 2. REVEL v1.3 (all Ensembl transcripts; keep the maximum per genomic SNV).
revel = np.full(n, np.nan)
revel_n = np.zeros(n, dtype=np.int16)
rows = 0
t0 = time.time()
with zipfile.ZipFile(os.path.join(D, "revel", "revel-v1.3_all_chromosomes.zip")) as z:
    with z.open("revel_with_transcript_ids") as fh:
        t = io.TextIOWrapper(fh, encoding="utf-8")
        next(t)
        for line in t:
            rows += 1
            c, _h19, p38, r, a, _ar, _aa, score, _tx = line.split(",", 8)
            if p38 == ".":
                continue
            i = index.get(c + ":" + p38 + ":" + r + ":" + a)
            if i is not None:
                s = float(score)
                if revel_n[i] == 0 or s > revel[i]:
                    revel[i] = s
                revel_n[i] += 1
say(f"REVEL rows: {rows:,}; ClinVar keys scored: {(revel_n > 0).sum():,}; {time.time() - t0:.0f} s")

# 3. ESM1b benchmark CSV (protein level: canonical UniProt + aa change).
esm = pd.read_csv(os.path.join(D, "esm1b_benchmark", "ClinVar_gnomAD_benchmark_with_predictions.csv"),
                  dtype=str, keep_default_na=False)
emap = {(u, a): (s, e, lab, com, st) for u, a, s, e, lab, com, st in
        zip(esm.uniprot_id, esm.aa_change, esm.ESM1b_score, esm.EVE_scores_ASM,
            esm.clinvar_label, esm.common_gnomad, esm.Gold_Stars)}
got = [emap.get((u, v)) if u else None for u, v in zip(uniprot, pvar)]
cv["uniprot"], cv["transcript"], cv["protein_variant"] = uniprot, transcript, pvar
cv["am"], cv["am_n"], cv["revel"], cv["revel_n"] = am, am_n, revel, revel_n
cv["esm1b"] = [x[0] if x else "" for x in got]
cv["eve"] = [x[1] if x else "" for x in got]
cv["esmcsv_label"] = [x[2] if x else "" for x in got]
cv["esmcsv_common"] = [x[3] if x else "" for x in got]
cv["esmcsv_stars"] = [x[4] if x else "" for x in got]
say(f"ESM1b CSV rows: {len(esm):,}; ClinVar keys matched: {sum(x is not None for x in got):,}; "
    f"with ESM1b score: {sum(1 for x in got if x and x[0] != ''):,}; with EVE: {sum(1 for x in got if x and x[1] != ''):,}")
cv.to_csv(os.path.join(W, "clinvar_missense_scored.tsv.gz"), sep="\t", index=False)

# 4. ProteinGym clinical set: map each RefSeq protein to a UniProt entry by sequence.
by_len = collections.defaultdict(list)
for u, b in seqs.items():
    by_len[len(b)].append((u, b.decode()))


def match(seq):
    hits = []
    for u, s in by_len.get(len(seq), ()):
        if all(x == "?" or x == y for x, y in zip(s, seq)):
            hits.append(u)
    return hits


pv_index = collections.defaultdict(list)
for i, (u, v) in enumerate(zip(uniprot, pvar)):
    if u:
        pv_index[(u, v)].append(i)

zs = zipfile.ZipFile(os.path.join(D, "proteingym_scores", "zero_shot_clinical_substitutions_scores.zip"))
out_rows, n_prot, n_mapped, n_ambig = [], 0, 0, 0
score_cols = None
t0 = time.time()
for info in zs.infolist():
    if info.is_dir():
        continue
    with zs.open(info) as fh:
        df = pd.read_csv(fh, dtype=str, keep_default_na=False)
    n_prot += 1
    if score_cols is None:
        score_cols = [c for c in df.columns if c not in
                      ("Unnamed: 0", "protein", "protein_sequence", "mutant", "mutated_sequence", "DMS_bin_score")]
    seq = df.protein_sequence.iloc[0]
    hits = match(seq)
    u = hits[0] if len(hits) == 1 else ""
    n_mapped += len(hits) == 1
    n_ambig += len(hits) > 1
    for _, r in df.iterrows():
        idx = pv_index.get((u, r.mutant), []) if u else []
        cls = ",".join(sorted({cv.cls.iat[i] for i in idx}))
        stars = max((int(cv.stars.iat[i]) for i in idx), default=-1)
        afs = [float(cv.af_max.iat[i]) for i in idx if cv.af_max.iat[i] != ""]
        out_rows.append([r["protein"], u, r.mutant, r.DMS_bin_score, len(hits),
                         ";".join(cv.vid.iat[i] for i in idx), cls, stars,
                         max(afs) if afs else "", cv.gene.iat[idx[0]] if idx else "",
                         ";".join(keys[i] for i in idx)] + [r[c] for c in score_cols])
pg = pd.DataFrame(out_rows, columns=["np", "uniprot", "mutant", "label", "n_uniprot_hits", "clinvar_vids",
                                     "clinvar_cls", "clinvar_stars", "af_max", "gene", "clinvar_keys"] + score_cols)
pg.to_csv(os.path.join(W, "proteingym_mapped.tsv.gz"), sep="\t", index=False)
say(f"ProteinGym proteins: {n_prot:,}; mapped to exactly one UniProt: {n_mapped:,}; ambiguous: {n_ambig:,}; "
    f"variants: {len(pg):,}; with a ClinVar record: {(pg.clinvar_vids != '').sum():,}; {time.time() - t0:.0f} s")
say(f"ProteinGym score columns ({len(score_cols)}): {', '.join(score_cols)}")
open(os.path.join(W, "s02_summary.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")
