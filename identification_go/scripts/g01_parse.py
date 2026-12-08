#!/usr/bin/env python
"""GO phase 0, step 1: parse the ontology, the GAF files and (if present) the GPI file.

Usage (run with python -I; every path is an argument):
  python -I g01_parse.py <go-basic.obo> <work_dir> [--gaf LABEL=PATH ...] [--gpi PATH]

Writes into <work_dir>:
  obo_terms.parquet, obo_edges.parquet, obo_alt.parquet
  gaf_<LABEL>.parquet for each --gaf (one row per annotation line kept)
  gpi.parquet when --gpi is given
  g01_summary_<labels>.txt

This step only reads and maps the files. It computes no region counts and no outcomes.
GO identifiers in the GAFs are mapped to the given ontology (the 2023-11-15 release):
  a primary non-obsolete term is kept as is; an alt_id goes to its primary term; an
  obsolete term with exactly one non-obsolete replaced_by goes to that term; anything
  else (obsolete without a single replacement, or absent from this ontology) is left
  unmapped (go_id empty) and counted.
"""
import argparse
import collections
import gzip
import io
import re
import sys
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.csv as pacsv

NS_CODE = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}
GAF_COLS = ["db", "protein", "symbol", "qualifier", "go_raw", "ref", "evid", "with_from",
            "aspect", "name", "synonym", "obj_type", "taxon", "date", "assigned_by",
            "extension", "gp_form"]
KEEP = ["db", "protein", "qualifier", "go_raw", "ref", "evid", "aspect", "obj_type",
        "taxon", "date", "assigned_by", "gp_form"]


def parse_obo(path):
    terms, header = {}, {}
    cur, in_term, in_header = None, False, True
    re_isa = re.compile(r"^is_a: (GO:\d{7})")
    re_rel = re.compile(r"^relationship: (\S+) (GO:\d{7})")
    with open(path, encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line.startswith("["):
                in_header = False
                if in_term and cur and cur["id"]:
                    terms[cur["id"]] = cur
                in_term = line == "[Term]"
                cur = {"id": None, "name": "", "namespace": "", "obsolete": False,
                       "alt_ids": [], "replaced_by": [], "is_a": [], "part_of": [],
                       "other_rel": 0}
                continue
            if in_header:
                k, _, v = line.partition(": ")
                if k in ("format-version", "data-version", "date", "ontology"):
                    header[k] = v
                continue
            if not in_term or not line:
                continue
            if line.startswith("id: "):
                cur["id"] = line[4:].strip()
            elif line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif line.startswith("namespace: "):
                cur["namespace"] = line[11:].strip()
            elif line.startswith("alt_id: "):
                cur["alt_ids"].append(line[8:].strip())
            elif line.startswith("is_obsolete: true"):
                cur["obsolete"] = True
            elif line.startswith("replaced_by: "):
                cur["replaced_by"].append(line[13:].strip())
            else:
                m = re_isa.match(line)
                if m:
                    cur["is_a"].append(m.group(1))
                    continue
                m = re_rel.match(line)
                if m:
                    if m.group(1) == "part_of":
                        cur["part_of"].append(m.group(2))
                    else:
                        cur["other_rel"] += 1
    if in_term and cur and cur["id"]:
        terms[cur["id"]] = cur
    return terms, header


def build_mapper(terms):
    valid = {t for t, d in terms.items() if not d["obsolete"]}
    alt = {}
    for t, d in terms.items():
        for a in d["alt_ids"]:
            alt[a] = t

    def map_id(g):
        if g in valid:
            return g, "direct"
        if g in alt and alt[g] in valid:
            return alt[g], "alt_id"
        d = terms.get(g)
        if d is not None and d["obsolete"]:
            rb = [r for r in d["replaced_by"] if r in valid]
            if len(rb) == 1:
                return rb[0], "replaced_by"
            return None, "obsolete_unmapped"
        return None, "absent_from_ontology"

    return map_id, alt


def read_gaf(path):
    raw = gzip.open(path, "rb").read()
    header, pos = [], 0
    while raw.startswith(b"!", pos):
        end = raw.index(b"\n", pos)
        header.append(raw[pos:end].decode("utf-8", "replace"))
        pos = end + 1
    body = raw[pos:]
    if b"\n!" in body:
        raise SystemExit(f"{path}: comment lines after the header block; parser must be changed")
    bad = []

    def on_bad(row):
        bad.append(row.text[:200] if row.text else "")
        return "skip"

    tbl = pacsv.read_csv(
        io.BytesIO(body),
        read_options=pacsv.ReadOptions(column_names=GAF_COLS),
        parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False,
                                          invalid_row_handler=on_bad),
        convert_options=pacsv.ConvertOptions(column_types={c: pa.string() for c in GAF_COLS},
                                             include_columns=KEEP,
                                             strings_can_be_null=False),
    )
    return tbl.to_pandas(), header, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("obo")
    ap.add_argument("work")
    ap.add_argument("--gaf", action="append", default=[], help="LABEL=PATH")
    ap.add_argument("--gpi")
    a = ap.parse_args()
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    out = []

    def say(s=""):
        print(s)
        out.append(s)

    # ---------------- ontology ----------------
    terms, oh = parse_obo(a.obo)
    say(f"ontology {a.obo}")
    say(f"  header: {oh}")
    nvalid = collections.Counter(NS_CODE.get(d["namespace"], d["namespace"])
                                 for d in terms.values() if not d["obsolete"])
    say(f"  terms: {len(terms):,} stanzas; non-obsolete by namespace {dict(nvalid)}; "
        f"obsolete {sum(d['obsolete'] for d in terms.values()):,}")
    rows_t, rows_e = [], []
    for t, d in terms.items():
        ns = NS_CODE.get(d["namespace"], d["namespace"])
        rows_t.append((t, d["name"], ns, d["obsolete"], len(d["replaced_by"]),
                       "|".join(d["replaced_by"]), len(d["alt_ids"]), d["other_rel"]))
        for p in d["is_a"]:
            rows_e.append((t, p, "is_a"))
        for p in d["part_of"]:
            rows_e.append((t, p, "part_of"))
    tdf = pd.DataFrame(rows_t, columns=["go_id", "name", "ns", "obsolete", "n_replaced_by",
                                        "replaced_by", "n_alt_ids", "n_other_rel"])
    edf = pd.DataFrame(rows_e, columns=["child", "parent", "rel"])
    nsmap = dict(zip(tdf.go_id, tdf.ns))
    edf["parent_ns"] = edf.parent.map(nsmap)
    edf["child_ns"] = edf.child.map(nsmap)
    edf["cross_ns"] = edf.parent_ns != edf.child_ns
    say(f"  edges: {len(edf):,} ({dict(edf.rel.value_counts())}); "
        f"cross-namespace {int(edf.cross_ns.sum()):,}; "
        f"parent missing from file {int(edf.parent_ns.isna().sum()):,}; "
        f"other relationship lines (ignored) {int(tdf.n_other_rel.sum()):,}")
    map_id, alt = build_mapper(terms)
    adf = pd.DataFrame(sorted(alt.items()), columns=["alt_id", "primary"])
    tdf.to_parquet(work / "obo_terms.parquet", index=False)
    edf.to_parquet(work / "obo_edges.parquet", index=False)
    adf.to_parquet(work / "obo_alt.parquet", index=False)

    # ---------------- GAF files ----------------
    labels = []
    for spec in a.gaf:
        label, _, path = spec.partition("=")
        labels.append(label)
        df, header, bad = read_gaf(path)
        say()
        say(f"GAF {label}: {path}")
        for h in header:
            if any(k in h for k in ("gaf-version", "date-generated", "generated-by", "go-version")):
                say(f"  {h}")
        say(f"  data lines {len(df):,}; malformed lines skipped {len(bad):,}")
        for b in bad[:3]:
            say(f"    malformed: {b!r}")
        say(f"  db: {dict(df.db.value_counts())}")
        df["taxon1"] = df.taxon.str.split("|").str[0]
        say(f"  first taxon: {dict(df.taxon1.value_counts().head(5))}")
        say(f"  object type: {dict(df.obj_type.value_counts())}")
        keep = (df.db == "UniProtKB") & (df.taxon1 == "taxon:9606")
        say(f"  kept (UniProtKB, taxon 9606): {int(keep.sum()):,}; dropped {int((~keep).sum()):,}")
        df = df[keep].copy()
        q = df.qualifier.str.split("|")
        df["is_not"] = q.apply(lambda x: "NOT" in x)
        df["relation"] = q.apply(lambda x: "|".join(y for y in x if y != "NOT"))
        uniq = pd.Series(df.go_raw.unique())
        mp = {g: map_id(g) for g in uniq}
        df["go_id"] = df.go_raw.map(lambda g: mp[g][0])
        df["map_how"] = df.go_raw.map(lambda g: mp[g][1])
        df["ns"] = df.go_id.map(nsmap)
        df["date"] = pd.to_numeric(df.date, errors="coerce").fillna(-1).astype("int32")
        say(f"  NOT lines {int(df.is_not.sum()):,}")
        say(f"  relations: {dict(df.relation.value_counts())}")
        say(f"  evidence: {dict(df.evid.value_counts())}")
        say(f"  GO id mapping (lines): {dict(df.map_how.value_counts())}")
        say(f"  GO id mapping (distinct ids): {dict(collections.Counter(v[1] for v in mp.values()))}")
        mism = df.go_id.notna() & (df.ns != df.aspect.map({"P": "BP", "F": "MF", "C": "CC"}))
        say(f"  aspect column disagrees with ontology namespace after mapping: {int(mism.sum()):,} lines")
        say(f"  distinct proteins {df.protein.nunique():,}; with an isoform in gp_form "
            f"{int((df.gp_form != '').sum()):,} lines")
        say(f"  dates: min {df.date[df.date > 0].min()}, max {df.date.max()}, missing {int((df.date < 0).sum())}")
        cols = ["protein", "go_raw", "go_id", "map_how", "ns", "evid", "is_not", "relation",
                "aspect", "date", "assigned_by", "ref"]
        df[cols].to_parquet(work / f"gaf_{label}.parquet", index=False)

    # ---------------- GPI file ----------------
    if a.gpi:
        labels.append("gpi")
        header, rows = [], []
        with gzip.open(a.gpi, "rt", encoding="utf-8") as f:
            for line in f:
                if line.startswith("!"):
                    header.append(line.rstrip("\n"))
                    continue
                rows.append(line.rstrip("\n").split("\t"))
        ver = next((h.split(":", 1)[1].strip() for h in header
                    if h.lower().startswith("!gpi-version")), "?")
        say()
        say(f"GPI: {a.gpi}")
        for h in header[:15]:
            say(f"  {h}")
        ncol = collections.Counter(len(r) for r in rows)
        say(f"  data lines {len(rows):,}; columns per line {dict(ncol)}; version {ver}")
        recs = []
        for r in rows:
            r = r + [""] * (11 - len(r))
            if ver.startswith("1"):
                db, acc, sym, typ, tax, parent, props = r[0], r[1], r[2], r[5], r[6], r[7], r[9]
            else:  # GPI 2.0: DB:ID in column 1
                db, _, acc = r[0].partition(":")
                sym, typ, tax, parent, props = r[1], r[4], r[5], r[7], r[10]
            subset = ""
            for p in props.split("|"):
                if p.startswith("db_subset="):
                    subset = p.split("=", 1)[1]
            recs.append((db, acc, sym, typ, tax, parent, subset))
        g = pd.DataFrame(recs, columns=["db", "protein", "symbol", "type", "taxon", "parent", "db_subset"])
        say(f"  db: {dict(g.db.value_counts())}")
        say(f"  type: {dict(g.type.value_counts())}")
        say(f"  taxon: {dict(g.taxon.value_counts().head(5))}")
        say(f"  db_subset: {dict(g.db_subset.value_counts())}")
        g["canonical"] = ((g.db == "UniProtKB") & (g.parent == "") & ~g.protein.str.contains("-")
                          & g.taxon.isin(["taxon:9606", "NCBITaxon:9606"]))
        say(f"  canonical UniProtKB human entries (no parent, no isoform suffix): {int(g.canonical.sum()):,}")
        g.to_parquet(work / "gpi.parquet", index=False)

    tag = "_".join(labels) if labels else "obo"
    (work / f"g01_summary_{tag}.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
