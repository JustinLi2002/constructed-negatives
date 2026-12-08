#!/usr/bin/env python
"""GO phase 0, step 2: eligible (O) and excluded (U) regions, and gains during follow-up.

Result (name fixed by the author):
  proportion of protein-term pairs unannotated at baseline that gained an experimental
  positive annotation during follow-up
  (起点未注释的蛋白–术语对，在随访期内获得实验阳性注释的比例)
A gained pair shows that calling it negative at baseline would have been a mislabel.
A pair still unannotated at the end of follow-up is unknown, not a confirmed negative.

Usage (python -I):
  python -I g02_counts.py <work_dir> <universe> <out_prefix> [--t0 t0] [--t1 t1]
    universe = gpi            canonical human UniProtKB entries of the GOA GPI (release 220)
             | gafpresent     proteins present in the baseline GAF (fallback)
             | gpi_gafpresent GPI entries that are also present in the baseline GAF

Definitions follow prereg/PREREG_go_phase0.md and prereg/IMPLEMENTATION_go_phase0.md.
  any set      : lines without NOT, every evidence code (IEA and ND included)
  experimental : EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP, without NOT
  propagation  : to ancestors over is_a and part_of within the namespace of the term,
                 always with the baseline ontology (2023-11-15)
  baseline-unannotated pair (primary): no any-set annotation to t or a descendant at t0
  baseline-unannotated pair (variant): no experimental annotation to t or a descendant at t0
  outcome      : experimental annotation to t or a descendant at t1
  rules (O = eligible; U = the other baseline-unannotated pairs):
    SB     p has an any-set annotation in the namespace of t at t0 (primary rule)
    SB-exp p has an experimental annotation in the namespace of t at t0
           (identical by construction to the depth threshold T = 1)
    SIB    p has a non-IEA annotation (propagated) to at least one direct is_a/part_of
           parent of t at t0
    D3,D10 p has at least 3 / 10 distinct directly annotated experimental terms in the
           namespace of t at t0 (self-defined thresholds; sensitivity only)
  term sets: primary_3_300 = non-root terms with 3..300 annotated proteins at t0 (any set,
             propagated, within the universe); all_nonroot = non-root terms with >= 1.
Diagnostics (they do not change the outcome): gained pairs whose supporting t1
experimental lines are all dated on or before 2023-12-04; baseline-unannotated pairs with a
NOT annotation at t1 to t or an ancestor of t; universe proteins with no t1 line; t1 lines
dropped because their term is absent from the baseline ontology.
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

EXP = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP"}
T0_DATE = 20231204
NSS = ["BP", "MF", "CC"]
RULES = ["SB", "SB-exp", "SIB", "D3", "D10"]
BASES = ["primary", "variant"]
TERMSETS = ["primary_3_300", "all_nonroot"]
NAME_EN = ("proportion of protein-term pairs unannotated at baseline that gained an "
           "experimental positive annotation during follow-up")
NAME_ZH = "起点未注释的蛋白–术语对，在随访期内获得实验阳性注释的比例"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("universe", choices=["gpi", "gafpresent", "gpi_gafpresent"])
    ap.add_argument("out_prefix")
    ap.add_argument("--t0", default="t0")
    ap.add_argument("--t1", default="t1")
    ap.add_argument("--window", default="3,300")
    a = ap.parse_args()
    work = Path(a.work)
    lo, hi = (int(x) for x in a.window.split(","))
    out = []

    def say(s=""):
        print(s)
        out.append(s)

    say(f"Result: {NAME_EN}")
    say(f"        {NAME_ZH}")
    say(f"universe = {a.universe}; t0 = gaf_{a.t0}; t1 = gaf_{a.t1}; primary window {lo}..{hi}")

    # ---------------- ontology ----------------
    terms = pd.read_parquet(work / "obo_terms.parquet")
    edges = pd.read_parquet(work / "obo_edges.parquet")
    valid = terms[~terms.obsolete].reset_index(drop=True)
    T = len(valid)
    tidx = pd.Series(np.arange(T), index=valid.go_id.to_numpy())
    ns_of = valid.ns.to_numpy()
    e = edges[edges.child.isin(tidx.index) & edges.parent.isin(tidx.index)]
    n_cross = int(e.cross_ns.sum())
    e = e[~e.cross_ns]
    parents = [[] for _ in range(T)]
    for c, p in zip(e.child.map(tidx).to_numpy(), e.parent.map(tidx).to_numpy()):
        parents[c].append(int(p))
    parents = [sorted(set(x)) for x in parents]
    is_root = np.array([len(x) == 0 for x in parents])
    say(f"ontology: {T:,} non-obsolete terms; edges used {len(e):,}; cross-namespace edges "
        f"dropped {n_cross}; roots {list(valid.go_id[is_root])}")
    sys.setrecursionlimit(100000)
    anc = [None] * T

    def get_anc(i):
        r = anc[i]
        if r is None:
            s = {i}
            for p in parents[i]:
                s |= get_anc(p)
            anc[i] = r = frozenset(s)
        return r

    for i in range(T):
        get_anc(i)
    ri = np.repeat(np.arange(T), [len(x) for x in anc])
    ci = np.fromiter(itertools.chain.from_iterable(anc), dtype=np.int64, count=len(ri))
    A = sparse.csr_matrix((np.ones(len(ri), np.int32), (ri, ci)), shape=(T, T))

    # ---------------- universe ----------------
    g0 = pd.read_parquet(work / f"gaf_{a.t0}.parquet")
    g1 = pd.read_parquet(work / f"gaf_{a.t1}.parquet")
    present0 = set(g0.protein)
    if a.universe.startswith("gpi"):
        gpi = pd.read_parquet(work / "gpi.parquet")
        univ = set(gpi.protein[gpi.canonical])
        say(f"GPI canonical entries {len(univ):,}; baseline-GAF proteins {len(present0):,}; "
            f"baseline-GAF proteins not in the GPI {len(present0 - univ):,}; GPI entries absent "
            f"from the baseline GAF {len(univ - present0):,}")
        if a.universe == "gpi_gafpresent":
            univ &= present0
    else:
        univ = set(present0)
    prots = np.array(sorted(univ))
    P = len(prots)
    pidx = pd.Series(np.arange(P), index=prots)
    present1 = set(g1.protein)
    say(f"universe: {P:,} proteins")
    say(f"  baseline lines outside the universe {int((~g0.protein.isin(univ)).sum()):,}")
    say(f"  follow-up proteins outside the universe {len(present1 - univ):,} "
        f"({int((~g1.protein.isin(univ)).sum()):,} lines, ignored)")
    say(f"  universe proteins with no follow-up line at all {len(univ - present1):,} "
        f"(retired, merged or demoted accessions would show here)")

    # ---------------- annotation matrices ----------------
    def direct(df):
        pi = df.protein.map(pidx)
        ti = df.go_id.map(tidx)
        m = (pi.notna() & ti.notna()).to_numpy()
        D = sparse.csr_matrix(
            (np.ones(int(m.sum()), np.int32),
             (pi[m].astype(np.int64).to_numpy(), ti[m].astype(np.int64).to_numpy())),
            shape=(P, T))
        D.sum_duplicates()
        D.data[:] = 1
        return D

    def up(D):
        M = (D @ A).tocsc()
        M.data[:] = 1
        return M.astype(bool)

    pos0 = g0[~g0.is_not & g0.go_id.notna()]
    pos1 = g1[~g1.is_not & g1.go_id.notna()]
    exp1_lines = g1[~g1.is_not & g1.evid.isin(EXP)]
    drop1 = exp1_lines[exp1_lines.go_id.isna()]
    say(f"follow-up experimental lines {len(exp1_lines):,}; mapped to the baseline ontology "
        f"{int(exp1_lines.go_id.notna().sum()):,}; dropped {len(drop1):,} "
        f"({dict(drop1.map_how.value_counts())}), covering "
        f"{drop1[['protein', 'go_raw']].drop_duplicates().shape[0]:,} protein-term pairs")
    ANY0 = up(direct(pos0))
    NONIEA0 = up(direct(pos0[pos0.evid != "IEA"]))
    EXP0 = up(direct(pos0[pos0.evid.isin(EXP)]))
    EXP1 = up(direct(pos1[pos1.evid.isin(EXP)]))
    NEW1 = up(direct(pos1[pos1.evid.isin(EXP) & (pos1.date > T0_DATE)]))
    NOT1 = (direct(g1[g1.is_not & g1.go_id.notna()]) @ A.T).tocsc()
    NOT1.data[:] = 1
    NOT1 = NOT1.astype(bool)
    say(f"propagated pairs: any t0 {ANY0.nnz:,}; non-IEA t0 {NONIEA0.nnz:,}; experimental t0 "
        f"{EXP0.nnz:,}; experimental t1 {EXP1.nnz:,} (dated after t0 {NEW1.nnz:,}); "
        f"NOT t1 (downward) {NOT1.nnz:,}")

    # ---------------- eligibility vectors ----------------
    def pmask(df):
        m = np.zeros(P, bool)
        idx = df.protein.map(pidx).dropna().astype(np.int64).to_numpy()
        m[idx] = True
        return m

    E_any = {ns: pmask(pos0[pos0.ns == ns]) for ns in NSS}
    E_exp = {ns: pmask(pos0[(pos0.ns == ns) & pos0.evid.isin(EXP)]) for ns in NSS}
    dexp = (pos0[pos0.evid.isin(EXP)].drop_duplicates(["protein", "go_id"])
            .groupby(["ns", "protein"]).size())
    E_d = {}
    for ns in NSS:
        s = dexp[ns] if ns in dexp.index.get_level_values(0) else pd.Series(dtype=int)
        for thr in (3, 10):
            E_d[(ns, thr)] = pmask(pd.DataFrame({"protein": s.index[s >= thr]}))
    for ns in NSS:
        nd_only = E_any[ns] & ~pmask(pos0[(pos0.ns == ns) & (pos0.evid != "ND")])
        say(f"  {ns}: proteins with an annotation in the namespace {int(E_any[ns].sum()):,} "
            f"(of which ND only {int(nd_only.sum()):,}); experimental {int(E_exp[ns].sum()):,}; "
            f">=3 exp terms {int(E_d[(ns, 3)].sum()):,}; >=10 {int(E_d[(ns, 10)].sum()):,}")

    # ---------------- term sets ----------------
    n_any0 = np.diff(ANY0.indptr)
    ts_mask = {"primary_3_300": ~is_root & (n_any0 >= lo) & (n_any0 <= hi),
               "all_nonroot": ~is_root & (n_any0 >= 1)}
    for ts, m in ts_mask.items():
        say(f"term set {ts}: {int(m.sum()):,} terms "
            f"({ {ns: int((m & (ns_of == ns)).sum()) for ns in NSS} })")

    def col(M, j):
        return M.indices[M.indptr[j]:M.indptr[j + 1]]

    acc = {k: np.zeros(P, bool) for k in itertools.product(TERMSETS, BASES, RULES, NSS, "OU")}
    rows = []
    loop = np.flatnonzero(ts_mask["all_nonroot"])
    for j in loop:
        ns = ns_of[j]
        any_t = np.zeros(P, bool)
        any_t[col(ANY0, j)] = True
        exp0_t = np.zeros(P, bool)
        exp0_t[col(EXP0, j)] = True
        exp1_t = np.zeros(P, bool)
        exp1_t[col(EXP1, j)] = True
        new_t = np.zeros(P, bool)
        new_t[col(NEW1, j)] = True
        not_t = np.zeros(P, bool)
        not_t[col(NOT1, j)] = True
        sib = np.zeros(P, bool)
        for q in parents[j]:
            sib[col(NONIEA0, q)] = True
        elig = {"SB": E_any[ns], "SB-exp": E_exp[ns], "SIB": sib,
                "D3": E_d[(ns, 3)], "D10": E_d[(ns, 10)]}
        sets_here = [ts for ts in TERMSETS if ts_mask[ts][j]]
        for base, ann in (("primary", any_t), ("variant", exp0_t)):
            Bm = ~ann
            gain = exp1_t & Bm
            old = gain & ~new_t
            notp = not_t & Bm
            nB, ng = np.count_nonzero(Bm), np.count_nonzero(gain)
            no, nn = np.count_nonzero(old), np.count_nonzero(notp)
            for r in RULES:
                el = elig[r]
                Om = Bm & el
                dO = np.count_nonzero(Om)
                gO = np.count_nonzero(gain & el)
                oO = np.count_nonzero(old & el)
                nO = np.count_nonzero(notp & el)
                rows.append((j, ns, base, r, dO, nB - dO, gO, ng - gO, oO, no - oO, nO, nn - nO))
                if sets_here:
                    Um = Bm & ~el
                    for ts in sets_here:
                        acc[(ts, base, r, ns, "O")] |= Om
                        acc[(ts, base, r, ns, "U")] |= Um
    per = pd.DataFrame(rows, columns=["t", "ns", "base", "rule", "den_O", "den_U", "num_O",
                                      "num_U", "old_O", "old_U", "not_O", "not_U"])
    per["go_id"] = valid.go_id.to_numpy()[per.t]
    per["n_any0"] = n_any0[per.t]
    for ts in TERMSETS:
        per[ts] = ts_mask[ts][per.t]
    per.to_parquet(work / f"{a.out_prefix}_per_term.parquet", index=False)

    # consistency: O + U is the same for every rule
    chk = per.assign(n=per.den_O + per.den_U).groupby(["t", "base"]).n.nunique()
    assert (chk == 1).all(), "O + U differs between rules"

    # ---------------- aggregate ----------------
    res = []
    for ts in TERMSETS:
        sub = per[per[ts]]
        for base in BASES:
            for r in RULES:
                g = sub[(sub.base == base) & (sub.rule == r)]
                for ns in NSS + ["all"]:
                    gg = g if ns == "all" else g[g.ns == ns]
                    s = gg[["den_O", "den_U", "num_O", "num_U", "old_O", "old_U",
                            "not_O", "not_U"]].sum()
                    nss = NSS if ns == "all" else [ns]
                    pO = np.zeros(P, bool)
                    pU = np.zeros(P, bool)
                    for x in nss:
                        pO |= acc[(ts, base, r, x, "O")]
                        pU |= acc[(ts, base, r, x, "U")]
                    d = dict(termset=ts, base=base, rule=r, ns=ns,
                             num_O=int(s.num_O), den_O=int(s.den_O),
                             num_U=int(s.num_U), den_U=int(s.den_U),
                             proteins_O=int(pO.sum()), proteins_U=int(pU.sum()),
                             terms_O=int((gg.den_O > 0).sum()), terms_U=int((gg.den_U > 0).sum()),
                             terms_in_set=int(len(gg)),
                             old_only_O=int(s.old_O), old_only_U=int(s.old_U),
                             NOT_O=int(s.not_O), NOT_U=int(s.not_U))
                    d["prop_O"] = d["num_O"] / d["den_O"] if d["den_O"] else np.nan
                    d["prop_U"] = d["num_U"] / d["den_U"] if d["den_U"] else np.nan
                    den = d["den_O"] + d["den_U"]
                    d["W"] = d["den_U"] / den if den else np.nan
                    d["ratio_U_over_O"] = (d["prop_U"] / d["prop_O"]
                                           if d["prop_O"] and d["prop_O"] > 0 else np.nan)
                    ng = d["num_O"] + d["num_U"]
                    d["share_of_gains_in_U"] = d["num_U"] / ng if ng else np.nan
                    d["sib_terms_without_O"] = (int((gg.den_O == 0).sum()) if r == "SIB" else -1)
                    res.append(d)
    res = pd.DataFrame(res)
    res.to_csv(work / f"{a.out_prefix}_results.tsv", sep="\t", index=False)

    # ---------------- summary ----------------
    def block(ts, base, r):
        say(f"\n[{ts} | baseline {base} | rule {r}]")
        say(f"  {'ns':4} {'O: gained/pairs':>26} {'prop_O':>9} {'U: gained/pairs':>28} "
            f"{'prop_U':>9} {'W':>6} {'U/O':>6} {'gains in U':>10}")
        q = res[(res.termset == ts) & (res.base == base) & (res.rule == r)]
        for _, x in q.iterrows():
            say(f"  {x.ns:4} {x.num_O:>12,}/{x.den_O:<13,} {x.prop_O:>9.5f} "
                f"{x.num_U:>12,}/{x.den_U:<15,} {x.prop_U:>9.5f} {x.W:>6.3f} "
                f"{x.ratio_U_over_O:>6.2f} {x.share_of_gains_in_U:>10.3f}")
        x = q[q.ns == "all"].iloc[0]
        say(f"  proteins O/U {x.proteins_O:,}/{x.proteins_U:,}; terms with O/U pairs "
            f"{x.terms_O:,}/{x.terms_U:,} of {x.terms_in_set:,}; gains with only "
            f"pre-t0-dated support O/U {x.old_only_O:,}/{x.old_only_U:,}; NOT at t1 O/U "
            f"{x.NOT_O:,}/{x.NOT_U:,}"
            + (f"; SIB terms with no eligible pair {x.sib_terms_without_O:,}" if r == "SIB" else ""))

    say("\n==== main analysis: named rules, primary term set, primary baseline ====")
    for r in ("SB", "SIB"):
        block("primary_3_300", "primary", r)
    say("\n==== sensitivity ====")
    for r in ("SB-exp", "D3", "D10"):
        block("primary_3_300", "primary", r)
    for r in RULES:
        block("all_nonroot", "primary", r)
    for r in RULES:
        block("primary_3_300", "variant", r)
    (work / f"{a.out_prefix}_summary.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
