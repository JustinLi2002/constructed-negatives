"""Post hoc AP check, PPI (../POSTHOC_AP_PLAN.md). Mirrors analyze.py and analyze_tt.py.

    python -I ap_ppi.py PPI_RESULTS_DIR OUT_DIR
    python -I ap_ppi.py --self-test

PPI_RESULTS_DIR is identification/real_model_ppi/results: target/ (pairs and
target_summary.json), scores_with_tt/ and analysis_tt_4613624.json.

Pass 1 recomputes the AUROC values of analyze_tt.py from the same bootstrap draws
and must reproduce the recorded file (the gate). Only then does pass 2 compute AP,
from a fresh generator with the same seed, so both passes use identical weights.
Delta = second model - first model, as in analyze_tt.py.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

from ap_core import (Thresholds, ap_at_share, auroc, excludes_zero, mixture,  # noqa: E402
                     percentile_ci)

SEED, B = 20261118, 2000
LABELS = ("positives", "O", "U")
MODELS = {"tuna": "TUnA-R", "dscript": "D-SCRIPT", "tt": "Topsy-Turvy"}
PAIRS = (("tuna", "dscript"), ("tuna", "tt"), ("dscript", "tt"))
ROLE = {PAIRS[0]: "primary", PAIRS[1]: "secondary", PAIRS[2]: "secondary"}
SHARE = 0.5
TOL = 1e-10
GATE_KEYS = ("AUROC_A_O", "AUROC_A_U", "AUROC_B_O", "AUROC_B_U", "Delta_O", "Delta_U", "Delta_target")


def read_pairs(path):
    with open(path) as fh:
        assert fh.readline().rstrip("\n") == "protein_a\tprotein_b"
        return [tuple(line.rstrip("\n").split("\t")) for line in fh if line.strip()]


def read_scores(path):
    out = {}
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        k = head.index("prob")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[(f[0], f[1])] = float(f[k])
    return out


def replicates(n_prot, ends, n_rep, seed):
    """Weights per label for each accepted replicate, exactly as analyze.py draws them."""
    rng = np.random.default_rng(seed)
    accepted = redraws = 0
    while accepted < n_rep:
        om = rng.poisson(1.0, n_prot).astype(float)
        w = {lab: om[ends[lab][0]] * om[ends[lab][1]] for lab in LABELS}
        if min(w[lab].sum() for lab in LABELS) == 0:
            redraws += 1
            continue
        accepted += 1
        yield w, redraws


class Data:
    def __init__(self, pairs, scores, W):
        self.W = W
        self.n = {lab: len(pairs[lab]) for lab in LABELS}
        a = 0
        self.bounds = []
        for lab in LABELS:
            self.bounds.append((a, a + self.n[lab]))
            a += self.n[lab]
        self.th = {m: Thresholds(np.concatenate([scores[(m, lab)] for lab in LABELS]), self.bounds)
                   for m in MODELS}
        prots = sorted({x for lab in LABELS for p in pairs[lab] for x in p})
        idx = {p: i for i, p in enumerate(prots)}
        self.n_prot = len(prots)
        self.ends = {lab: (np.array([idx[a] for a, _ in pairs[lab]]), np.array([idx[b] for _, b in pairs[lab]]))
                     for lab in LABELS}

    def sums(self, w):
        full = np.concatenate([w[lab] for lab in LABELS])
        return {m: self.th[m].sums(full) for m in MODELS}

    def auroc_stats(self, w):
        s = self.sums(w)
        a = {(m, r): auroc(s[m][0], s[m][k]) for m in MODELS for k, r in ((1, "O"), (2, "U"))}
        out = {}
        for first, second in PAIRS:
            d_o = a[(second, "O")] - a[(first, "O")]
            d_u = a[(second, "U")] - a[(first, "U")]
            out[(first, second)] = {
                "AUROC_A_O": a[(first, "O")], "AUROC_A_U": a[(first, "U")],
                "AUROC_B_O": a[(second, "O")], "AUROC_B_U": a[(second, "U")],
                "Delta_O": d_o, "Delta_U": d_u, "Delta_target": (1 - self.W) * d_o + self.W * d_u}
        return out

    def ap_stats(self, w):
        s = self.sums(w)
        ap = {}
        for m in MODELS:
            pw, no, nu = s[m]
            target = mixture([no, nu], [1 - self.W, self.W])
            ap[(m, "O")] = ap_at_share(pw, no, SHARE)
            ap[(m, "U")] = ap_at_share(pw, nu, SHARE)
            ap[(m, "target")] = np.nan if target is None else ap_at_share(pw, target, SHARE)
        out = {}
        for first, second in PAIRS:
            r = {}
            for reg in ("O", "U", "target"):
                r[f"AP_A_{reg}"], r[f"AP_B_{reg}"] = ap[(first, reg)], ap[(second, reg)]
                r[f"dAP_{reg}"] = ap[(second, reg)] - ap[(first, reg)]
            r["G_AP"] = r["dAP_target"] - r["dAP_O"]
            out[(first, second)] = r
        return out

    def point_and_boot(self, fn):
        point = fn({lab: np.ones(self.n[lab]) for lab in LABELS})
        reps = {pr: {k: [] for k in point[pr]} for pr in PAIRS}
        redraws = 0
        for w, redraws in replicates(self.n_prot, self.ends, B, SEED):
            for pr, d in fn(w).items():
                for k, v in d.items():
                    reps[pr][k].append(v)
        ci = {pr: {k: percentile_ci(v) for k, v in reps[pr].items()} for pr in PAIRS}
        return point, ci, reps, redraws


def sign(x):
    return int(np.sign(x))


def main(res_dir, out_dir):
    target_dir = os.path.join(res_dir, "target")
    W = json.load(open(os.path.join(target_dir, "target_summary.json")))["target"]["W_T"]
    pairs = {lab: read_pairs(os.path.join(target_dir, f"pairs_{lab}.tsv")) for lab in LABELS}
    scores = {}
    for m in MODELS:
        for lab in LABELS:
            s = read_scores(os.path.join(res_dir, "scores_with_tt", f"scores_{m}_{lab}.tsv"))
            v = np.array([s[p] for p in pairs[lab]])
            if not np.isfinite(v).all():
                sys.exit(f"{m} {lab}: missing scores")
            scores[(m, lab)] = v
    if pairs["positives"] and len(pairs["positives"]) != len(pairs["O"]):
        sys.exit("the stated share 0.5 assumes as many positives as O pairs")
    d = Data(pairs, scores, W)
    os.makedirs(out_dir, exist_ok=True)

    # Pass 1: AUROC gate.
    rec = json.load(open(os.path.join(res_dir, "analysis_tt_4613624.json")))
    a_point, a_ci, a_reps, redraws = d.point_and_boot(d.auroc_stats)
    gate = {"W_T": W, "redraws": redraws, "recorded_redraws": rec["redraws"], "max_abs_diff": 0.0,
            "failures": []}
    if redraws != rec["redraws"]:
        gate["failures"].append(f"redraws {redraws} vs {rec['redraws']}")
    for pr in PAIRS:
        r = rec["comparisons"][f"{pr[0]}_vs_{pr[1]}"]
        for k in GATE_KEYS:
            diffs = [abs(a_point[pr][k] - r["point"][k])] + \
                    [abs(x - y) for x, y in zip(a_ci[pr][k], r["ci95"][k])]
            gate["max_abs_diff"] = max(gate["max_abs_diff"], max(diffs))
            if max(diffs) > TOL:
                gate["failures"].append(f"{pr} {k}: {max(diffs):.3g}")
    gate["passed"] = not gate["failures"]
    with open(os.path.join(out_dir, "ap_ppi_gate.json"), "w") as fh:
        json.dump(gate, fh, indent=1)
    print(f"PPI AUROC gate: {'PASSED' if gate['passed'] else 'FAILED'}; max |difference| from "
          f"analysis_tt_4613624.json {gate['max_abs_diff']:.2e}; redraws {redraws}")
    if not gate["passed"]:
        print("\n".join(gate["failures"]))
        sys.exit("gate failed: AP not computed")

    # Pass 2: AP, from the same replicate weights.
    p_point, p_ci, p_reps, redraws2 = d.point_and_boot(d.ap_stats)
    assert redraws2 == redraws
    rows = []
    for pr in PAIRS:
        p, c, ap_, ac = a_point[pr], a_ci[pr], p_point[pr], p_ci[pr]
        row = {"domain": "PPI", "comparison": f"{MODELS[pr[1]]} - {MODELS[pr[0]]}", "role": ROLE[pr],
               "model_A": MODELS[pr[0]], "model_B": MODELS[pr[1]], "share": SHARE, "W": W,
               "n_pos": d.n["positives"], "n_O": d.n["O"], "n_U": d.n["U"], "replicates": B}
        for k in ("AP_A_O", "AP_B_O", "AP_A_U", "AP_B_U", "AP_A_target", "AP_B_target"):
            row[k] = ap_[k]
        for k in ("dAP_O", "dAP_U", "dAP_target", "G_AP"):
            row[k], (row[k + "_lo"], row[k + "_hi"]) = ap_[k], ac[k]
        for src, k in (("Delta_O", "dAUROC_O"), ("Delta_U", "dAUROC_U"), ("Delta_target", "dAUROC_target")):
            row[k], (row[k + "_lo"], row[k + "_hi"]) = p[src], c[src]
        g = np.array(p_reps[pr]["G_AP"])
        row["same_sign_AP_AUROC_O"] = sign(row["dAP_O"]) == sign(row["dAUROC_O"])
        row["same_sign_AP_AUROC_target"] = sign(row["dAP_target"]) == sign(row["dAUROC_target"])
        row["same_sign_dAP_O_target"] = sign(row["dAP_O"]) == sign(row["dAP_target"])
        row["dAP_O_excludes_0"] = excludes_zero(ac["dAP_O"])
        row["dAP_target_excludes_0"] = excludes_zero(ac["dAP_target"])
        row["G_AP_excludes_0"] = excludes_zero(ac["G_AP"])
        row["nan_replicates"] = int(np.isnan(g).sum())
        rows.append(row)
    import pandas as pd
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(out_dir, "ap_ppi.tsv"), sep="\t", index=False)
    for r in rows:
        print(f"\n{r['comparison']} ({r['role']}), share {r['share']}, target W {r['W']:.4f}")
        for k in ("O", "U", "target"):
            print(f"  AP {k:6s}  A {r['AP_A_' + k]:.4f}  B {r['AP_B_' + k]:.4f}")
        for k, a in (("dAP_O", "dAUROC_O"), ("dAP_U", "dAUROC_U"), ("dAP_target", "dAUROC_target")):
            print(f"  {k:10s} {r[k]:+.4f} [{r[k + '_lo']:+.4f}, {r[k + '_hi']:+.4f}]   "
                  f"{a} {r[a]:+.4f} [{r[a + '_lo']:+.4f}, {r[a + '_hi']:+.4f}]")
        print(f"  G_AP       {r['G_AP']:+.4f} [{r['G_AP_lo']:+.4f}, {r['G_AP_hi']:+.4f}]")
        print(f"  same sign: AP vs AUROC on O {r['same_sign_AP_AUROC_O']}, on target "
              f"{r['same_sign_AP_AUROC_target']}; dAP O vs target {r['same_sign_dAP_O_target']}")


def self_test():
    """Toy data through the same class: shares, mixture and pairing behave as stated."""
    from sklearn.metrics import average_precision_score
    rng = np.random.default_rng(3)
    prots = [f"P{i}" for i in range(40)]
    pairs, scores = {}, {}
    for lab, n in (("positives", 30), ("O", 30), ("U", 50)):
        pairs[lab] = [(prots[rng.integers(40)], prots[rng.integers(40)]) for _ in range(n)]
    for m in MODELS:
        for lab, mu in (("positives", 1.0), ("O", 0.0), ("U", 0.4)):
            scores[(m, lab)] = np.round(rng.normal(mu, 1, len(pairs[lab])), 1)
    W = 0.8
    d = Data(pairs, scores, W)
    ones = {lab: np.ones(d.n[lab]) for lab in LABELS}
    r = d.ap_stats(ones)
    m1, m2 = PAIRS[0]
    # Target AP equals scikit-learn on explicit weights: positives 1, O and U scaled to W.
    s = np.concatenate([scores[(m2, lab)] for lab in LABELS])
    y = np.r_[np.ones(30), np.zeros(80)]
    wt = np.r_[np.ones(30), np.full(30, 30 * (1 - W) / 30), np.full(50, 30 * W / 50)]
    np.testing.assert_allclose(r[PAIRS[0]]["AP_B_target"], average_precision_score(y, s, sample_weight=wt), atol=1e-12)
    wo = np.r_[np.ones(30), np.ones(30), np.zeros(50)]
    np.testing.assert_allclose(r[PAIRS[0]]["AP_B_O"], average_precision_score(y, s, sample_weight=wo), atol=1e-12)
    # The two passes draw identical weights.
    a = [w["O"].copy() for w, _ in replicates(d.n_prot, d.ends, 5, SEED)]
    b = [w["O"].copy() for w, _ in replicates(d.n_prot, d.ends, 5, SEED)]
    assert all(np.array_equal(x, z) for x, z in zip(a, b))
    print("ap_ppi self-tests passed: target and O AP against scikit-learn with explicit weights; identical draws")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    else:
        main(*sys.argv[1:3])
