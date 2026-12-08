"""Post hoc AP check, PTM (../POSTHOC_AP_PLAN.md).

Mirrors scope_reanalysis.py (point values) and bootstrap_effects.py (protein bootstrap).

    python -I ap_ptm.py ZENODO_X RECORDED_DIR OUT_DIR
    python -I ap_ptm.py --self-test

ZENODO_X holds rebuilt/{task}_all.tsv and pdisjoint_runs_v2/ (the 48 prediction
files). RECORDED_DIR is identification/, with results_scope_review_perrun.tsv,
results_bootstrap_means.tsv, results_bootstrap_splits.tsv and
results_scope_review_manifest.json. Pass 1 recomputes the AUROC values from the same
bootstrap draws and must reproduce the recorded files (the gate). Only then does
pass 2 compute AP from the same draws. Delta = ESM2-augmented - baseline; the
target is the reconstruction R (all negatives of the split).
"""
import hashlib
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from ap_core import Thresholds, ap_at_share, auroc, excludes_zero, percentile_ci  # noqa: E402

# Task order of scope_reanalysis.TASKS: the bootstrap stream runs in this order.
TASKS = ['phosphorylation_st', 'phosphorylation_y', 'ubiquitination_k', 'sumoylation_k',
         'acetylation_k', 'methylation_k', 'methylation_r', 'glycosylation_n']
# deployment_scope.MERGED: the donor rule merges phosphorylation S/T with Y and methylation K with R.
MERGED = {"acetylation_k": ["acetylation_k"], "glycosylation_n": ["glycosylation_n"],
          "methylation_k": ["methylation_k"], "methylation_r": ["methylation_k"],
          "phosphorylation_st": ["phosphorylation_st", "phosphorylation_y"],
          "phosphorylation_y": ["phosphorylation_st", "phosphorylation_y"],
          "sumoylation_k": ["sumoylation_k"], "ubiquitination_k": ["ubiquitination_k"]}
KEY = ['protein', 'pos', 'y']
T, SPLITS = 10, 3
SEED, REPS, CHUNK = 20261004, 2000, 100
TOL_POINT, TOL_REL = 1e-10, 1e-5
AUROC_KEYS = ['W_R', 'delta_O', 'delta_U', 'delta_R']
AP_KEYS = ['AP_base_O', 'AP_aug_O', 'AP_base_U', 'AP_aug_U', 'AP_base_target', 'AP_aug_target',
           'dAP_O', 'dAP_U', 'dAP_target', 'G_AP']


def load_depths(base):
    positive = {}
    for task in TASKS:
        frame = pd.read_csv(Path(base) / 'rebuilt' / f'{task}_all.tsv', sep='\t', usecols=KEY)
        if frame.duplicated(KEY).any():
            raise ValueError(f'{task}: repeated sites in reconstruction')
        positive[task] = frame.loc[frame.y == 1].groupby('protein').pos.agg(set).to_dict()
    depths = {}
    for task in TASKS:
        count = {}
        for merged_task in MERGED[task]:
            for protein, positions in positive[merged_task].items():
                count[protein] = count.get(protein, 0) + len(positions)
        depths[task] = count
    return depths


def paired(root, task, split):
    bp = Path(root) / f'{task}__replica__baseline__split{split}__on_rebuilt.pred.tsv'
    ap = Path(root) / f'{task}__replica__ppi__split{split}__esm__on_rebuilt.pred.tsv'
    b, a = pd.read_csv(bp, sep='\t'), pd.read_csv(ap, sep='\t')
    if b.duplicated(KEY).any() or a.duplicated(KEY).any():
        raise ValueError(f'{task}/{split}: repeated site within a model split')
    m = b[KEY + ['y_pred']].merge(a[KEY + ['y_pred']], on=KEY, suffixes=('_base', '_aug'), validate='one_to_one')
    if len(m) != len(a) or len(m) != len(b):
        raise ValueError(f'{task}/{split}: model pair does not score identical sites')
    return m, [bp, ap]


class Split:
    """One task x split; rows stored as positives | O negatives | U negatives."""

    def __init__(self, m, depth):
        y = m.y.to_numpy()
        if not np.isin(y, (0, 1)).all():
            raise ValueError('labels other than 0/1')
        pos, neg = y == 1, y == 0
        dep = m.protein.map(depth).fillna(0).to_numpy(int)
        o, u = neg & (dep >= T), neg & (dep < T)
        order = np.r_[np.flatnonzero(pos), np.flatnonzero(o), np.flatnonzero(u)]
        self.n = {'pos': int(pos.sum()), 'O': int(o.sum()), 'U': int(u.sum())}
        self.share = self.n['pos'] / (self.n['pos'] + self.n['O'] + self.n['U'])
        a, b = self.n['pos'], self.n['pos'] + self.n['O']
        bounds = [(0, a), (a, b), (b, len(order))]
        self.th = {k: Thresholds(m[f'y_pred_{k}'].to_numpy(float)[order], bounds) for k in ('base', 'aug')}
        proteins, index = np.unique(m.protein.to_numpy(), return_inverse=True)
        self.n_prot = len(proteins)
        self.index = index[order]
        self.n_O_proteins = int(m.loc[o, 'protein'].nunique())

    def auroc_stats(self, w):
        (pb, ob, ub), (pa, oa, ua) = self.th['base'].sums(w), self.th['aug'].sums(w)
        so, su = ob.sum(), ub.sum()
        d_o = auroc(pa, oa) - auroc(pb, ob) if so > 0 else np.nan
        d_u = auroc(pa, ua) - auroc(pb, ub) if su > 0 else d_o
        W = su / (so + su)
        return {'W_R': W, 'delta_O': d_o, 'delta_U': d_u,
                'delta_R': auroc(pa, oa + ua) - auroc(pb, ob + ub),
                'c': abs(d_u - d_o), 'c_star': abs(d_o) / W if W > 0 else np.nan}

    def ap_stats(self, w):
        (pb, ob, ub), (pa, oa, ua) = self.th['base'].sums(w), self.th['aug'].sums(w)
        r = {}
        for reg, nb, na in (('O', ob, oa), ('U', ub, ua), ('target', ob + ub, oa + ua)):
            r[f'AP_base_{reg}'] = ap_at_share(pb, nb, self.share)
            r[f'AP_aug_{reg}'] = ap_at_share(pa, na, self.share)
            r[f'dAP_{reg}'] = r[f'AP_aug_{reg}'] - r[f'AP_base_{reg}']
        r['G_AP'] = r['dAP_target'] - r['dAP_O']
        return r


def bootstrap(splits, fn):
    """Replicate statistics per (task, split), drawn exactly as bootstrap_effects.py draws them."""
    rng = np.random.default_rng(SEED)
    out = {}
    for task in TASKS:
        for split in range(SPLITS):
            S = splits[(task, split)]
            rows, done = [], 0
            while done < REPS:
                r = min(CHUNK, REPS - done)
                counts = rng.multinomial(S.n_prot, np.full(S.n_prot, 1 / S.n_prot), size=r)
                weight = counts[:, S.index].astype(float)
                rows.extend(fn(S)(weight[b]) for b in range(r))
                done += r
            out[(task, split)] = pd.DataFrame(rows)
    return out


def sign(x):
    return int(np.sign(x))


def close_rel(x, y):
    return abs(x - y) <= TOL_REL * max(abs(y), 1e-12)


def main(zenodo_x, recorded_dir, out_dir):
    base, rec = Path(zenodo_x), Path(recorded_dir)
    manifest = json.loads((rec / 'results_scope_review_manifest.json').read_text(encoding='utf-8'))
    want = {e['name']: e['sha256'] for e in manifest['prediction_files']}
    depths = load_depths(base)
    splits, failures = {}, []
    for task in TASKS:
        for split in range(SPLITS):
            m, paths = paired(base / 'pdisjoint_runs_v2', task, split)
            for p in paths:
                if hashlib.sha256(p.read_bytes()).hexdigest() != want.get(p.name):
                    failures.append(f'{p.name}: SHA-256 differs from the manifest')
            splits[(task, split)] = Split(m, depths[task])
    os.makedirs(out_dir, exist_ok=True)

    # Pass 1: AUROC gate.
    perrun = pd.read_csv(rec / 'results_scope_review_perrun.tsv', sep='\t')
    perrun = perrun[(perrun.d_min == 0) & (perrun.score == 'y_pred')].set_index(['task', 'split'])
    means = pd.read_csv(rec / 'results_bootstrap_means.tsv', sep='\t').set_index('task')
    rsplits = pd.read_csv(rec / 'results_bootstrap_splits.tsv', sep='\t').set_index(['task', 'split'])
    a_point = {k: S.auroc_stats(np.ones(sum(S.n.values()))) for k, S in splits.items()}
    max_point = 0.0
    for (task, split), S in splits.items():
        r = perrun.loc[(task, split)]
        for k, col in (('pos', 'n_positive'), ('O', 'n_O'), ('U', 'n_U')):
            if S.n[k] != int(r[col]):
                failures.append(f'{task}/{split} n_{k}: {S.n[k]} vs {r[col]}')
        for k in AUROC_KEYS:
            diff = abs(a_point[(task, split)][k] - r[k])
            max_point = max(max_point, diff)
            if diff > TOL_POINT:
                failures.append(f'{task}/{split} {k}: point differs by {diff:.3g}')
    print(f'PTM point gate: max |difference| from results_scope_review_perrun.tsv {max_point:.2e}', flush=True)
    a_boot = bootstrap(splits, lambda S: S.auroc_stats)
    a_mean_ci, max_rel, extra, without_o = {}, 0.0, [], {}
    for task in TASKS:
        mean = {k: np.mean([a_boot[(task, s)][k].to_numpy() for s in range(SPLITS)], axis=0)
                for k in ('delta_O', 'delta_U', 'delta_R')}
        a_mean_ci[task] = {k: percentile_ci(v) for k, v in mean.items()}
        for k in ('delta_O', 'delta_U', 'delta_R'):
            for side, x in zip(('lo', 'hi'), a_mean_ci[task][k]):
                y = means.loc[task, f'{k}_{side}']
                max_rel = max(max_rel, abs(x - y) / max(abs(y), 1e-12))
                if not close_rel(x, y):
                    failures.append(f'{task} split-mean {k}_{side}: {x:.8g} vs recorded {y:.8g}')
        # Additional check (not the gate): the columns that results_bootstrap_splits.tsv records.
        # That file came from an earlier bootstrap_effects.py and has no count of replicates
        # without O, so the count is reported here without a recorded counterpart (Amendment 1).
        for s in range(SPLITS):
            S, bt, r = splits[(task, s)], a_boot[(task, s)], rsplits.loc[(task, s)]
            without_o[(task, s)] = int(bt.delta_O.isna().sum())
            if S.n_prot != int(r.n_proteins):
                extra.append(f'{task}/{s} n_proteins: {S.n_prot} vs {r.n_proteins}')
            ok = ~bt.delta_O.isna()
            rev = float(np.mean(np.sign(bt.delta_R[ok]) != np.sign(bt.delta_O[ok])))
            if not close_rel(rev, float(r.reversal_fraction)):
                extra.append(f'{task}/{s} reversal_fraction: {rev:.8g} vs {r.reversal_fraction:.8g}')
            for k in ('W_R', 'delta_O', 'delta_U', 'delta_R'):
                for side, x in zip(('lo', 'hi'), percentile_ci(bt[k])):
                    if not close_rel(x, r[f'{k}_{side}']):
                        extra.append(f'{task}/{s} {k}_{side}: {x:.8g} vs {r[k + "_" + side]:.8g}')
    passed = not failures
    report = [f'passed {passed}', f'max point difference {max_point:.3e}',
              f'max relative difference of split-mean intervals {max_rel:.3e}',
              f'additional per-split checks (n_proteins, reversal_fraction, intervals of W_R, delta_O, '
              f'delta_U, delta_R): {"all equal" if not extra else str(len(extra)) + " differ"}',
              f'replicates without O (no recorded counterpart): {sum(without_o.values())} in total, '
              f'max {max(without_o.values())} in one split']
    (Path(out_dir) / 'ap_ptm_gate.txt').write_text('\n'.join(report + failures + extra) + '\n', encoding='utf-8')
    print('\n'.join(report), flush=True)
    if not passed:
        print('\n'.join(failures))
        sys.exit('gate failed: AP not computed')

    # Pass 2: AP from the same draws.
    p_boot = bootstrap(splits, lambda S: S.ap_stats)
    split_rows, mean_rows = [], []
    for task in TASKS:
        per = []
        for s in range(SPLITS):
            S, bt, at = splits[(task, s)], p_boot[(task, s)], a_boot[(task, s)]
            pp, ap_ = S.ap_stats(np.ones(sum(S.n.values()))), a_point[(task, s)]
            row = {'domain': 'PTM', 'task': task, 'split': s, 'share': S.share, 'n_pos': S.n['pos'],
                   'n_O': S.n['O'], 'n_U': S.n['U'], 'W_R': ap_['W_R'], 'replicates': REPS}
            for k in AP_KEYS[:6]:
                row[k] = pp[k]
            for k in ('dAP_O', 'dAP_U', 'dAP_target', 'G_AP'):
                row[k], (row[k + '_lo'], row[k + '_hi']) = pp[k], percentile_ci(bt[k])
            for src, k in (('delta_O', 'dAUROC_O'), ('delta_U', 'dAUROC_U'), ('delta_R', 'dAUROC_target')):
                row[k], (row[k + '_lo'], row[k + '_hi']) = ap_[src], percentile_ci(at[src])
            row['same_sign_AP_AUROC_O'] = sign(row['dAP_O']) == sign(row['dAUROC_O'])
            row['same_sign_AP_AUROC_target'] = sign(row['dAP_target']) == sign(row['dAUROC_target'])
            row['same_sign_dAP_O_target'] = sign(row['dAP_O']) == sign(row['dAP_target'])
            row['same_sign_dAUROC_O_target'] = sign(row['dAUROC_O']) == sign(row['dAUROC_target'])
            row['nan_replicates_O'] = int(bt['dAP_O'].isna().sum())
            split_rows.append(row)
            per.append(row)
        mrow = {'domain': 'PTM', 'task': task, 'share_min': min(r['share'] for r in per),
                'share_max': max(r['share'] for r in per), 'W_R': float(np.mean([r['W_R'] for r in per])),
                'replicates': REPS}
        for k in ('dAP_O', 'dAP_U', 'dAP_target', 'G_AP'):
            mrow[k] = float(np.mean([r[k] for r in per]))
            mrow[k + '_lo'], mrow[k + '_hi'] = percentile_ci(
                np.mean([p_boot[(task, s)][k].to_numpy() for s in range(SPLITS)], axis=0))
        for src, k in (('delta_O', 'dAUROC_O'), ('delta_U', 'dAUROC_U'), ('delta_R', 'dAUROC_target')):
            mrow[k] = float(np.mean([r[k] for r in per]))
            mrow[k + '_lo'], mrow[k + '_hi'] = a_mean_ci[task][src]
        mrow['same_sign_AP_AUROC_O'] = sign(mrow['dAP_O']) == sign(mrow['dAUROC_O'])
        mrow['same_sign_AP_AUROC_target'] = sign(mrow['dAP_target']) == sign(mrow['dAUROC_target'])
        mrow['same_sign_dAP_O_target'] = sign(mrow['dAP_O']) == sign(mrow['dAP_target'])
        mrow['splits_same_sign_dAP_O_target'] = sum(r['same_sign_dAP_O_target'] for r in per)
        mrow['splits_same_sign_dAUROC_O_target'] = sum(r['same_sign_dAUROC_O_target'] for r in per)
        mrow['dAP_O_excludes_0'] = excludes_zero([mrow['dAP_O_lo'], mrow['dAP_O_hi']])
        mrow['dAP_target_excludes_0'] = excludes_zero([mrow['dAP_target_lo'], mrow['dAP_target_hi']])
        mrow['G_AP_excludes_0'] = excludes_zero([mrow['G_AP_lo'], mrow['G_AP_hi']])
        mrow['nan_replicates_O'] = int(np.isnan(np.mean([p_boot[(task, s)]['dAP_O'].to_numpy()
                                                         for s in range(SPLITS)], axis=0)).sum())
        mean_rows.append(mrow)
        print(f"{task:20s} dAP_O {mrow['dAP_O']:+.4f} [{mrow['dAP_O_lo']:+.4f}, {mrow['dAP_O_hi']:+.4f}]  "
              f"dAP_target {mrow['dAP_target']:+.4f} [{mrow['dAP_target_lo']:+.4f}, {mrow['dAP_target_hi']:+.4f}]  "
              f"G_AP {mrow['G_AP']:+.4f}  |  dAUROC_O {mrow['dAUROC_O']:+.4f}  dAUROC_target {mrow['dAUROC_target']:+.4f}"
              f"  |  splits with same sign O/target: AP {mrow['splits_same_sign_dAP_O_target']}/3, "
              f"AUROC {mrow['splits_same_sign_dAUROC_O_target']}/3", flush=True)
    pd.DataFrame(split_rows).to_csv(Path(out_dir) / 'ap_ptm_splits.tsv', sep='\t', index=False)
    pd.DataFrame(mean_rows).to_csv(Path(out_dir) / 'ap_ptm_means.tsv', sep='\t', index=False)


def self_test():
    """Toy split through the same class and draw generator."""
    from sklearn.metrics import average_precision_score
    rng = np.random.default_rng(9)
    n = 600
    m = pd.DataFrame({'protein': rng.choice([f'P{i}' for i in range(40)], n), 'pos': np.arange(n),
                      'y': (rng.random(n) < .2).astype(int)})
    m['y_pred_base'] = np.round(rng.normal(m.y * .8, 1), 2)
    m['y_pred_aug'] = np.round(rng.normal(m.y * 1.0, 1), 2)
    depth = {f'P{i}': (15 if i < 15 else 3) for i in range(40)}
    S = Split(m, depth)
    w1 = np.ones(n)
    r = S.ap_stats(w1)
    y = m.y.to_numpy()
    o = (y == 0) & m.protein.map(depth).ge(T).to_numpy()
    share = (y == 1).sum() / n
    w = np.where(y == 1, 1.0, np.where(o, (y == 1).sum() * (1 - share) / share / o.sum(), 0.0))
    np.testing.assert_allclose(r['AP_aug_O'], average_precision_score(y, m.y_pred_aug, sample_weight=w), atol=1e-12)
    np.testing.assert_allclose(r['AP_base_target'], average_precision_score(y, m.y_pred_base), atol=1e-12)
    # AUROC differences equal the mean of per-negative contribution differences (scope_reanalysis).
    def contribution(p, q):
        p = np.sort(p)
        lo, hi = np.searchsorted(p, q, 'left'), np.searchsorted(p, q, 'right')
        return (len(p) - hi + .5 * (hi - lo)) / len(p)
    neg = y == 0
    g = contribution(m.y_pred_aug[y == 1], m.y_pred_aug[neg]) - contribution(m.y_pred_base[y == 1], m.y_pred_base[neg])
    a = S.auroc_stats(w1)
    np.testing.assert_allclose(a['delta_O'], g[o[neg]].mean(), atol=1e-12)
    np.testing.assert_allclose(a['delta_R'], g.mean(), atol=1e-12)
    # The generator consumes the stream as bootstrap_effects.py does (chunks of 100).
    rng2 = np.random.default_rng(SEED)
    c = rng2.multinomial(S.n_prot, np.full(S.n_prot, 1 / S.n_prot), size=CHUNK)
    first = c[0][S.index].astype(float)
    np.testing.assert_allclose(S.auroc_stats(first)['delta_R'],
                               bootstrap({(t, s): S for t in TASKS for s in range(SPLITS)},
                                         lambda X: X.auroc_stats)[(TASKS[0], 0)].delta_R[0], atol=1e-15)
    print('ap_ptm self-tests passed: O and target AP against scikit-learn; AUROC differences against the '
          'per-negative contributions; draw order')


if __name__ == '__main__':
    if sys.argv[1:] == ['--self-test']:
        self_test()
    else:
        main(*sys.argv[1:4])
