"""Exploratory prediction of within-clone cytokine response differences.

The fixed protocol uses five clone-held-out folds, five training-only SVD
components and ridge penalty 10. Monocyte and neutrophil G-CSF-minus-M-CSF
fractions are evaluated together. All model settings are fixed before fitting;
no gene or model search is performed. A compact fold-specific design permits
replay without redistributing the expression matrix.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import h5py
from scipy import sparse
from scipy.stats import spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

SEED = 20261201
COMPONENTS = 5
ALPHA = 10.0
BOOTSTRAPS = 10000
PERMUTATIONS = 5000
ENDPOINTS = ['monocyte', 'neutrophil']
MODELS = ['mean', 'depth', 'svd', 'svd_depth']


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def hread(value):
    if isinstance(value, h5py.Group):
        categories = hread(value['categories'])
        return categories[value['codes'][:]]
    values = value[:]
    if values.dtype.kind in 'OSU':
        return np.array([x.decode() if isinstance(x, bytes) else x for x in values])
    return values


def source_design(pairs, assignments_path, source_path):
    assignments = pd.read_csv(assignments_path, sep='\t')
    clone_ids = pairs.clone_id.to_numpy()
    with h5py.File(source_path) as handle:
        obs = handle['obs']
        metadata = pd.DataFrame({key: hread(obs[key]) for key in
            ['cell_id', 'time_point', 'cytokine_condition', 'cell_type_annotation',
             'clone_id', 'clone_memberships']}).set_index('cell_id')
        selected = assignments[assignments.clone_id.isin(clone_ids) &
                               assignments.baseline_time.eq(2)].copy()
        selected = selected[selected.cell_id.map(metadata.cell_type_annotation).eq('Undifferentiated')]
        assert selected.cell_id.map(metadata.time_point).eq(2).all()
        assert selected.cell_id.map(metadata.cytokine_condition).eq('full cocktail').all()
        assert selected.cell_id.map(metadata.clone_id).eq(selected.clone_id).all()
        assert selected.cell_id.map(metadata.clone_memberships).eq(1).all()
        groups = selected.groupby(['clone_id', 'future_condition']).cell_id.agg(lambda x: tuple(sorted(set(x))))
        cells = []
        membership = []
        for i, row in enumerate(pairs.itertuples()):
            m = groups.loc[(row.clone_id, 'M-csf')]
            g = groups.loc[(row.clone_id, 'G-csf')]
            assert m == g and len(m) == row.n_day2_undifferentiated_cells
            cells.extend(m)
            membership.extend([i] * len(m))
            for condition, suffix in [('M-csf', 'M'), ('G-csf', 'G')]:
                descendants = metadata[metadata.clone_id.eq(row.clone_id) &
                    metadata.time_point.eq(6) & metadata.cytokine_condition.eq(condition)]
                assert len(descendants) == getattr(row, 'descendant_cells_' + suffix)
                for endpoint, label in [('monocyte', 'Mo'), ('neutrophil', 'Neu')]:
                    assert np.isclose(descendants.cell_type_annotation.eq(label).mean(),
                        getattr(row, 'p_branch_' + endpoint + '_' + suffix), atol=1e-15)
        assert len(cells) == len(set(cells))
        source_rows = metadata.index.get_indexer(cells)
        matrix = handle['X']
        pointers = matrix['indptr'][:]
        data, columns, indptr = [], [], [0]
        for i in source_rows:
            start, end = pointers[i:i + 2]
            data.extend(matrix['data'][start:end])
            columns.extend(matrix['indices'][start:end])
            indptr.append(len(data))
        x = sparse.csr_matrix((np.asarray(data), np.asarray(columns), np.asarray(indptr)),
            shape=(len(cells), int(matrix.attrs['shape'][1])))
    membership = np.asarray(membership)
    fold_ids = np.zeros(len(pairs), dtype=int)
    coordinates = np.zeros((5, len(pairs), COMPONENTS))
    for fold, (training, testing) in enumerate(GroupKFold(5).split(pairs, groups=clone_ids), 1):
        training_cells = np.isin(membership, training)
        svd = TruncatedSVD(COMPONENTS, random_state=SEED + fold).fit(x[training_cells])
        z = svd.transform(x)
        for i in range(len(pairs)):
            coordinates[fold - 1, i] = z[membership == i].mean(axis=0)
        fold_ids[testing] = fold
    description = {
        'source_checks': 'Identical source-undifferentiated day-2 cell sets in common early culture for each M/G target; day-6 counts and myeloid fractions independently reconstructed.',
        'n_baseline_cells': len(cells),
        'source_expression_shape': list(x.shape),
        'source_baseline_row_sum_range': [float(x.sum(axis=1).min()), float(x.sum(axis=1).max())],
        'source_sha256': sha256(source_path),
        'assignments_sha256': sha256(assignments_path),
        'pairs_sha256': sha256(args.pairs),
        'normalization': 'Source X used unchanged; no outcome-informed gene selection or transformation.',
        'svd_seed': '20261201 + outer fold',
    }
    return clone_ids, fold_ids, coordinates, description


def hat_matrix(features, fold_ids):
    """Exact training-label-to-held-out-prediction ridge map, including intercept."""
    n = len(fold_ids)
    result = np.zeros((n, n))
    fidelity = 0.0
    probe = np.random.default_rng(SEED).normal(size=(n, 2))
    for fold in range(1, 6):
        tr = np.flatnonzero(fold_ids != fold)
        te = np.flatnonzero(fold_ids == fold)
        if features is None:
            result[np.ix_(te, tr)] = 1.0 / len(tr)
            continue
        x = features[fold - 1]
        scaler = StandardScaler().fit(x[tr])
        z = scaler.transform(x)
        center = z[tr].mean(axis=0)
        z = z - center
        solve = np.linalg.solve(z[tr].T @ z[tr] + ALPHA * np.eye(z.shape[1]), z[tr].T)
        # z[tr] sums to zero; enforce the equivalent centered-label map explicitly.
        centered = np.eye(len(tr)) - np.ones((len(tr), len(tr))) / len(tr)
        h = np.ones((len(te), len(tr))) / len(tr) + z[te] @ solve @ centered
        result[np.ix_(te, tr)] = h
        expected = Ridge(alpha=ALPHA).fit(scaler.transform(x[tr]), probe[tr]).predict(scaler.transform(x[te]))
        fidelity = max(fidelity, float(np.max(np.abs(h @ probe[tr] - expected))))
    assert fidelity < 1e-12, fidelity
    return result, fidelity


def run(args):
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    pairs = pd.read_csv(args.pairs, sep='\t').sort_values('clone_id').reset_index(drop=True)
    assert pairs.clone_id.is_unique and pairs.same_observed_day2_cells.all()
    assert len(pairs) == 41
    if args.design:
        with np.load(args.design, allow_pickle=False) as archive:
            clone_ids = archive['clone_ids']
            fold_ids = archive['fold_ids']
            coordinates = archive['coordinates']
            description = json.loads(archive['description'].item())
            assert np.array_equal(archive['baseline_counts'], pairs.n_day2_undifferentiated_cells)
        assert np.array_equal(clone_ids, pairs.clone_id)
        assert description['pairs_sha256'] == sha256(args.pairs)
    else:
        if args.assignments is None or args.source_h5ad is None:
            raise ValueError('Provide --design for offline replay, or both --assignments and --source-h5ad.')
        clone_ids, fold_ids, coordinates, description = source_design(pairs, args.assignments, args.source_h5ad)
    assert coordinates.shape == (5, 41, 5) and np.isfinite(coordinates).all()
    assert set(fold_ids) == set(range(1, 6))
    np.savez_compressed(out / 'conditional_cytokine_design.npz', clone_ids=clone_ids, fold_ids=fold_ids,
        coordinates=coordinates, baseline_counts=pairs.n_day2_undifferentiated_cells.to_numpy(),
        description=np.array(json.dumps(description, sort_keys=True)))
    depth = np.broadcast_to(np.log1p(pairs.n_day2_undifferentiated_cells.to_numpy())[None, :, None], (5, 41, 1))
    features = {'mean': None, 'depth': depth, 'svd': coordinates,
                'svd_depth': np.concatenate([coordinates, depth], axis=2)}
    maps, fidelity = {}, {}
    for name in MODELS:
        maps[name], fidelity[name] = hat_matrix(features[name], fold_ids)
    y = np.column_stack([pairs['p_branch_' + endpoint + '_G'] - pairs['p_branch_' + endpoint + '_M'] for endpoint in ENDPOINTS])
    for j, endpoint in enumerate(ENDPOINTS):
        assert np.allclose(y[:, j], pairs[endpoint + '_G_minus_M'], atol=1e-15)
    predictions = {name: np.clip(maps[name] @ y, -1, 1) for name in MODELS}
    # Numerical fidelity is checked again on actual outcomes, including preprocessing.
    for name in MODELS[1:]:
        for fold in range(1, 6):
            tr, te = np.flatnonzero(fold_ids != fold), np.flatnonzero(fold_ids == fold)
            scaler = StandardScaler().fit(features[name][fold - 1, tr])
            x = scaler.transform(features[name][fold - 1])
            expected = np.clip(Ridge(alpha=ALPHA).fit(x[tr], y[tr]).predict(x[te]), -1, 1)
            error = float(np.max(np.abs(expected - predictions[name][te])))
            fidelity[name] = max(fidelity[name], error)
            assert error < 1e-12, (name, fold, error)
    losses = {name: (y - predictions[name]) ** 2 for name in MODELS}
    prediction_table = pairs.copy()
    prediction_table['fold'] = fold_ids
    for j, endpoint in enumerate(ENDPOINTS):
        prediction_table['observed_' + endpoint + '_G_minus_M'] = y[:, j]
        for name in MODELS:
            prediction_table['predicted_' + name + '_' + endpoint + '_G_minus_M'] = predictions[name][:, j]
    prediction_table.to_csv(out / 'conditional_cytokine_predictions.tsv', sep='\t', index=False)
    metrics = []
    for j, endpoint in enumerate(ENDPOINTS):
        for name in MODELS:
            metrics.append({'endpoint': endpoint, 'model': name, 'n_clones': len(pairs),
                'mse': losses[name][:, j].mean(),
                'mae': np.abs(y[:, j] - predictions[name][:, j]).mean(),
                'spearman': spearmanr(y[:, j], predictions[name][:, j]).statistic,
                'n_positive_changes': int((y[:, j] > 0).sum()),
                'n_zero_changes': int((y[:, j] == 0).sum()),
                'n_negative_changes': int((y[:, j] < 0).sum())})
    metric_table = pd.DataFrame(metrics)
    metric_table.to_csv(out / 'conditional_cytokine_metrics.tsv', sep='\t', index=False)
    rng = np.random.default_rng(SEED)
    indices = rng.integers(len(pairs), size=(BOOTSTRAPS, len(pairs)))
    comparison = []
    for analysis, a, b in [('primary', 'svd', 'mean'), ('depth_controlled', 'svd_depth', 'depth')]:
        delta = losses[a] - losses[b]
        bootstrap = delta[indices].mean(axis=1)
        lo, hi = np.quantile(bootstrap, [.025, .975], axis=0)
        fl, fh = np.quantile(bootstrap, [.0125, .9875], axis=0)
        for j, endpoint in enumerate(ENDPOINTS):
            comparison.append({'analysis': analysis, 'endpoint': endpoint,
                'model': a, 'comparator': b, 'n_clones': len(pairs),
                'mse_difference': delta[:, j].mean(), 'ci_low': lo[j], 'ci_high': hi[j],
                'family_low': fl[j] if analysis == 'primary' else np.nan,
                'family_high': fh[j] if analysis == 'primary' else np.nan})
    comparisons = pd.DataFrame(comparison)
    observed_gain = (losses['mean'] - losses['svd']).mean(axis=0)
    exceedances = np.zeros(2, dtype=int)
    permutation_gains = []
    rng = np.random.default_rng(SEED + 1)
    for start in range(0, PERMUTATIONS, 100):
        perms = np.array([rng.permutation(len(pairs)) for _ in range(min(100, PERMUTATIONS - start))])
        permuted = y[perms]
        mean_prediction = np.clip(np.einsum('ij,bjk->bik', maps['mean'], permuted), -1, 1)
        svd_prediction = np.clip(np.einsum('ij,bjk->bik', maps['svd'], permuted), -1, 1)
        gains = (((permuted - mean_prediction) ** 2) - ((permuted - svd_prediction) ** 2)).mean(axis=1)
        exceedances += (gains >= observed_gain - 1e-15).sum(axis=0)
        permutation_gains.append(gains)
    pvalues = (exceedances + 1) / (PERMUTATIONS + 1)
    holm = multipletests(pvalues, method='holm')[1]
    comparisons['permutation_p'] = np.nan
    comparisons['permutation_holm_p'] = np.nan
    for j, endpoint in enumerate(ENDPOINTS):
        ix = (comparisons.analysis == 'primary') & (comparisons.endpoint == endpoint)
        comparisons.loc[ix, 'permutation_p'] = pvalues[j]
        comparisons.loc[ix, 'permutation_holm_p'] = holm[j]
    comparisons.to_csv(out / 'conditional_cytokine_comparisons.tsv', sep='\t', index=False)
    provenance = {
        'analysis': 'Exploratory prediction of paired G-CSF-minus-M-CSF myeloid fractions from common measured day-2 clone expression.',
        'protocol': {'n_folds': 5, 'splitter': 'GroupKFold by clone', 'svd_components': COMPONENTS,
            'svd_fit': 'Only source day-2 baseline cells of training paired clones; mean coordinates per clone.',
            'scaling': 'StandardScaler fitted on training clones separately for each feature model.',
            'ridge_alpha': ALPHA, 'prediction_clip': [-1, 1], 'models': MODELS,
            'primary': 'SVD-minus-training-mean MSE difference for two myeloid outcomes, equal clone weights.',
            'bootstrap_repetitions': BOOTSTRAPS,
            'bootstrap_intervals': 'Pointwise95% and Bonferroni simultaneous95% across the two primary endpoints; fixed held-out predictions.',
            'secondary': 'SVD-plus-log1pbaselinecount minus log1pbaselinecount-only; pointwise intervals, descriptive.',
            'permutations': PERMUTATIONS,
            'permutation_scheme': 'Permute complete bivariate response vectors across clones; fixed folds, refit heads via exact label-linear ridge maps, then clip.',
            'permutation_test': 'Upper-tail mean-minus-SVD MSE gain; plus-one p values; Holm correction across two endpoints.',
            'seed': SEED, 'permutation_seed': SEED + 1,
            'no_search': 'No variation of SVD dimension, regularization, folds, gene sets or endpoints based on results.'},
        'source_design': description,
        'raw_source_reverified_in_this_run': args.design is None,
        'maximum_hat_vs_sklearn_prediction_difference': fidelity,
        'data_sparsity': {'n_clones': len(pairs), 'n_baseline_cells': int(pairs.n_day2_undifferentiated_cells.sum()),
            'baseline_cells_median': float(pairs.n_day2_undifferentiated_cells.median()),
            'M_descendants': int(pairs.descendant_cells_M.sum()), 'G_descendants': int(pairs.descendant_cells_G.sum()),
            'M_singleton_clones': int(pairs.descendant_cells_M.eq(1).sum()),
            'G_singleton_clones': int(pairs.descendant_cells_G.eq(1).sum()),
            'at_least_two_descendants_each_arm': int((pairs.descendant_cells_M.ge(2) & pairs.descendant_cells_G.ge(2)).sum()),
            'at_least_three_descendants_each_arm': int((pairs.descendant_cells_M.ge(3) & pairs.descendant_cells_G.ge(3)).sum())},
        'permutation_gain_quantiles': np.quantile(np.vstack(permutation_gains), [.025, .5, .975], axis=0).tolist(),
        'limits': ['Observed fractions are based on captured descendants, not a complete lineage census.',
            'The few paired clones and sparse baseline/descendant sampling limit response-modifier inference.',
            'The analysis tests prediction of composition differences and does not identify causal regulation.'],
        'input_sha256': {'pairs': sha256(args.pairs),
                         'design': sha256(out / 'conditional_cytokine_design.npz')},
    }
    (out / 'conditional_cytokine_provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(metric_table.to_string(index=False))
    print(comparisons.to_string(index=False))
    print(json.dumps(provenance, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pairs', type=Path, required=True)
    parser.add_argument('--assignments', type=Path)
    parser.add_argument('--source-h5ad', type=Path)
    parser.add_argument('--design', type=Path, help='Compact training-fold SVD coordinates for offline replay.')
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    run(args)
