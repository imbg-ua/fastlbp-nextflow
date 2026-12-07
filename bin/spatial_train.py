#!/usr/bin/env python3
"""
Train and cross-validate an image-features -> targets model on a training set built by
``spatial_targets.py``.

Cross-validation is grouped so that no slide contributes spots to both train and validation
folds (``--cv_group sample``, default; ``group`` for leave-patient-out; ``spatial_blocks``
splits a single slide into spatial blocks). Out-of-fold (OOF) predictions are scored per target
(R2, Pearson, Spearman, RMSE) or per class (macro F1, balanced accuracy, confusion matrix).
The final model is refitted on all spots and saved as a portable bundle.

Outputs (prefix ``<target_set>__<dataset>__<model>``):

* ``.model.joblib``     model bundle (see ``spatial_models.py``)
* ``.cv_metrics.tsv``   per target (regression) or per class (classification) metrics
* ``.cv_folds.tsv``     metrics per fold
* ``.oof.h5ad``         observed + OOF predicted values of every spot (with coordinates)
* ``.importance.tsv``   per target x feature importance of the final model, with LBP layout details
* ``.summary.json``     headline numbers for the report
"""

from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

import feature_extractors as fe
import lbp_layout as ll
import spatial_io as sio
import spatial_models as sm


def cv_groups(train, how: str, n_blocks: int = 5) -> np.ndarray:
    if how in ('sample', 'group'):
        return train.obs[how].astype(str).to_numpy()
    if how == 'spatial_blocks':
        from sklearn.cluster import KMeans
        groups = np.empty(train.n_obs, dtype=object)
        for s in train.obs['sample'].unique():
            sel = (train.obs['sample'] == s).to_numpy()
            k = min(n_blocks, int(sel.sum()))
            lab = KMeans(n_clusters=k, n_init=4, random_state=sm.RANDOM_STATE).fit_predict(train.obsm['spatial'][sel])
            groups[sel] = [f'{s}_block{b}' for b in lab]
        return groups.astype(str)
    raise ValueError(f'Unknown cv_group {how!r}')


def run_cv(X, y, groups, model_spec, kind, n_targets, n_folds, classes=None):
    from sklearn.model_selection import GroupKFold
    n_groups = len(np.unique(groups))
    if n_groups < 2:
        raise ValueError('Cross-validation needs at least 2 groups (samples); use --cv_group spatial_blocks '
                         'for a single slide.')
    folds = GroupKFold(n_splits=min(n_folds, n_groups))
    oof = np.zeros((len(X), n_targets), np.float32) if kind == 'regression' else np.empty(len(X), dtype=object)
    fold_id = np.full(len(X), -1)
    fold_rows = []
    for k, (tr, va) in enumerate(folds.split(X, y, groups)):
        model = sm.make_model(model_spec, kind, X.shape[1], n_targets)
        model.fit(X[tr], y[tr])
        pred = model.predict(X[va])
        fold_id[va] = k
        if kind == 'regression':
            oof[va] = np.asarray(pred).reshape(len(va), -1)
            r2 = [sm.regression_metrics(y[va, j], oof[va, j])['r2'] for j in range(n_targets)]
            fold_rows.append({'fold': k, 'n_train': len(tr), 'n_val': len(va),
                              'val_groups': ','.join(sorted(set(groups[va]))), 'median_r2': float(np.nanmedian(r2))})
        else:
            oof[va] = pred
            m = sm.classification_metrics(y[va], pred, classes)
            fold_rows.append({'fold': k, 'n_train': len(tr), 'n_val': len(va),
                              'val_groups': ','.join(sorted(set(groups[va]))), 'macro_f1': m['macro_f1'],
                              'balanced_accuracy': m['balanced_accuracy']})
        print(f'fold {k}: {fold_rows[-1]}')
    return oof, fold_id, pd.DataFrame(fold_rows)


def per_sample_metrics(y, oof, samples, target_names):
    rows = []
    for s in np.unique(samples):
        sel = samples == s
        for j, t in enumerate(target_names):
            rows.append({'sample': s, 'target': t, **sm.regression_metrics(y[sel, j], oof[sel, j])})
    return pd.DataFrame(rows)


def importance_table(imp: np.ndarray, target_names, feature_names, input_idx, layout, method) -> pd.DataFrame:
    df = pd.DataFrame(imp, index=target_names, columns=input_idx).rename_axis('target').reset_index()
    df = df.melt(id_vars='target', var_name='feature', value_name='importance')
    df['feature'] = df['feature'].astype(int)
    df['feature_name'] = [feature_names[i] if feature_names and i < len(feature_names) else str(i) for i in df['feature']]
    if layout:
        nch = 1 + max(sh.channel for sh in layout)
        det = pd.DataFrame(ll.feature_details(layout, fe.channel_names(nch))).set_index('feature')
        df = df.join(det[['channel', 'channel_name', 'radius', 'npoints', 'bin', 'pattern']], on='feature')
    df['abs_importance'] = df['importance'].abs()
    df['rank'] = df.groupby('target')['abs_importance'].rank(ascending=False, method='first').astype(int)
    df['method'] = method
    return df.sort_values(['target', 'rank'])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--training', required=True, help='training h5ad from spatial_targets.py')
    p.add_argument('--model_spec', default='{"name": "ridge", "alpha": 1.0}')
    p.add_argument('--transform', default='auto', help=f'auto or one of {ll.TRANSFORMS}')
    p.add_argument('--legacy_last_subhist', action='store_true',
                   help='reproduce the published models (last sub-histogram left un-normalised)')
    p.add_argument('--max_radius', type=float, default=None, help='use only LBP radii <= this value')
    p.add_argument('--cv_group', default='sample', choices=['sample', 'group', 'spatial_blocks'])
    p.add_argument('--cv_folds', type=int, default=5)
    p.add_argument('--out_prefix', default='')
    a = p.parse_args(argv)

    import anndata as ad
    train = ad.read_h5ad(a.training)
    model_spec = json.loads(a.model_spec)
    target_spec = json.loads(train.uns['target_spec'])
    kind = train.uns['target_kind']
    classes = json.loads(train.uns['classes'])
    extractor_meta = json.loads(train.uns['feature_extractor'])
    image_info = json.loads(train.uns['image_info'])
    feature_names = json.loads(train.uns['feature_names'])
    dataset = str(train.uns['dataset'])
    prefix = a.out_prefix or f'{sio.safe_name(target_spec["name"])}__{sio.safe_name(dataset)}__' \
                             f'{sio.safe_name(model_spec.get("name", "ridge"))}'

    ft = sm.transform_from_extractor_meta(extractor_meta, a.transform, not a.legacy_last_subhist, a.max_radius)
    X = ft(train.obsm['features'])
    target_names = train.var_names.tolist()
    if kind == 'regression':
        y = np.asarray(train.X, dtype=np.float32)
        keep = y.std(axis=0) > 0
        if not keep.all():
            print(f'dropping {int((~keep).sum())} constant targets')
            y, target_names = y[:, keep], [t for t, k in zip(target_names, keep) if k]
    else:
        y = train.obs['label'].astype(str).to_numpy()
    n_targets = len(target_names) if kind == 'regression' else 1

    try:
        sm.make_model(model_spec, kind, X.shape[1], n_targets)
    except sm.UnsupportedModel as e:
        print(f'SKIPPED: {e}')
        return
    groups = cv_groups(train, a.cv_group)
    print(f'{prefix}: {X.shape[0]} spots x {X.shape[1]} features ({ft.transform}), {n_targets} targets, '
          f'{len(np.unique(groups))} CV groups ({a.cv_group})')
    oof, fold_id, folds = run_cv(X, y, groups, model_spec, kind, n_targets, a.cv_folds, classes)
    folds.to_csv(f'{prefix}.cv_folds.tsv', sep='\t', index=False)

    samples = train.obs['sample'].astype(str).to_numpy()
    obs = train.obs[['sample', 'group']].copy()
    obs['cv_fold'] = fold_id
    summary = {'prefix': prefix, 'target_set': target_spec['name'], 'target_type': target_spec['type'],
               'dataset': dataset, 'model': model_spec, 'kind': kind, 'transform': ft.transform,
               'extractor': extractor_meta['name'], 'n_spots': int(X.shape[0]), 'n_features': int(X.shape[1]),
               'n_samples': int(train.obs['sample'].nunique()), 'cv_group': a.cv_group,
               'n_folds': int(folds.shape[0])}
    if kind == 'regression':
        metrics = pd.DataFrame([{'target': t, **sm.regression_metrics(y[:, j], oof[:, j])}
                                for j, t in enumerate(target_names)]).sort_values('r2', ascending=False)
        per_sample_metrics(y, oof, samples, target_names).to_csv(f'{prefix}.cv_metrics_per_sample.tsv',
                                                                  sep='\t', index=False)
        summary.update({'n_targets': n_targets, 'median_r2': float(metrics['r2'].median()),
                        'mean_r2': float(metrics['r2'].mean()),
                        'median_pearson': float(metrics['pearson_r'].median()),
                        'n_targets_r2_gt_0.1': int((metrics['r2'] > 0.1).sum()),
                        'top_targets': metrics.head(10)[['target', 'r2', 'pearson_r']].to_dict('records')})
        oof_ad = ad.AnnData(X=oof, obs=obs, var=pd.DataFrame(index=target_names))
        oof_ad.layers['observed'] = y
    else:
        m = sm.classification_metrics(y, oof.astype(str), classes)
        metrics = pd.DataFrame({'class': classes, 'f1': [m['per_class_f1'][c] for c in classes],
                                'support': [int((y == c).sum()) for c in classes]})
        summary.update({k: m[k] for k in ('macro_f1', 'balanced_accuracy', 'accuracy', 'confusion_matrix')})
        summary['classes'] = classes
        obs['observed'] = pd.Categorical(y, categories=classes)
        obs['predicted'] = pd.Categorical(oof.astype(str), categories=classes)
        oof_ad = ad.AnnData(X=np.zeros((len(y), 1), np.float32), obs=obs, var=pd.DataFrame(index=[target_spec['name']]))
    metrics.to_csv(f'{prefix}.cv_metrics.tsv', sep='\t', index=False)
    oof_ad.obsm['spatial'] = np.asarray(train.obsm['spatial'])
    oof_ad.uns['summary'] = json.dumps(sm.jsonable(summary))
    oof_ad.write_h5ad(f'{prefix}.oof.h5ad', compression='gzip')

    # --- final model on all spots --- #
    model = sm.make_model(model_spec, kind, X.shape[1], n_targets)
    model.fit(X, y)
    imp, method = sm.feature_importance(model, X, y, kind)
    imp_names = target_names if kind == 'regression' else (classes if imp.shape[0] == len(classes) else
                                                           [target_spec['name']] * imp.shape[0])
    if kind == 'classification' and imp.shape[0] == 1 and len(classes) == 2:
        imp_names = [classes[1]]
    imp_df = importance_table(imp, imp_names, feature_names, ft.input_indices(train.obsm['features'].shape[1]),
                              ft.layout, method)
    imp_df.to_csv(f'{prefix}.importance.tsv', sep='\t', index=False)
    train_stats = {'X_mean': X.mean(axis=0).tolist(), 'X_std': X.std(axis=0).tolist(),
                   'target_mean': (y.mean(axis=0).tolist() if kind == 'regression' else None),
                   'cv_metrics': metrics.to_dict('records')}
    sm.save_bundle(f'{prefix}.model.joblib', model, ft, target_names if kind == 'regression' else [target_spec['name']],
                   kind, classes, extractor_meta, image_info, target_spec, model_spec, dataset, train_stats,
                   feature_names)
    summary['importance_method'] = method
    with open(f'{prefix}.summary.json', 'w') as f:
        json.dump(sm.jsonable(summary), f, indent=2)
    print(json.dumps({k: v for k, v in summary.items() if k not in ('top_targets', 'confusion_matrix')}, default=str))


if __name__ == '__main__':
    main()
