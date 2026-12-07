#!/usr/bin/env python3
"""
Build supervised training sets: image features of every spot + the targets to predict.

Target sets are JSON specs with a ``name`` and a ``type``:

=================  ===========================================================================
``hvg``            highly variable genes (scanpy ``flavor``: ``seurat`` default, ``cell_ranger`` or
                   ``seurat_v3`` on raw counts). ``n_top_genes`` (50), ``strategy``: ``global``
                   (batch-aware scanpy HVGs over all training spots, ``batch_key: sample``) or
                   ``per_group`` (HEST-1k style per group: drop genes expressed in less than
                   ``min_spots_frac`` (0.1) of spots, CP10k + log1p, top ``n_candidates`` (100)
                   HVGs, then the kurtosis filter). ``kurtosis_filter``: ``lowest`` (published
                   choice: genes whose per-sample detection rate is least outlier-driven),
                   ``highest`` or ``none``. ``exclude_mito_ribo`` (true).
``genes``          a custom gene panel: ``genes: [...]`` and/or ``file: panel.txt``.
``obs``            numeric ``obs`` columns (e.g. cell-type / niche abundances):
                   ``columns: [...]``, ``prefix: niche_`` or ``regex: ...``.
``feature_type``   ``X`` columns with ``var['feature_types'] == feature_type``
                   (GBMSpace AnnDatas store niches / cell states in X).
``classification`` a categorical label: ``column: histology`` or the dominant one of several
                   abundance columns (``argmax_of: {prefix: niche_}``); spots whose dominant
                   fraction is below ``min_fraction`` are left out.
=================  ===========================================================================

Gene targets are CP10k + log1p normalised (``normalize: auto`` = only if X holds raw counts),
after removing spots with fewer than ``min_counts`` UMIs (500) and genes with fewer than
``min_gene_counts`` (5) in total.

``scope: pooled`` trains one model on all training samples; ``scope: per_group`` one model per
samplesheet ``group`` (e.g. patient / tumour), as in the GBMSpace per-tumour models.

Output: one ``<target_set>__<dataset>.training.h5ad`` per dataset with ``X`` = targets,
``obsm['features']`` = image features and ``uns`` = target spec, extractor and image metadata.
"""

from __future__ import annotations

import argparse
import json
import re

import numpy as np
import pandas as pd

import spatial_io as sio


REGRESSION, CLASSIFICATION = 'regression', 'classification'
GENE_TYPES = ('hvg', 'genes')


# --- column selection helpers --- #

def select_columns(columns, spec: dict, allow_missing: bool = False) -> list[str]:
    """Columns named in ``spec['columns']`` and/or matching ``prefix``/``regex``.

    With ``allow_missing`` (evaluation of new samples) absent named columns are kept so the
    caller can fill them with zeros instead of raising."""
    columns = [str(c) for c in columns]
    chosen = list(spec.get('columns') or [])
    if spec.get('prefix'):
        chosen += [c for c in columns if c.startswith(spec['prefix'])]
    if spec.get('regex'):
        chosen += [c for c in columns if re.search(spec['regex'], c)]
    missing = [c for c in spec.get('columns') or [] if c not in columns]
    if missing and not allow_missing:
        raise KeyError(f'Columns not found: {missing}')
    if missing:
        print(f'Columns not found (treated as 0): {missing}')
    return list(dict.fromkeys(chosen))


def read_gene_list(spec: dict) -> list[str]:
    genes = list(spec.get('genes') or [])
    if spec.get('file'):
        with open(spec['file']) as f:
            for line in f:
                tok = re.split(r'[\t,]', line.strip())[0]
                if tok and not tok.startswith('#') and tok.lower() not in ('gene', 'genes', 'symbol'):
                    genes.append(tok)
    return list(dict.fromkeys(genes))


def target_kind(spec: dict) -> str:
    return CLASSIFICATION if spec['type'] == 'classification' else REGRESSION


# --- expression preprocessing --- #

def expression_adata(adata, spec: dict):
    """Gene expression block, spot/gene QC filters and normalisation (returns a copy)."""
    import scanpy as sc
    x = sio.gene_expression_view(adata, spec.get('feature_type', 'Gene Expression')).copy()
    if spec.get('layer'):
        x.X = x.layers[spec['layer']]
    x.var_names_make_unique()
    counts = sio.looks_like_counts(x.X)
    if counts and spec.get('min_counts', 500):
        keep = np.asarray(x.X.sum(axis=1)).ravel() >= float(spec.get('min_counts', 500))
        x = x[keep].copy()
    if spec.get('exclude_mito_ribo', True):
        mito, ribo = sio.mito_ribo_mask(x.var_names)
        x = x[:, ~(mito | ribo)].copy()
    if counts and spec.get('min_gene_counts', 5):
        sc.pp.filter_genes(x, min_counts=float(spec.get('min_gene_counts', 5)))
    if counts:
        x.layers['counts'] = x.X.copy()  # for flavor: seurat_v3
    sio.normalize_log1p(x, mode=spec.get('normalize', 'auto'))
    return x


def _detection_kurtosis(x, genes) -> np.ndarray:
    """Kurtosis (over samples) of the fraction of spots in which each gene is detected."""
    from scipy.stats import kurtosis
    props = []
    for s in x.obs['sample'].unique():
        sub = x[x.obs['sample'] == s, genes].X
        props.append(np.asarray((sub > 0).sum(axis=0)).ravel() / sub.shape[0])
    return kurtosis(np.vstack(props), axis=0)


def kurtosis_select(x, genes: list[str], n: int, keep: str) -> list[str]:
    if keep in (None, 'none', False) or len(genes) <= n:
        return genes[:n]
    if x.obs['sample'].nunique() < 4:
        print(f'kurtosis filter needs >= 4 samples ({x.obs["sample"].nunique()} given); keeping the top HVGs')
        return genes[:n]
    k = np.nan_to_num(_detection_kurtosis(x, genes), nan=np.inf if keep == 'lowest' else -np.inf)
    order = np.argsort(k) if keep == 'lowest' else np.argsort(-k)
    return [genes[i] for i in order[:n]]


def select_hvgs(x, spec: dict) -> list[str]:
    import scanpy as sc
    n = int(spec.get('n_top_genes', 50))
    kurt = spec.get('kurtosis_filter', 'none')
    n_cand = int(spec.get('n_candidates', 2 * n if kurt not in (None, 'none') else n))
    flavor = spec.get('flavor', 'seurat')
    kw = {'flavor': flavor}
    if flavor == 'seurat_v3':
        if 'counts' not in x.layers:
            raise ValueError('HVG flavor seurat_v3 needs raw counts in X (or `layer`)')
        kw['layer'] = 'counts'
    if spec.get('strategy', 'global') == 'per_group':
        # HEST-1k approach on this set of spots (called once per group by the caller)
        min_frac = float(spec.get('min_spots_frac', 0.1))
        detected = np.asarray((x.X > 0).sum(axis=0)).ravel() / x.n_obs
        x = x[:, detected >= min_frac].copy()
        sc.pp.highly_variable_genes(x, n_top_genes=min(n_cand, x.n_vars), **kw)
    else:
        batch_key = spec.get('batch_key', 'sample')
        batch_key = batch_key if batch_key in x.obs and x.obs[batch_key].nunique() > 1 else None
        sc.pp.highly_variable_genes(x, n_top_genes=min(n_cand, x.n_vars), batch_key=batch_key, **kw)
    var = x.var[x.var['highly_variable']]
    if 'highly_variable_rank' in var:
        genes = var.sort_values('highly_variable_rank').index.tolist()
    elif 'dispersions_norm' in var:
        genes = var.sort_values('dispersions_norm', ascending=False).index.tolist()
    else:
        genes = var.index.tolist()
    return kurtosis_select(x, genes, n, kurt)


# --- target matrices --- #

def compute_targets(adata, spec: dict, target_names: list[str] | None = None, classes: list[str] | None = None):
    """Targets of one AnnData (or a concatenation).

    Returns ``(Y, target_names, spot_names, classes)``; ``Y`` is float (regression) or
    string labels (classification). ``target_names``/``classes`` fix the output columns
    (e.g. to evaluate test samples with the training targets).
    """
    t = spec['type']
    if t in GENE_TYPES:
        x = expression_adata(adata, spec)
        if target_names is None:
            if t == 'hvg':
                target_names = select_hvgs(x, spec)
            else:
                panel = read_gene_list(spec)
                target_names = [g for g in panel if g in set(x.var_names)]
                dropped = sorted(set(panel) - set(target_names))
                if dropped:
                    print(f'{len(dropped)} panel genes not found / filtered out: {dropped[:20]}')
        present = [g for g in target_names if g in set(x.var_names)]
        Y = np.zeros((x.n_obs, len(target_names)), dtype=np.float32)
        if present:
            idx = [target_names.index(g) for g in present]
            Y[:, idx] = sio.dense(x[:, present].X)
        return Y, list(target_names), x.obs_names.tolist(), None

    if t == 'feature_type':
        x = sio.gene_expression_view(adata, spec['feature_type'])
        cols = target_names or x.var_names.tolist()
        Y = np.zeros((x.n_obs, len(cols)), dtype=np.float32)
        present = [c for c in cols if c in set(x.var_names)]
        Y[:, [cols.index(c) for c in present]] = sio.dense(x[:, present].X)
        return Y, list(cols), x.obs_names.tolist(), None

    if t == 'obs':
        cols = target_names or select_columns(adata.obs.columns, spec)
        if not cols:
            raise ValueError(f'Target set {spec["name"]!r}: no obs columns selected.')
        df = adata.obs.reindex(columns=cols).apply(pd.to_numeric, errors='coerce').fillna(0.0)
        return df.to_numpy(np.float32), list(cols), adata.obs_names.tolist(), None

    if t == 'classification':
        if spec.get('column'):
            labels = adata.obs[spec['column']].astype(str)
            keep = ~labels.isin(spec.get('exclude_labels', ['nan', '', 'None']))
        else:
            cols = select_columns(adata.obs.columns, spec['argmax_of'], allow_missing=classes is not None)
            ab = adata.obs.reindex(columns=cols).apply(pd.to_numeric, errors='coerce').fillna(0.0)
            labels = ab.idxmax(axis=1).astype(str)
            frac = ab.max(axis=1) / ab.sum(axis=1).replace(0, np.nan)
            keep = frac.fillna(0) >= float(spec.get('min_fraction', 0.0))
            if spec.get('strip_prefix', True) and spec['argmax_of'].get('prefix'):
                labels = labels.str.replace('^' + re.escape(spec['argmax_of']['prefix']), '', regex=True)
        labels = labels[keep]
        if classes is not None:
            labels = labels[labels.isin(classes)]
        return labels.to_numpy(str)[:, None], [spec['name']], labels.index.tolist(), \
            classes if classes is not None else sorted(labels.unique())

    raise ValueError(f'Unknown target type {t!r}')


# --- training set assembly --- #

def load_sample(adata_path: str, features_path: str):
    import anndata as ad
    adata = ad.read_h5ad(adata_path)
    adata.obs_names_make_unique()
    feats = ad.read_h5ad(features_path)
    common = adata.obs_names.intersection(feats.obs_names)
    adata = adata[common].copy()
    adata.obs['sample'] = feats.obs.loc[common, 'sample'].to_numpy()
    adata.obs['group'] = feats.obs.loc[common, 'group'].to_numpy()
    return adata, feats[common].copy()


def assemble(samples: list[tuple[str, str]], spec: dict, scope: str = 'pooled', min_samples: int = 1):
    """Yield ``(dataset_name, training AnnData)`` for every dataset of a target set."""
    import anndata as ad
    loaded = [load_sample(a, f) for a, f in samples]
    adata = ad.concat([a for a, _ in loaded], join='outer', merge='first', uns_merge='first')
    adata.obs_names_make_unique()
    feats = ad.concat([f for _, f in loaded], join='inner', merge='first')
    feats.obs_names = adata.obs_names
    feats_meta = loaded[0][1].uns

    groups = ['all'] if scope == 'pooled' else sorted(adata.obs['group'].astype(str).unique())
    for g in groups:
        sel = np.ones(adata.n_obs, bool) if g == 'all' else (adata.obs['group'].astype(str) == g).to_numpy()
        sub = adata[sel].copy()
        if sub.obs['sample'].nunique() < min_samples:
            print(f'{spec["name"]}/{g}: {sub.obs["sample"].nunique()} samples < min_samples={min_samples}; skipped')
            continue
        Y, names, spots, classes = compute_targets(sub, spec)
        f = feats[spots]
        out = ad.AnnData(X=Y.astype(np.float32) if target_kind(spec) == REGRESSION else np.zeros((len(spots), 1), np.float32),
                         obs=sub.obs.loc[spots, ['sample', 'group']].copy(), var=pd.DataFrame(index=names))
        if target_kind(spec) == CLASSIFICATION:
            out.obs['label'] = pd.Categorical(Y[:, 0], categories=classes)
        out.obsm['features'] = np.asarray(f.X, dtype=np.float32)
        out.obsm['spatial'] = np.asarray(f.obsm['spatial'])
        out.uns['target_spec'] = json.dumps(spec)
        out.uns['target_kind'] = target_kind(spec)
        out.uns['classes'] = json.dumps(classes)
        out.uns['dataset'] = g
        out.uns['feature_names'] = json.dumps(f.var_names.tolist())
        for k in ('feature_extractor', 'image_info'):
            out.uns[k] = feats_meta[k]
        present = set(sub.obs['sample'].astype(str))
        out.uns['image_info_per_sample'] = json.dumps({
            str(f.obs['sample'].iloc[0]): json.loads(f.uns['image_info'])
            for _, f in loaded if f.n_obs and str(f.obs['sample'].iloc[0]) in present})
        print(f'{spec["name"]}/{g}: {out.n_obs} spots from {out.obs["sample"].nunique()} samples, '
              f'{len(names)} targets ({target_kind(spec)})')
        yield g, out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--samples', required=True,
                   help='TSV with columns sample, adata, features (training samples only)')
    p.add_argument('--target_spec', required=True, help='target set spec (JSON)')
    p.add_argument('--scope', default='pooled', choices=['pooled', 'per_group'])
    p.add_argument('--min_samples', type=int, default=2)
    a = p.parse_args(argv)

    spec = json.loads(a.target_spec)
    sheet = pd.read_csv(a.samples, sep='\t')
    pairs = list(zip(sheet['adata'], sheet['features']))
    n = 0
    for dataset, out in assemble(pairs, spec, a.scope, a.min_samples):
        out.write_h5ad(f'{sio.safe_name(spec["name"])}__{sio.safe_name(dataset)}.training.h5ad', compression='gzip')
        n += 1
    if n == 0:
        raise SystemExit(f'Target set {spec["name"]!r}: no dataset with >= {a.min_samples} samples.')


if __name__ == '__main__':
    main()
