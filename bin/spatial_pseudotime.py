#!/usr/bin/env python3
"""
Unsupervised morphology pseudotime of one spatial sample and the genes that follow it.

Pipeline (fastLBP paper, ``pseudotime_and_trajectory_analysis_validation``):

1. Spots: in-tissue spots (``obs['in_tissue']`` and, by default, the Otsu tissue mask).
2. Embedding: image features -> transform (Hellinger for LBP) -> PCA(``n_pcs``) and early fusion
   with isotropically scaled coordinates ``[(1 - w) * PCs | w * xy / max(xy)]`` (``w`` = 0.3).
3. kNN graph (15) -> Leiden (0.5) -> PAGA -> UMAP (PAGA init) -> diffusion map -> DPT from a root.
   Roots: ``auto`` (extreme of the first diffusion component, scanpy's heuristic), ``first_spot``
   (published default), ``max:<cols>`` / ``min:<cols>`` (spot with the max/min sum of obs columns
   or genes, e.g. ``max:niche_necrosis``), ``cluster:<id>`` (most central spot of a Leiden cluster).
4. Confounders (optional, e.g. cell-state abundances): mutual information of every column with
   pseudotime vs a 50x permutation null (95th percentile); significant columns are summarised by
   their first principal component and used as a covariate.
5. Genes (mito/ribo removed, CP10k+log1p if raw counts): OLS ``expr ~ bs(pseudotime, df=3) [+ PC1]``,
   joint F-test of the spline terms, effect = fitted(end) - fitted(start), adjusted R2. All genes
   share one design matrix, so they are fitted jointly by least squares (identical to fitting them
   one by one with statsmodels, but orders of magnitude faster).
6. Rank = -log10(p) * sign(effect) (+1e-9 jitter) -> ``gseapy.prerank`` (optional) on an Enrichr
   library name (downloaded) or a local GMT file.

Outputs: ``<sample>.pseudotime.h5ad`` (spots: pseudotime, clusters, UMAP, covariate),
``.trajectory_genes.tsv``, ``.gsea_prerank.tsv``, ``.confounders.tsv``, ``.pseudotime.png``,
``.summary.json``.
"""

from __future__ import annotations

import argparse
import json
import re

import numpy as np
import pandas as pd

import lbp_layout as ll
import spatial_io as sio

RANDOM_STATE = 42
FUSED_KEY = 'X_fused'
CLUSTER_KEY = 'morph_clusters'
COVARIATE = 'confounder_pc1'


# --- embedding / trajectory --- #

def fused_embedding(X_raw, meta: dict, xy: np.ndarray, transform='auto', n_pcs=30, spatial_weight=0.3,
                    legacy_last_subhist=False):
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    layout = ll.layout_from_records(meta['layout']) if meta.get('layout') else None
    if transform == 'auto':
        transform = ll.default_transform(bool(layout))
    X = ll.apply_transform(X_raw, transform, layout, not legacy_last_subhist)
    if not layout and transform == 'none':
        X = StandardScaler().fit_transform(X)
    n_pcs = int(min(n_pcs, X.shape[0] - 1, X.shape[1]))
    pcs = PCA(n_components=n_pcs, random_state=RANDOM_STATE).fit_transform(X)
    xy = np.asarray(xy, dtype=float)
    xy_s = xy / np.max(xy)
    return np.hstack([(1 - spatial_weight) * pcs, spatial_weight * xy_s]), transform


def trajectory(adata, n_neighbors=15, resolution=0.5):
    import scanpy as sc
    sc.pp.neighbors(adata, use_rep=FUSED_KEY, n_neighbors=n_neighbors, random_state=RANDOM_STATE)
    sc.tl.leiden(adata, resolution=resolution, key_added=CLUSTER_KEY, random_state=RANDOM_STATE,
                 flavor='igraph', n_iterations=2, directed=False)
    sc.tl.paga(adata, groups=CLUSTER_KEY)
    sc.pl.paga(adata, plot=False)
    sc.tl.umap(adata, init_pos='paga', random_state=RANDOM_STATE)
    sc.tl.diffmap(adata)


def column_sum(adata, expr_adata, cols: list[str]) -> np.ndarray:
    tot = np.zeros(adata.n_obs)
    for c in cols:
        if c in adata.obs:
            tot += pd.to_numeric(adata.obs[c], errors='coerce').fillna(0).to_numpy()
        elif expr_adata is not None and c in expr_adata.var_names:
            tot += sio.dense(expr_adata[adata.obs_names, c].X).ravel()
        else:
            matched = [o for o in adata.obs.columns if re.fullmatch(c, str(o))]
            if not matched:
                raise KeyError(f'root column {c!r} not found in obs or genes')
            tot += adata.obs[matched].apply(pd.to_numeric, errors='coerce').fillna(0).sum(axis=1).to_numpy()
    return tot


def choose_root(adata, root: str, expr_adata=None) -> int:
    if root == 'first_spot':
        return 0
    if root == 'auto':
        dc1 = adata.obsm['X_diffmap'][:, 1]
        # the extreme of DC1 on the side with fewer spots (tips are sparse)
        return int(np.argmax(dc1) if (dc1 > np.median(dc1)).sum() <= (dc1 < np.median(dc1)).sum() else np.argmin(dc1))
    kind, _, arg = root.partition(':')
    if kind in ('max', 'min'):
        tot = column_sum(adata, expr_adata, [c.strip() for c in arg.split('+') if c.strip()])
        if kind == 'max' and np.nanmax(tot) <= 0:
            raise ValueError(f'root {root!r}: all values are 0 in this sample')
        return int(np.nanargmax(tot) if kind == 'max' else np.nanargmin(tot))
    if kind == 'cluster':
        sel = np.flatnonzero(adata.obs[CLUSTER_KEY].astype(str) == arg)
        if not len(sel):
            raise ValueError(f'root cluster {arg!r} not found')
        emb = adata.obsm[FUSED_KEY][sel]
        return int(sel[np.argmin(((emb - emb.mean(0)) ** 2).sum(1))])
    raise ValueError(f'Unknown root strategy {root!r}')


# --- confounders --- #

def mi_permutation_cutoff(abund, pt, n_permutations=50, q=95, seed=42) -> float:
    from sklearn.feature_selection import mutual_info_regression
    rng = np.random.RandomState(seed)
    noise = []
    for _ in range(n_permutations):
        sh = rng.permutation(pt).reshape(-1, 1)
        noise.extend(mutual_info_regression(sh, abund[:, j], random_state=RANDOM_STATE)[0] for j in range(abund.shape[1]))
    return float(np.percentile(noise, q))


def confounder_covariate(abund: pd.DataFrame, pt: np.ndarray, n_permutations=50):
    """Returns ``(PC1 of significant columns or None, MI table)``."""
    from sklearn.decomposition import PCA
    from sklearn.feature_selection import mutual_info_regression
    A = abund.to_numpy(float)
    keep = A.std(axis=0) > 0
    A, cols = A[:, keep], abund.columns[keep]
    if A.shape[1] == 0:
        return None, pd.DataFrame(columns=['column', 'mutual_information', 'significant'])
    cutoff = mi_permutation_cutoff(A, pt, n_permutations)
    mi = np.array([mutual_info_regression(pt.reshape(-1, 1), A[:, j], random_state=RANDOM_STATE)[0]
                   for j in range(A.shape[1])])
    tab = pd.DataFrame({'column': cols, 'mutual_information': mi, 'significant': mi >= cutoff})
    tab = tab.sort_values('mutual_information', ascending=False)
    tab.attrs['cutoff'] = cutoff
    sig = tab.loc[tab['significant'], 'column'].tolist()
    if not sig:
        return None, tab
    pc1 = PCA(n_components=1, random_state=RANDOM_STATE).fit_transform(abund[sig].to_numpy(float)).ravel()
    return pc1, tab


# --- gene trends --- #

def spline_basis(pt: np.ndarray, df: int = 3):
    import patsy
    basis = patsy.dmatrix(f'bs(pt, df={df}) - 1', {'pt': pt}, return_type='matrix')
    return np.asarray(basis), basis.design_info


def fit_gene_trends(Y: np.ndarray, pt: np.ndarray, cov: np.ndarray | None, genes, df: int = 3) -> pd.DataFrame:
    """Vectorised OLS ``y ~ 1 + bs(pt, df) [+ cov]`` for all genes (columns of ``Y``)."""
    import patsy
    from scipy import stats
    n = len(pt)
    B, info = spline_basis(pt, df)
    cols = [np.ones(n)] + ([cov] if cov is not None else [])
    reduced = np.column_stack(cols)
    full = np.column_stack([reduced, B])
    p_full, p_red = full.shape[1], reduced.shape[1]
    Y = np.asarray(Y, dtype=np.float64)

    coef, *_ = np.linalg.lstsq(full, Y, rcond=None)
    rss_f = ((Y - full @ coef) ** 2).sum(0)
    coef_r, *_ = np.linalg.lstsq(reduced, Y, rcond=None)
    rss_r = ((Y - reduced @ coef_r) ** 2).sum(0)
    tss = ((Y - Y.mean(0)) ** 2).sum(0)
    dfd = n - p_full
    with np.errstate(divide='ignore', invalid='ignore'):
        F = ((rss_r - rss_f) / df) / (rss_f / dfd)
        p = stats.f.sf(F, df, dfd)
        r2_adj = 1 - (rss_f / dfd) / (tss / (n - 1))
    ends = np.asarray(patsy.build_design_matrices([info], {'pt': np.array([pt.min(), pt.max()])})[0])
    spline_coef = coef[p_red:]
    effect = (ends[1] - ends[0]) @ spline_coef
    out = pd.DataFrame({'gene': list(genes), 'p_value': p, 'effect_size': effect, 'r2': r2_adj, 'F': F})
    out = out[np.isfinite(out['p_value']) & (tss > 0)]
    return out


def ranking_metric(df: pd.DataFrame, seed=42) -> pd.Series:
    rng = np.random.RandomState(seed)
    r = -np.log10(df['p_value'].to_numpy() + 1e-300) * np.sign(df['effect_size'].to_numpy()) \
        + rng.uniform(-1e-9, 1e-9, size=len(df))
    return pd.Series(r, index=df['gene'].to_numpy()).sort_values(ascending=False)


def load_gene_sets(source: str, min_size: int = 1, max_size: int = 100000) -> dict[str, list[str]]:
    """Local ``.gmt`` / Enrichr ``.txt`` file, or an Enrichr library name (downloaded by gseapy)."""
    import os
    if os.path.exists(source):
        sets = {}
        with open(source) as f:
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 2:
                    continue
                genes = [g.split(',')[0].strip() for g in parts[1:] if g.strip()]
                # GMT: name, description, genes... | Enrichr txt: name, '', genes...
                if source.endswith('.gmt') and len(parts) > 2:
                    genes = [g.strip() for g in parts[2:] if g.strip()]
                sets[parts[0]] = list(dict.fromkeys(genes))
    else:
        import gseapy as gp
        sets = gp.get_library(name=source, organism='human')
    return {k: v for k, v in sets.items() if min_size <= len(v) <= max_size}


def prerank(rnk: pd.Series, gene_sets: dict, permutations=1000, threads=1, min_size=5, max_size=1000):
    import gseapy as gp
    res = gp.prerank(rnk=rnk, gene_sets=gene_sets, permutation_num=permutations, outdir=None, seed=42,
                     threads=threads, min_size=min_size, max_size=max_size, verbose=False)
    return res.res2d


# --- figure --- #

def pseudotime_figure(sp, trends: pd.DataFrame, Y: pd.DataFrame, out_png, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    import report_style as rs
    rs.apply_mpl_style()
    xy = sp.obsm['spatial']
    pt = sp.obs['dpt_pseudotime'].to_numpy()
    top = trends.sort_values('p_value').head(6)['gene'].tolist()
    fig = plt.figure(figsize=(15, 8))
    gs = fig.add_gridspec(2, 6)
    ax = fig.add_subplot(gs[0, 0:2])
    s = ax.scatter(xy[:, 0], xy[:, 1], c=pt, cmap=rs.sequential_cmap(), s=8, linewidths=0)
    ax.scatter(*xy[sp.uns['iroot']], marker='*', s=220, c=rs.CATEGORICAL[1], edgecolors='white', linewidths=1.5)
    ax.invert_yaxis(); ax.set_aspect('equal'); ax.axis('off'); ax.set_title('pseudotime (★ = root spot)')
    fig.colorbar(s, ax=ax, fraction=0.04)
    ax = fig.add_subplot(gs[0, 2:4])
    cl = sp.obs[CLUSTER_KEY].astype(int).to_numpy()
    ccmap = rs.categorical_cmap(cl.max() + 1)
    ax.scatter(xy[:, 0], xy[:, 1], c=cl, cmap=ccmap, vmin=-0.5, vmax=cl.max() + 0.5, s=8, linewidths=0)
    ax.invert_yaxis(); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(f'morphology clusters (n={cl.max() + 1})')
    ax.legend(handles=[Patch(color=ccmap(i), label=str(i)) for i in range(cl.max() + 1)], fontsize=7, ncol=2,
              loc='upper left', bbox_to_anchor=(1, 1), title='cluster', title_fontsize=7)
    ax = fig.add_subplot(gs[0, 4:6])
    u = sp.obsm['X_umap']
    ax.scatter(u[:, 0], u[:, 1], c=pt, cmap=rs.sequential_cmap(), s=6, linewidths=0)
    ax.set_title('UMAP of fused LBP + space'); ax.set_xticks([]); ax.set_yticks([])
    order = np.argsort(pt)
    for k, g in enumerate(top):
        ax = fig.add_subplot(gs[1, k])
        y = Y[g].to_numpy()
        ax.scatter(pt, y, s=3, alpha=0.3, c='#9c9c9c', linewidths=0)
        win = max(5, len(pt) // 25)
        ax.plot(pt[order], pd.Series(y[order]).rolling(win, center=True, min_periods=1).mean(), c=rs.CATEGORICAL[0], lw=2)
        row = trends.set_index('gene').loc[g]
        ax.set_title(f'{g}\nadj.R2={row.r2:.2f} p={row.p_value:.1e}', fontsize=8)
        ax.set_xlabel('pseudotime', fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)


# --- main --- #

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--features', required=True)
    p.add_argument('--adata', required=True)
    p.add_argument('--sample', default='')
    p.add_argument('--transform', default='auto')
    p.add_argument('--legacy_last_subhist', action='store_true')
    p.add_argument('--n_pcs', type=int, default=30)
    p.add_argument('--spatial_weight', type=float, default=0.3)
    p.add_argument('--n_neighbors', type=int, default=15)
    p.add_argument('--resolution', type=float, default=0.5)
    p.add_argument('--otsu_filter', default='true', choices=['true', 'false'])
    p.add_argument('--root', default='auto')
    p.add_argument('--confounders', default='', help='JSON column spec (prefix/regex/columns) or feature_type')
    p.add_argument('--mi_permutations', type=int, default=50)
    p.add_argument('--spline_df', type=int, default=3)
    p.add_argument('--min_spots_frac', type=float, default=0.0, help='skip genes detected in fewer spots')
    p.add_argument('--gene_sets', default='', help='Enrichr library name or GMT path for GSEA prerank ("" = skip)')
    p.add_argument('--gsea_permutations', type=int, default=1000)
    p.add_argument('--ncpus', type=int, default=1)
    a = p.parse_args(argv)

    import anndata as ad
    import spatial_targets as st
    feats = ad.read_h5ad(a.features)
    sample = a.sample or str(feats.obs['sample'].iloc[0])
    meta = json.loads(feats.uns['feature_extractor'])
    sp = feats.copy()
    if a.otsu_filter == 'true' and 'in_tissue_otsu' in sp.obs:
        sp = sp[sp.obs['in_tissue_otsu'].astype(bool).to_numpy()].copy()
    emb, transform = fused_embedding(np.asarray(sp.X), meta, sp.obsm['spatial'], a.transform, a.n_pcs,
                                     a.spatial_weight, a.legacy_last_subhist)
    sp.obsm[FUSED_KEY] = emb
    trajectory(sp, a.n_neighbors, a.resolution)

    adata = ad.read_h5ad(a.adata)
    adata.obs_names_make_unique()
    adata = adata[sp.obs_names].copy()
    expr = st.expression_adata(adata, {'type': 'genes', 'exclude_mito_ribo': True, 'min_counts': 0,
                                       'min_gene_counts': 1})
    sp = sp[expr.obs_names].copy() if expr.n_obs != sp.n_obs else sp
    root = choose_root(sp, a.root, expr)
    sp.uns['iroot'] = root
    import scanpy as sc
    sc.tl.dpt(sp)
    pt = sp.obs['dpt_pseudotime'].to_numpy(float)
    finite = np.isfinite(pt)
    if not finite.all():
        print(f'{(~finite).sum()} spots unreachable from the root (disconnected); excluded')
        sp = sp[finite].copy()
        pt = pt[finite]
        expr = expr[sp.obs_names].copy()

    cov, mi = None, pd.DataFrame()
    if a.confounders:
        try:
            spec = json.loads(a.confounders)
        except json.JSONDecodeError:
            spec = {'feature_type': a.confounders}
        if 'feature_type' in spec:
            block = sio.gene_expression_view(adata[sp.obs_names], spec['feature_type'])
            abund = pd.DataFrame(sio.dense(block.X), index=sp.obs_names, columns=block.var_names)
        else:
            cols = st.select_columns(adata.obs.columns, spec)
            abund = adata.obs.loc[sp.obs_names, cols].apply(pd.to_numeric, errors='coerce').fillna(0)
        cov, mi = confounder_covariate(abund, pt, a.mi_permutations)
        mi.to_csv(f'{sample}.confounders.tsv', sep='\t', index=False)
        if cov is not None:
            sp.obs[COVARIATE] = cov

    X = sio.dense(expr.X)
    keep = (X > 0).mean(0) > max(a.min_spots_frac, 0) if a.min_spots_frac > 0 else X.sum(0) > 0
    genes = expr.var_names[keep]
    trends = fit_gene_trends(X[:, keep], pt, cov, genes, a.spline_df)
    rnk = ranking_metric(trends)
    trends['ranking_metric'] = rnk.reindex(trends['gene']).to_numpy()
    from statsmodels.stats.multitest import multipletests
    trends['fdr'] = multipletests(trends['p_value'], method='fdr_bh')[1]
    trends.sort_values('p_value').to_csv(f'{sample}.trajectory_genes.tsv', sep='\t', index=False)

    n_gsea = None
    if a.gene_sets:
        res = prerank(rnk, load_gene_sets(a.gene_sets), a.gsea_permutations, a.ncpus)
        res.insert(0, 'sample', sample)
        res.to_csv(f'{sample}.gsea_prerank.tsv', sep='\t', index=False)
        n_gsea = int((pd.to_numeric(res['FDR q-val'], errors='coerce') < 0.05).sum())

    out = ad.AnnData(obs=sp.obs[['sample', 'dpt_pseudotime', CLUSTER_KEY] + ([COVARIATE] if cov is not None else [])].copy())
    for k in ('spatial', 'X_umap', 'X_diffmap', FUSED_KEY):
        out.obsm[k] = np.asarray(sp.obsm[k])
    out.uns['iroot'] = int(sp.uns['iroot'])
    out.uns['paga_connectivities'] = sp.uns['paga']['connectivities'].toarray()
    summary = {'sample': sample, 'n_spots': int(sp.n_obs), 'root': a.root, 'root_spot': str(sp.obs_names[sp.uns['iroot']]),
               'transform': transform, 'n_clusters': int(sp.obs[CLUSTER_KEY].nunique()),
               'n_genes_tested': int(len(trends)), 'n_trajectory_genes_fdr05_r2_01':
                   int(((trends['fdr'] < 0.05) & (trends['r2'] > 0.1)).sum()),
               'confounders_significant': mi.loc[mi['significant'], 'column'].tolist() if len(mi) else [],
               'mi_cutoff': mi.attrs.get('cutoff') if len(mi) else None, 'n_gsea_terms_fdr05': n_gsea,
               'top_genes': trends.sort_values('p_value').head(15)[['gene', 'effect_size', 'r2', 'p_value']].to_dict('records')}
    out.uns['summary'] = json.dumps(summary, default=float)
    out.write_h5ad(f'{sample}.pseudotime.h5ad', compression='gzip')
    Ydf = pd.DataFrame(X[:, keep], index=sp.obs_names, columns=genes)
    pseudotime_figure(sp, trends, Ydf, f'{sample}.pseudotime.png', f'{sample}: LBP morphology pseudotime')
    with open(f'{sample}.summary.json', 'w') as f:
        json.dump(summary, f, indent=2, default=float)
    print(json.dumps({k: v for k, v in summary.items() if k != 'top_genes'}, default=float))


if __name__ == '__main__':
    main()
