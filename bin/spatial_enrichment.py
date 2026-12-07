#!/usr/bin/env python3
"""
Aggregate per-sample pseudotime results: trajectory genes, over-representation analysis (ORA)
and REVIGO-style redundancy reduction of GO terms.

1. Joint prerank GSEA table; terms with FDR q < 0.05 counted over samples, split by NES sign.
2. BH correction of the spline p-values within each sample; *trajectory genes* (foreground) =
   FDR < ``--fdr`` (0.05) and adjusted R2 > ``--r2`` (0.10); background = all genes tested.
3. ORA per sample (>= ``--min_genes`` foreground genes) for every gene-set library in
   ``--libraries`` (JSON list). A library has a ``source`` (Enrichr name -> downloaded once, or a
   local GMT/Enrichr text file) and filters, e.g. GO:
   ``{"name": "GO_BP", "source": "GO_Biological_Process_2023", "min_size": 10, "max_size": 200,
   "padj": 0.05, "revigo": true}`` and MSigDB Hallmark:
   ``{"name": "Hallmark", "source": "MSigDB_Hallmark_2020", "padj": 0.01, "min_overlap_frac": 0.5}``.
   ORA is run locally (hypergeometric test, ``gseapy.enrich``) with the tested genes as background.
4. Term frequency = number of samples in which a term passes the filters (bar plots).
5. REVIGO (libraries with ``revigo: true``, GO ids in the term names):
   ``revigo_input_<lib>.tsv`` (GO id + median adjusted P over samples for the ``--revigo_n_terms``
   most frequent terms) is always written, then ``--revigo``:

   * ``local``  (default, offline) - greedy redundancy reduction by gene-set similarity: terms are
     visited from most to least frequent (then lowest median P) and kept unless their genes overlap
     a kept term by more than ``--revigo_similarity`` (overlap coefficient). An approximation of
     REVIGO's semantic-similarity clustering that needs no internet.
   * ``online`` - submit the input to the REVIGO web service (http://revigo.irb.hr; sends the GO ids
     and P values) and keep its representative terms.
   * ``table``  - use a REVIGO "Table" export given with ``--revigo_table``.
   * ``none``   - only write the REVIGO input.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import time

import numpy as np
import pandas as pd

GO_RE = re.compile(r'(GO:\d+)')


# --- loading --- #

def load_tables(paths: list[str], suffix: str) -> pd.DataFrame:
    frames = []
    for pth in paths:
        df = pd.read_csv(pth, sep='\t')
        if 'sample' not in df:
            df.insert(0, 'sample', os.path.basename(pth)[: -len(suffix)])
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def bh_per_sample(df: pd.DataFrame) -> pd.DataFrame:
    from statsmodels.stats.multitest import multipletests
    df = df.copy()
    df['fdr_bh'] = df.groupby('sample')['p_value'].transform(lambda p: multipletests(p, method='fdr_bh')[1])
    return df


# --- ORA --- #

def ora(foreground: dict[str, list[str]], background: list[str], gene_sets: dict, min_genes=5) -> pd.DataFrame:
    import gseapy as gp
    rows = []
    bg = set(background)
    sets = {k: [g for g in v if g in bg] for k, v in gene_sets.items()}
    sets = {k: v for k, v in sets.items() if v}
    for s, genes in foreground.items():
        if len(genes) < min_genes:
            print(f'{s}: {len(genes)} foreground genes < {min_genes}; ORA skipped')
            continue
        enr = gp.enrich(gene_list=list(genes), gene_sets=sets, background=list(background), outdir=None, verbose=False)
        if enr.res2d is not None and not enr.res2d.empty:
            rows.append(enr.res2d.assign(sample=s))
    if not rows:
        return pd.DataFrame(columns=['Term', 'Overlap', 'P-value', 'Adjusted P-value', 'Genes', 'sample'])
    df = pd.concat(rows, ignore_index=True)
    ov = df['Overlap'].astype(str).str.split('/', expand=True).astype(float)
    df['overlap_frac'] = ov[0] / ov[1]
    df['term_size'] = df['Term'].map({k: len(v) for k, v in gene_sets.items()})
    return df


def filter_terms(df: pd.DataFrame, lib: dict) -> pd.DataFrame:
    keep = df['Adjusted P-value'] < float(lib.get('padj', 0.05))
    if lib.get('min_overlap_frac'):
        keep &= df['overlap_frac'] > float(lib['min_overlap_frac'])
    if lib.get('min_size') or lib.get('max_size'):
        keep &= df['term_size'].between(int(lib.get('min_size', 0)), int(lib.get('max_size', 10 ** 9)))
    return df[keep]


def term_frequency(df: pd.DataFrame, n: int | None = None) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame(columns=['Term', 'n_samples', 'median_padj'])
    g = df.groupby('Term')
    out = pd.DataFrame({'n_samples': g['sample'].nunique(), 'median_padj': g['Adjusted P-value'].median()})
    out = out.sort_values(['n_samples', 'median_padj'], ascending=[False, True]).reset_index()
    return out.head(n) if n else out


# --- REVIGO --- #

def revigo_input(filtered: pd.DataFrame, n_terms: int) -> pd.DataFrame:
    df = filtered.assign(GO_ID=filtered['Term'].str.extract(GO_RE, expand=False)).dropna(subset=['GO_ID'])
    if df.empty:
        return pd.DataFrame(columns=['GO_ID', 'median_padj'])
    top = df.groupby('GO_ID')['sample'].nunique().nlargest(n_terms).index
    med = df.groupby('GO_ID')['Adjusted P-value'].median()
    return med[med.index.isin(top)].rename('median_padj').reset_index()


def revigo_local(freq: pd.DataFrame, gene_sets: dict, similarity: float = 0.5) -> pd.DataFrame:
    """Greedy redundancy reduction by gene overlap; adds ``representative`` (the kept term that absorbs it)."""
    kept, rep = [], {}
    sets = {t: set(gene_sets.get(t, [])) for t in freq['Term']}
    for t in freq['Term']:
        g = sets[t]
        best, best_sim = None, 0.0
        for k in kept:
            denom = min(len(g), len(sets[k])) or 1
            sim = len(g & sets[k]) / denom
            if sim > best_sim:
                best, best_sim = k, sim
        if best is not None and best_sim > similarity:
            rep[t] = best
        else:
            kept.append(t)
            rep[t] = ''
    out = freq.copy()
    out['representative'] = out['Term'].map(rep)
    return out


def revigo_online(inp: pd.DataFrame, cutoff: float = 0.7, species: str = '9606', timeout: int = 600) -> pd.DataFrame:
    """Submit GO ids + P values to the REVIGO REST service; returns its table (Representative column)."""
    import io

    import requests
    base = 'http://revigo.irb.hr'
    data = {'cutoff': str(cutoff), 'valueType': 'pvalue', 'speciesTaxon': species, 'measure': 'SIMREL',
            'goList': '\n'.join(f'{r.GO_ID}\t{r.median_padj}' for r in inp.itertuples())}
    job = requests.post(f'{base}/StartJob', data=data, timeout=60).json()['jobid']
    t0 = time.time()
    while requests.get(f'{base}/QueryJob', params={'jobid': job, 'type': 'jstatus'}, timeout=60).json().get('running', 0):
        if time.time() - t0 > timeout:
            raise TimeoutError('REVIGO job did not finish in time')
        time.sleep(2)
    tables = []
    for ns in (1, 2, 3):  # BP, CC, MF
        txt = requests.get(f'{base}/QueryJob', params={'jobid': job, 'namespace': ns, 'type': 'Table'}, timeout=60).text
        if txt.strip():
            tables.append(pd.read_csv(io.StringIO(txt), sep='\t'))
    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()


def representatives_from_revigo_table(rv: pd.DataFrame) -> set[str]:
    rep_col = next((c for c in rv.columns if c.lower().strip() == 'representative'), None)
    id_col = next((c for c in rv.columns if c.lower().strip() in ('termid', 'term id', 'term_id')), None)
    sel = rv[rv[rep_col].isna() | (rv[rep_col].astype(str).isin(['', 'null', 'nan']))] if rep_col else rv
    return set(sel[id_col].astype(str)) if id_col else set()


# --- plots --- #

def barplot(freq: pd.DataFrame, title: str, out_png: str, n: int = 20):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    import report_style as rs
    rs.apply_mpl_style()
    f = freq.head(n)
    if f.empty:
        return None
    fig, ax = plt.subplots(figsize=(10, 0.35 * len(f) + 1.5))
    labels = [t if len(t) < 70 else t[:67] + '...' for t in f['Term']]
    ax.barh(labels[::-1], f['n_samples'].to_numpy()[::-1], color=rs.CATEGORICAL[0], height=0.6)
    ax.set_xlabel('samples with significant enrichment')
    ax.set_title(title, fontsize=10)
    ax.tick_params(axis='y', labelsize=8)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    return out_png


# --- main --- #

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--trajectory_genes', nargs='+', required=True, help='<sample>.trajectory_genes.tsv files')
    p.add_argument('--gsea', nargs='*', default=[], help='<sample>.gsea_prerank.tsv files')
    p.add_argument('--libraries', default='[]', help='JSON list of gene-set libraries for ORA')
    p.add_argument('--fdr', type=float, default=0.05)
    p.add_argument('--r2', type=float, default=0.10)
    p.add_argument('--min_genes', type=int, default=5)
    p.add_argument('--revigo', default='local', choices=['local', 'online', 'table', 'none'])
    p.add_argument('--revigo_table', default='')
    p.add_argument('--revigo_n_terms', type=int, default=1500)
    p.add_argument('--revigo_similarity', type=float, default=0.5)
    p.add_argument('--outdir', default='.')
    a = p.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    o = lambda n: os.path.join(a.outdir, n)  # noqa: E731
    summary = {'libraries': {}}

    paths = sorted(x for pat in a.trajectory_genes for x in glob.glob(pat)) or a.trajectory_genes
    bs = bh_per_sample(load_tables(paths, '.trajectory_genes.tsv'))
    bs.to_csv(o('trajectory_genes_joint.tsv'), sep='\t', index=False)
    sig = bs[(bs['fdr_bh'] < a.fdr) & (bs['r2'] > a.r2)]
    recur = sig.groupby('gene').agg(n_samples=('sample', 'nunique'), mean_r2=('r2', 'mean'),
                                    n_up=('effect_size', lambda e: int((e > 0).sum())),
                                    n_down=('effect_size', lambda e: int((e < 0).sum())))
    recur.sort_values(['n_samples', 'mean_r2'], ascending=False).to_csv(o('trajectory_genes_recurrent.tsv'), sep='\t')
    foreground = sig.groupby('sample')['gene'].apply(list).to_dict()
    background = bs['gene'].unique().tolist()
    summary.update({'n_samples': int(bs['sample'].nunique()), 'n_genes_tested': len(background),
                    'n_trajectory_genes': int(sig['gene'].nunique()),
                    'trajectory_genes_per_sample': {k: len(v) for k, v in foreground.items()},
                    'top_recurrent_genes': recur.sort_values(['n_samples', 'mean_r2'], ascending=False)
                        .head(20).reset_index().to_dict('records')})
    print(f'{summary["n_trajectory_genes"]} trajectory genes; background {len(background)}')

    if a.gsea:
        gpaths = sorted(x for pat in a.gsea for x in glob.glob(pat)) or a.gsea
        g = load_tables(gpaths, '.gsea_prerank.tsv')
        g.to_csv(o('gsea_prerank_joint.tsv'), sep='\t', index=False)
        q = pd.to_numeric(g['FDR q-val'], errors='coerce')
        nes = pd.to_numeric(g['NES'], errors='coerce')
        for name, part in (('up', g[(q < 0.05) & (nes > 0)]), ('down', g[(q < 0.05) & (nes < 0)])):
            counts = part.groupby('Term')['sample'].nunique().sort_values(ascending=False).rename('n_samples')
            counts.to_csv(o(f'gsea_{name}_term_counts.tsv'), sep='\t')
            summary[f'gsea_{name}_top'] = counts.head(15).reset_index().to_dict('records')

    import spatial_pseudotime as spt
    for lib in json.loads(a.libraries):
        name = lib.get('name') or os.path.basename(str(lib['source']))
        try:
            gene_sets = spt.load_gene_sets(lib['source'])
        except Exception as e:  # e.g. no internet for an Enrichr library name
            print(f'WARNING: could not load gene sets {lib["source"]!r}: {e}')
            summary['libraries'][name] = {'error': str(e)}
            continue
        res = ora(foreground, background, gene_sets, a.min_genes)
        res.to_csv(o(f'ora_{name}_joint.tsv'), sep='\t', index=False)
        filt = filter_terms(res, lib)
        filt.to_csv(o(f'ora_{name}_filtered.tsv'), sep='\t', index=False)
        freq = term_frequency(filt)
        freq.to_csv(o(f'ora_{name}_term_frequency.tsv'), sep='\t', index=False)
        lib_sum = {'n_terms_tested': int(res['Term'].nunique()) if len(res) else 0,
                   'n_terms_significant': int(freq.shape[0]),
                   'top_terms': freq.head(20).to_dict('records'),
                   'barplot': barplot(freq, f'ORA {name}: most frequent terms', o(f'ora_{name}_term_frequency.png'))}

        if lib.get('revigo'):
            inp = revigo_input(filt, a.revigo_n_terms)
            inp.to_csv(o(f'revigo_input_{name}.tsv'), sep='\t', index=False, header=False)
            reps = None
            method = a.revigo
            try:
                if method == 'local':
                    red = revigo_local(freq, gene_sets, a.revigo_similarity)
                    red.to_csv(o(f'revigo_local_{name}.tsv'), sep='\t', index=False)
                    reps = set(red.loc[red['representative'] == '', 'Term'])
                elif method in ('online', 'table') and not inp.empty:
                    rv = revigo_online(inp) if method == 'online' else pd.read_csv(a.revigo_table, sep='\t')
                    rv.to_csv(o(f'revigo_table_{name}.tsv'), sep='\t', index=False)
                    ids = representatives_from_revigo_table(rv)
                    reps = set(freq.loc[freq['Term'].str.extract(GO_RE, expand=False).isin(ids), 'Term'])
            except Exception as e:
                print(f'WARNING: REVIGO ({method}) failed: {e}; falling back to local reduction')
                red = revigo_local(freq, gene_sets, a.revigo_similarity)
                reps = set(red.loc[red['representative'] == '', 'Term'])
                method = 'local (fallback)'
            if reps is not None:
                rfreq = freq[freq['Term'].isin(reps)]
                rfreq.to_csv(o(f'ora_{name}_term_frequency_revigo.tsv'), sep='\t', index=False)
                lib_sum.update({'revigo_method': method, 'n_terms_after_revigo': int(len(rfreq)),
                                'top_terms_revigo': rfreq.head(20).to_dict('records'),
                                'barplot_revigo': barplot(rfreq, f'ORA {name}: representative terms ({method})',
                                                          o(f'ora_{name}_term_frequency_revigo.png'))})
        summary['libraries'][name] = lib_sum
    with open(o('enrichment_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2, default=float)


if __name__ == '__main__':
    main()
