#!/usr/bin/env python3
"""
Self-contained HTML report for the spatial workflows (``spatial`` and ``spatial_predict`` modes).

All result files of a run are discovered in ``--inputs`` (one flat directory or several) by
their suffixes:

==============================  ===============================================================
``*.spots_qc.png``              spot/patch placement on every image (feature extraction QC)
``*.summary.json`` + friends    training (``cv_group`` key), prediction (``mode``), pseudotime (``root``)
``*.cv_metrics.tsv`` …          cross-validation metrics, folds, OOF predictions (``.oof.h5ad``)
``*.metrics.tsv``/``.maps.png`` held-out evaluation / whole-slide prediction maps
``*.interpretation.json``       feature- and pixel-level interpretation figures
``*.pseudotime.png`` …          morphology pseudotime and trajectory genes
``enrichment_summary.json``     GSEA / ORA / REVIGO aggregation
==============================  ===============================================================
"""

from __future__ import annotations

import argparse
import datetime as dt
import glob
import html
import json
import os

import numpy as np
import pandas as pd
from jinja2 import Environment, FileSystemLoader

import report_style as rs

BIN = os.path.dirname(os.path.abspath(__file__))


# --- discovery --- #

class Results:
    def __init__(self, dirs: list[str]):
        self.files = {}
        for d in dirs:
            for f in glob.glob(os.path.join(d, '**', '*'), recursive=True):
                if os.path.isfile(f):
                    self.files.setdefault(os.path.basename(f), os.path.realpath(f))
        self.train, self.pred, self.pt = [], [], []
        for name, path in sorted(self.files.items()):
            if name.endswith('.summary.json'):
                try:
                    d = json.load(open(path))
                except json.JSONDecodeError:
                    continue
                d['_prefix'] = name[:-len('.summary.json')]
                if 'cv_group' in d:
                    self.train.append(d)
                elif 'mode' in d:
                    self.pred.append(d)
                elif 'root' in d:
                    self.pt.append(d)

    def get(self, name):
        return self.files.get(name)

    def glob(self, suffix):
        return sorted(p for n, p in self.files.items() if n.endswith(suffix))

    def tsv(self, name):
        p = self.get(name)
        return pd.read_csv(p, sep='\t') if p else None


# --- figures built from result tables --- #

def oof_maps_figure(oof_path: str, targets: list[str], max_samples: int = 2):
    import anndata as ad
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rs.apply_mpl_style()
    a = ad.read_h5ad(oof_path)
    samples = list(dict.fromkeys(a.obs['sample'].astype(str)))[:max_samples]
    targets = [t for t in targets if t in a.var_names][:3]
    if not targets:
        return None
    fig, axes = plt.subplots(len(samples) * len(targets), 2, figsize=(7, 3.1 * len(samples) * len(targets)), squeeze=False)
    k = 0
    for s in samples:
        sel = (a.obs['sample'].astype(str) == s).to_numpy()
        xy = a.obsm['spatial'][sel]
        for t in targets:
            j = list(a.var_names).index(t)
            obs = np.asarray(a.layers['observed'][sel, j]).ravel()
            pred = np.asarray(a.X[sel, j]).ravel()
            vmin, vmax = np.percentile(np.concatenate([obs, pred]), [1, 99])
            for ax, v, lab in ((axes[k, 0], obs, 'observed'), (axes[k, 1], pred, 'predicted (out-of-fold)')):
                sc = ax.scatter(xy[:, 0], xy[:, 1], c=v, s=9, cmap=rs.sequential_cmap(), vmin=vmin, vmax=vmax,
                                linewidths=0)
                ax.invert_yaxis()
                ax.set_aspect('equal')
                ax.axis('off')
                ax.set_title(f'{s} · {t} · {lab}', fontsize=8)
            fig.colorbar(sc, ax=axes[k].tolist(), fraction=0.03, pad=0.02)
            k += 1
    return rs.fig_to_data_uri(fig)


def oof_class_figure(oof_path: str, classes: list[str], cm: list[list[int]], max_samples: int = 2):
    import anndata as ad
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    rs.apply_mpl_style()
    a = ad.read_h5ad(oof_path)
    samples = list(dict.fromkeys(a.obs['sample'].astype(str)))[:max_samples]
    cmap = rs.categorical_cmap(len(classes))
    fig, axes = plt.subplots(1, 1 + 2 * len(samples), figsize=(4.2 * (1 + 2 * len(samples)), 4.2), squeeze=False)
    cmn = np.asarray(cm, float)
    cmn = cmn / np.maximum(cmn.sum(1, keepdims=True), 1)
    ax = axes[0, 0]
    ax.imshow(cmn, cmap=rs.sequential_cmap(), vmin=0, vmax=1)
    for i in range(len(classes)):
        for j in range(len(classes)):
            ax.text(j, i, f'{cmn[i, j]:.2f}', ha='center', va='center', fontsize=7,
                    color='white' if cmn[i, j] > 0.6 else rs.INK)
    ax.set_xticks(range(len(classes)), classes, rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(len(classes)), classes, fontsize=7)
    ax.set_xlabel('predicted')
    ax.set_ylabel('observed')
    ax.set_title('confusion matrix (row-normalised)')
    k = 1
    for s in samples:
        sel = (a.obs['sample'].astype(str) == s).to_numpy()
        xy = a.obsm['spatial'][sel]
        for col, lab in (('observed', 'observed'), ('predicted', 'predicted (OOF)')):
            codes = pd.Categorical(a.obs.loc[sel, col], categories=classes).codes
            ax = axes[0, k]
            ax.scatter(xy[:, 0], xy[:, 1], c=codes, cmap=cmap, vmin=-0.5, vmax=len(classes) - 0.5, s=9, linewidths=0)
            ax.invert_yaxis()
            ax.set_aspect('equal')
            ax.axis('off')
            ax.set_title(f'{s} · {lab}', fontsize=8)
            k += 1
    fig.legend(handles=[Patch(color=cmap(i), label=c) for i, c in enumerate(classes)], loc='lower center',
               ncol=min(len(classes), 8), fontsize=8)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return rs.fig_to_data_uri(fig)


# --- sections --- #

def model_label(d):
    m = d.get('model') or {}
    extra = ', '.join(f'{k}={v}' for k, v in m.items() if k != 'name')
    return f'{m.get("name", "?")}' + (f' ({extra})' if extra else '')


def overview_section(R: Results, sheet: pd.DataFrame | None, params: dict) -> dict:
    tiles = []
    if sheet is not None:
        roles = sheet['role'].value_counts().to_dict() if 'role' in sheet else {}
        tiles.append(rs.stat_tile('Samples', len(sheet), ', '.join(f'{v} {k}' for k, v in roles.items())))
    reg = [d for d in R.train if d['kind'] == 'regression']
    cls = [d for d in R.train if d['kind'] == 'classification']
    if reg:
        best = max(reg, key=lambda d: d.get('median_r2', -np.inf))
        tiles.append(rs.stat_tile('Best median CV R²', best['median_r2'],
                                  f'{best["target_set"]} · {model_label(best)}', rs.r2_status(best['median_r2'])))
        tiles.append(rs.stat_tile('Targets with CV R² > 0.1', best.get('n_targets_r2_gt_0.1', '–'),
                                  f'of {best.get("n_targets")} in {best["target_set"]}'))
    if cls:
        best = max(cls, key=lambda d: d.get('macro_f1', -1))
        tiles.append(rs.stat_tile('Best CV macro F1', best['macro_f1'], f'{best["target_set"]} · {model_label(best)}'))
    test = [d for d in R.pred if d['mode'] == 'spots' and 'median_r2' in d]
    if test:
        tiles.append(rs.stat_tile('Held-out median R²', float(np.median([d['median_r2'] for d in test])),
                                  f'{len(test)} sample × model evaluations', rs.r2_status(np.median([d['median_r2'] for d in test]))))
    maps = [d for d in R.pred if d['mode'] == 'image']
    if maps:
        tiles.append(rs.stat_tile('Whole-slide maps', len(maps), f'{sum(d["n_tissue_patches"] for d in maps):,} tissue patches'))
    if R.pt:
        tiles.append(rs.stat_tile('Pseudotime samples', len(R.pt),
                                  f'median {int(np.median([d["n_trajectory_genes_fdr05_r2_01"] for d in R.pt]))} trajectory genes'))
    ex = sorted({d.get('extractor') for d in R.train})
    if ex:
        tiles.append(rs.stat_tile('Feature extractor', ', '.join(ex), f'{R.train[0].get("n_features")} features · '
                                                                      f'{R.train[0].get("transform")}'))
    body = f'<div class="tiles">{"".join(tiles)}</div>'
    if sheet is not None:
        cols = [c for c in ('sample', 'role', 'group', 'image', 'adata', 'mpp') if c in sheet and sheet[c].astype(str).str.len().any()]
        show = sheet[cols].copy()
        for c in ('image', 'adata'):
            if c in show:
                show[c] = show[c].map(lambda p: os.path.basename(str(p)) if p else '')
        body += '<h3>Samplesheet</h3>' + rs.df_table(show, table_id='samplesheet')
    return {'id': 'overview', 'title': 'Overview', 'html': body,
            'lead': 'Key results of this run. Tiles show the best model by cross-validated performance; '
                    'details, per-target metrics and figures are in the sections below.'}


def qc_section(R: Results, max_images: int) -> dict | None:
    pngs = R.glob('.spots_qc.png')
    if not pngs:
        return None
    figs = ''.join(rs.img_tag(p, os.path.basename(p).replace('.spots_qc.png', '')) for p in pngs[:max_images])
    return {'id': 'qc', 'title': 'Feature extraction QC',
            'lead': 'Patches used for feature extraction (green) and spots excluded by the tissue filters (red). '
                    'Misplaced patches indicate a wrong image orientation (<code>image_transform</code>) or scale '
                    '(<code>image_scale</code>).',
            'html': f'<div class="gallery">{figs}</div>'}


def training_section(R: Results) -> dict | None:
    if not R.train:
        return None
    rows = []
    for d in R.train:
        r = {'target set': d['target_set'], 'type': d['target_type'], 'dataset': d['dataset'], 'model': model_label(d),
             'transform': d['transform'], 'spots': d['n_spots'], 'samples': d['n_samples'], 'CV': f'{d["cv_group"]} ×{d["n_folds"]}'}
        if d['kind'] == 'regression':
            r.update({'targets': d['n_targets'], 'median R²': d['median_r2'], 'mean R²': d['mean_r2'],
                      'median Pearson r': d['median_pearson'], 'targets R²>0.1': d['n_targets_r2_gt_0.1']})
        else:
            r.update({'targets': len(d.get('classes', [])), 'macro F1': d['macro_f1'],
                      'balanced acc.': d['balanced_accuracy']})
        rows.append(r)
    comp = pd.DataFrame(rows)
    body = ('<h3>Model comparison</h3>'
            '<p class="muted small">Cross-validation is grouped (no slide contributes spots to both training and '
            'validation folds). Click column headers to sort.</p>' + rs.df_table(comp, table_id='models'))
    reg = [d for d in R.train if d['kind'] == 'regression']
    if len(reg) > 1:
        reg = sorted(reg, key=lambda d: -d['median_r2'])
        body += rs.svg_hbar([f'{d["target_set"]}/{d["dataset"]} · {model_label(d)}' for d in reg],
                            [d['median_r2'] for d in reg], title='Median cross-validated R² per model', label_width=260)

    for d in sorted(R.train, key=lambda d: (d['target_set'], d['dataset'], -d.get('median_r2', d.get('macro_f1', 0)))):
        p = d['_prefix']
        inner = []
        metrics = R.tsv(f'{p}.cv_metrics.tsv')
        if d['kind'] == 'regression' and metrics is not None:
            tiles = (rs.stat_tile('median R²', d['median_r2'], 'out-of-fold', rs.r2_status(d['median_r2'])) +
                     rs.stat_tile('median Pearson r', d['median_pearson'], '') +
                     rs.stat_tile('targets R² > 0.1', d['n_targets_r2_gt_0.1'], f'of {d["n_targets"]}') +
                     rs.stat_tile('spots / samples', f'{d["n_spots"]:,} / {d["n_samples"]}', d['cv_group']))
            inner.append(f'<div class="tiles">{tiles}</div>')
            m = metrics.sort_values('r2', ascending=False)
            inner.append('<div class="grid2"><div>' +
                         rs.svg_hbar(m['target'], m['r2'], title='Out-of-fold R² (top 30 targets)', max_bars=30) +
                         '</div><div>' + rs.df_table(m, table_id=f'm_{abs(hash(p)) % 10 ** 8}') + '</div></div>')
            oof = R.get(f'{p}.oof.h5ad')
            if oof:
                uri = oof_maps_figure(oof, m['target'].head(3).tolist())
                if uri:
                    inner.append('<h4>Observed vs out-of-fold predicted (best targets)</h4>' + rs.img_tag(uri))
        elif metrics is not None:
            tiles = (rs.stat_tile('macro F1', d['macro_f1'], 'out-of-fold') +
                     rs.stat_tile('balanced accuracy', d['balanced_accuracy'], '') +
                     rs.stat_tile('accuracy', d['accuracy'], ''))
            inner.append(f'<div class="tiles">{tiles}</div>')
            inner.append('<div class="grid2"><div>' + rs.svg_hbar(metrics['class'], metrics['f1'], title='F1 per class',
                                                                  vmin=0, vmax=1) +
                         '</div><div>' + rs.df_table(metrics) + '</div></div>')
            oof = R.get(f'{p}.oof.h5ad')
            if oof:
                inner.append(rs.img_tag(oof_class_figure(oof, d['classes'], d['confusion_matrix'])))
        folds = R.tsv(f'{p}.cv_folds.tsv')
        if folds is not None:
            inner.append('<h4>Folds</h4>' + rs.df_table(folds, searchable=False))
        ps = R.tsv(f'{p}.cv_metrics_per_sample.tsv')
        if ps is not None and len(ps):
            agg = ps.groupby('sample')[['r2', 'pearson_r']].median().reset_index().rename(
                columns={'r2': 'median R²', 'pearson_r': 'median Pearson r'})
            inner.append('<h4>Per held-out sample</h4>' + rs.df_table(agg, searchable=False))
        score = f'median R² {d["median_r2"]:.3f}' if d['kind'] == 'regression' else f'macro F1 {d["macro_f1"]:.3f}'
        body += (f'<details class="card"><summary>{html.escape(d["target_set"])} · {html.escape(d["dataset"])} · '
                 f'{html.escape(model_label(d))}<span class="chip">{score}</span></summary>{"".join(inner)}</details>')
    return {'id': 'supervised', 'title': 'Supervised image → expression models', 'html': body,
            'lead': 'Models predicting spot-level targets (genes, abundances or classes) from image features of each '
                    'spot. Metrics are computed on out-of-fold predictions.'}


def test_section(R: Results) -> dict | None:
    test = [d for d in R.pred if d['mode'] == 'spots']
    if not test:
        return None
    rows = []
    for d in test:
        r = {'sample': d['sample'], 'target set': d['target_set'], 'dataset': d['dataset'],
             'model': d['model'].split('__', 1)[-1], 'spots': d['n_spots']}
        for k, lab in (('median_r2', 'median R²'), ('median_pearson', 'median Pearson r'),
                       ('n_targets_r2_gt_0.1', 'targets R²>0.1'), ('macro_f1', 'macro F1'),
                       ('balanced_accuracy', 'balanced acc.')):
            if k in d:
                r[lab] = d[k]
        rows.append(r)
    body = rs.df_table(pd.DataFrame(rows), table_id='heldout')
    for d in test:
        m = R.tsv(f'{d["_prefix"]}.metrics.tsv')
        if m is None:
            continue
        if 'r2' in m:
            m = m.sort_values('r2', ascending=False)
            chart = rs.svg_hbar(m['target'], m['r2'], title='R² on the held-out sample (top 30)')
        else:
            chart = rs.svg_hbar(m['class'], m['f1'], title='F1 per class', vmin=0, vmax=1)
        body += (f'<details class="card"><summary>{html.escape(d["sample"])} · {html.escape(d["model"].split("__", 1)[-1])}'
                 f'</summary><div class="grid2"><div>{chart}</div><div>{rs.df_table(m)}</div></div></details>')
    return {'id': 'heldout', 'title': 'Held-out samples', 'html': body,
            'lead': 'Final models (trained on all training samples) applied to the samples with '
                    '<code>role = test</code>; observed targets are computed exactly as for training.'}


def maps_section(R: Results, max_images: int) -> dict | None:
    maps = [d for d in R.pred if d['mode'] == 'image']
    if not maps:
        return None
    body = ''
    rows = []
    for d in maps:
        rv = d.get('reference_validation') or {}
        rows.append({'sample': d['sample'], 'model': d['model'].split('__', 1)[-1], 'grid': '×'.join(map(str, d['grid_shape'])),
                     'patch px': d['patchsize_px'], 'resize': d['resize_factor'], 'tissue patches': d['n_tissue_patches'],
                     'reference target': rv.get('target', ''), 'reference Pearson r': rv.get('pearson_r'),
                     'reference Spearman r': rv.get('spearman_r')})
    body += rs.df_table(pd.DataFrame(rows), table_id='maps')
    figs = ''.join(rs.img_tag(R.get(f'{d["_prefix"]}.maps.png') or '', f'{d["sample"]} · {d["model"].split("__", 1)[-1]}')
                   for d in maps[:max_images])
    body += f'<div class="gallery wide">{figs}</div>'
    return {'id': 'maps', 'title': 'Whole-slide image → expression maps', 'html': body,
            'lead': 'Images tiled into patches of the training size (after resolution matching when the microns per '
                    'pixel are known) and translated into predicted target maps. Background patches are masked '
                    '(saturation/Otsu tissue mask). With a reference stain image, the predicted map is correlated '
                    'with the per-patch stain proportion.'}


def interpretation_section(R: Results) -> dict | None:
    items = R.glob('.interpretation.json')
    if not items:
        return None
    body = ('<div class="note">How to read: <b>codes ↑ / ↓ target</b> colour the pixels whose LBP code (channel, radius, '
            'bin) is among the most positively / negatively weighted features. <b>Pixel attribution</b> distributes each '
            'feature\'s linear contribution to this spot\'s prediction (relative to the training mean) over the pixels '
            'carrying its code (red raises, blue lowers the prediction). <b>Occlusion</b> shows the prediction drop when '
            'a patch region is greyed out (works for any model and extractor).</div>')
    for p in items:
        d = json.load(open(p))
        inner = []
        if d.get('importance_summary_png'):
            inner.append('<h4>Which radii, channels and patterns matter</h4>' +
                         rs.img_tag(R.get(os.path.basename(d['importance_summary_png'])) or ''))
        top = R.tsv(f'{d["model"]}.top_features.tsv')
        if top is not None:
            cols = [c for c in ('target', 'feature', 'channel_name', 'radius', 'bin', 'pattern', 'importance') if c in top]
            inner.append('<h4>Top features per target</h4>' + rs.df_table(top[cols]))
        if d['targets']:
            tabs = ''.join(f'<button class="{"on" if i == 0 else ""}" onclick="tab(this,\'{d["model"]}\',\'{i}\')">'
                           f'{html.escape(t["target"])}</button>' for i, t in enumerate(d['targets']))
            panes = ''.join(f'<div class="tabpane {"on" if i == 0 else ""}" data-tabgroup="{d["model"]}" data-tab="{i}">'
                            f'{rs.img_tag(R.get(os.path.basename(t["png"])) or "")}</div>' for i, t in enumerate(d['targets']))
            inner.append(f'<h4>Pixel-level explanations</h4><div class="tabs">{tabs}</div>{panes}')
        body += (f'<details class="card" open><summary>{html.escape(d["model"])}'
                 f'<span class="chip">{html.escape(d["importance_method"])}</span></summary>{"".join(inner)}</details>')
    return {'id': 'interpretation', 'title': 'Interpretation: which textures predict expression', 'html': body,
            'lead': 'Feature importances of the final models mapped back to LBP channels, radii and pattern types, and '
                    'raw LBP code maps of the most extreme spots recomputed to highlight the predictive pixels.'}


def pseudotime_section(R: Results, max_images: int) -> dict | None:
    if not R.pt:
        return None
    rows = [{'sample': d['sample'], 'spots': d['n_spots'], 'clusters': d['n_clusters'], 'root': d['root'],
             'genes tested': d['n_genes_tested'], 'trajectory genes': d['n_trajectory_genes_fdr05_r2_01'],
             'confounders': ', '.join(d.get('confounders_significant') or [])[:80],
             'GSEA terms FDR<0.05': d.get('n_gsea_terms_fdr05')} for d in R.pt]
    body = rs.df_table(pd.DataFrame(rows), table_id='pt')
    body += rs.svg_hbar([d['sample'] for d in R.pt], [d['n_trajectory_genes_fdr05_r2_01'] for d in R.pt],
                        title='Trajectory genes per sample (FDR < 0.05, adj. R² > 0.1)', digits=0)
    for d in R.pt[:max_images]:
        top = pd.DataFrame(d.get('top_genes') or [])
        body += (f'<details class="card"><summary>{html.escape(d["sample"])}<span class="chip">'
                 f'{d["n_trajectory_genes_fdr05_r2_01"]} trajectory genes</span></summary>'
                 f'{rs.img_tag(R.get(d["_prefix"] + ".pseudotime.png") or "")}'
                 f'<h4>Top genes</h4>{rs.df_table(top, searchable=False)}</details>')
    return {'id': 'pseudotime', 'title': 'Morphology pseudotime', 'html': body,
            'lead': 'Unsupervised trajectories through tissue morphology: image features fused with spot coordinates, '
                    'kNN graph, Leiden, PAGA and diffusion pseudotime. Genes (mitochondrial and ribosomal genes '
                    'excluded) are tested for spline trends along pseudotime, adjusted for confounders.'}


def enrichment_section(R: Results) -> dict | None:
    p = R.get('enrichment_summary.json')
    if not p:
        return None
    d = json.load(open(p))
    tiles = (rs.stat_tile('Samples', d['n_samples'], '') + rs.stat_tile('Genes tested', d['n_genes_tested'], 'ORA background') +
             rs.stat_tile('Trajectory genes', d['n_trajectory_genes'], 'in at least one sample'))
    body = f'<div class="tiles">{tiles}</div>'
    rec = pd.DataFrame(d.get('top_recurrent_genes') or [])
    if len(rec):
        body += '<div class="grid2"><div>' + rs.svg_hbar(rec['gene'], rec['n_samples'], title='Most recurrent trajectory genes (samples)', digits=0) + \
                '</div><div>' + rs.df_table(rec, searchable=False) + '</div></div>'
    for direction in ('up', 'down'):
        top = pd.DataFrame(d.get(f'gsea_{direction}_top') or [])
        if len(top):
            body += f'<h3>GSEA: terms {"increasing" if direction == "up" else "decreasing"} along pseudotime</h3>' + \
                    rs.svg_hbar(top['Term'], top['n_samples'], title='samples with FDR q < 0.05', digits=0, label_width=300)
    for name, lib in d.get('libraries', {}).items():
        if 'error' in lib:
            body += f'<div class="note warn">ORA {html.escape(name)} skipped: {html.escape(lib["error"])}</div>'
            continue
        inner = [f'<p class="muted small">{lib["n_terms_significant"]} significant of {lib["n_terms_tested"]} tested terms.</p>']
        top = pd.DataFrame(lib.get('top_terms') or [])
        if len(top):
            inner.append(rs.svg_hbar(top['Term'], top['n_samples'], title='Most frequent significant terms (samples)',
                                     digits=0, label_width=300) + rs.df_table(top, searchable=False))
        if 'top_terms_revigo' in lib:
            rv = pd.DataFrame(lib['top_terms_revigo'])
            inner.append(f'<h4>After REVIGO redundancy reduction ({html.escape(lib["revigo_method"])}): '
                         f'{lib["n_terms_after_revigo"]} representative terms</h4>')
            if len(rv):
                inner.append(rs.svg_hbar(rv['Term'], rv['n_samples'], digits=0, label_width=300, title='Representative terms (samples)'))
        body += f'<details class="card" open><summary>ORA · {html.escape(name)}</summary>{"".join(inner)}</details>'
    return {'id': 'enrichment', 'title': 'Pathway enrichment along pseudotime', 'html': body,
            'lead': 'Per-sample trajectory genes (BH FDR < 0.05 and adjusted R² > 0.1) tested for over-representation '
                    'against all tested genes; GO terms are reduced to representatives (REVIGO or offline gene-overlap '
                    'reduction).'}


def methods_section(params: dict, R: Results) -> dict:
    ex = {d.get('extractor') for d in R.train} or {'(see parameters)'}
    text = (f'<p>Image features were extracted with <b>{html.escape(", ".join(sorted(map(str, ex))))}</b> from patches '
            'centred on every spot (patch size = spot diameter unless set otherwise). LBP histograms were Hellinger '
            '(per sub-histogram L1 + square root) or CLR transformed. Supervised models were evaluated with grouped '
            'k-fold cross-validation (groups = slides, patients or spatial blocks) and refitted on all spots. '
            'Pseudotime used PCA of the transformed features fused with scaled coordinates, a kNN graph, Leiden, PAGA, '
            'diffusion maps and DPT; gene trends were tested with cubic B-spline OLS models (F-test), ranked by '
            '−log10(p)·sign(effect) for prerank GSEA, and trajectory genes were tested for over-representation.</p>')
    return {'id': 'methods', 'title': 'Methods & parameters', 'lead': '',
            'html': text + f'<details class="card"><summary>Run parameters</summary><pre>{html.escape(json.dumps(params, indent=2, default=str))}</pre></details>'}


def build(inputs: list[str], params: dict, samplesheet: str | None, title: str, max_images: int = 60) -> str:
    R = Results(inputs)
    sheet = None
    if samplesheet and os.path.exists(samplesheet):
        sep = '\t' if samplesheet.endswith(('.tsv', '.txt')) else ','
        sheet = pd.read_csv(samplesheet, sep=sep, dtype=str).fillna('')
    sections = [s for s in (overview_section(R, sheet, params), qc_section(R, max_images), training_section(R),
                            test_section(R), maps_section(R, max_images), interpretation_section(R),
                            pseudotime_section(R, max_images), enrichment_section(R), methods_section(params, R)) if s]
    env = Environment(loader=FileSystemLoader(BIN), autoescape=False)
    chips = [f'{len(R.train)} trained models', f'{len(R.pred)} predictions', f'{len(R.pt)} pseudotime analyses']
    return env.get_template('report_base.html.jinja').render(
        title=title, subtitle='spatial analysis report', description=params.get('description', 'Image-to-expression '
        'translation, interpretation and morphology trajectories from H&E images.'), chips=chips,
        nav=[{'id': s['id'], 'title': s['title'], 'level': 1} for s in sections], sections=sections,
        css=rs.CSS, js=rs.JS, generated=dt.datetime.now().strftime('%Y-%m-%d %H:%M'), version=params.get('version', ''))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--inputs', nargs='+', default=['.'])
    p.add_argument('--params', default='{}', help='JSON string or file with run parameters')
    p.add_argument('--samplesheet', default='')
    p.add_argument('--title', default='Spatial analysis report')
    p.add_argument('--max_images', type=int, default=60)
    p.add_argument('--out', default='spatial_report.html')
    a = p.parse_args(argv)
    params = json.load(open(a.params)) if os.path.exists(a.params) else json.loads(a.params)
    with open(a.out, 'w') as f:
        f.write(build(a.inputs, params, a.samplesheet, a.title, a.max_images))
    print(f'wrote {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB)')


if __name__ == '__main__':
    main()
