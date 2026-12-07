#!/usr/bin/env python3
"""
Interpret an image-to-target model at the feature and at the pixel level.

1. **Feature level** - importance of every LBP feature (standardised effective coefficients of
   linear models, back-projected through PCA/scalers; impurity or permutation importance
   otherwise), summarised by channel, radius and pattern type.

2. **Pixel level** (LBP extractors) - for the spots with the highest (and lowest) target
   values the raw LBP *code maps* are recomputed (``fastlbp.run_patch_fastlbp(...,
   return_raw_features=True)``). Feature ``(channel, radius, bin)`` counts the pixels whose
   code in that channel/radius equals ``bin``, so

   * *highlights*: pixels carrying the globally most predictive codes are coloured
     (red: higher target, blue: lower target);
   * *attribution map* (linear models): the linear-SHAP contribution of every feature for this
     spot, ``w_f * (T(x)_f - E[T(x)_f])``, is split evenly over the pixels that carry its code.
     Summed over the patch it reproduces ``prediction - mean prediction`` up to the part of
     features with zero counts (patterns absent from the patch), which is reported separately.

3. **Occlusion** (any model, any extractor, also deep features) - the patch is divided into a
   grid, every cell is replaced by the patch mean colour and the drop in the prediction is
   mapped.

Outputs (prefix = model name): ``.feature_groups.tsv``, ``.top_features.tsv``,
``.interpretation_<target>.png``, ``.importance_summary.png``, ``.interpretation.json``.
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

POS_COLORS = np.array([[230, 25, 75], [245, 130, 48], [255, 225, 25]], dtype=float)     # red, orange, yellow
NEG_COLORS = np.array([[0, 130, 200], [70, 240, 240], [145, 30, 180]], dtype=float)     # blue, cyan, purple


# --- feature level --- #

def importance_matrix(bundle, X_train_t: np.ndarray):
    """``(imp, method, linear)``: per-target importances in transformed-feature space."""
    lw = sm.linear_weights(bundle['model'], X_train_t.shape[1])
    if lw is not None:
        W, _, _ = lw
        return W * X_train_t.std(axis=0)[None, :], 'standardised_coefficient', W
    imp, method = sm.feature_importance(bundle['model'], X_train_t, None, bundle['kind'])
    return imp, method, None


def group_importance(imp_row: np.ndarray, input_idx: np.ndarray, layout) -> pd.DataFrame:
    nch = 1 + max(sh.channel for sh in layout)
    det = pd.DataFrame(ll.feature_details(layout, fe.channel_names(nch))).set_index('feature').loc[input_idx].reset_index()
    det['importance'] = imp_row
    det['abs_importance'] = np.abs(imp_row)
    det['pattern_group'] = det['pattern'].str.split(' ').str[0].str.replace('(', '', regex=False)
    return det


def summary_figure(groups: dict[str, pd.DataFrame], out_png: str):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    import report_style as rs
    rs.apply_mpl_style()
    targets = list(groups)[:6]
    fig, axes = plt.subplots(len(targets), 3, figsize=(13, 2.4 * len(targets) + 0.4), squeeze=False)
    for row, t in zip(axes, targets):
        d = groups[t]
        tot = d['abs_importance'].sum() or 1
        for ax, col, title in zip(row, ('radius', 'channel_name', 'pattern_short'), ('radius', 'channel', 'LBP pattern')):
            agg = d.groupby(col)['abs_importance'].sum() / tot
            signed = d.groupby(col)['importance'].sum()
            if col == 'pattern_short':
                order = [p for p in ll.PATTERN_ORDER if p in agg.index]
            else:  # natural order (radius ascending, channels R, G, B)
                order = list(dict.fromkeys(d.sort_values('feature')[col]))
                order = sorted(order) if col == 'radius' else order
            agg, signed = agg.reindex(order), signed.reindex(order)
            labels = [f'r={k:g}' if col == 'radius' else str(k) for k in agg.index]
            colors = [rs.DIVERGING[2] if signed[k] > 0 else rs.DIVERGING[0] for k in agg.index]
            ax.barh(labels[::-1], agg.values[::-1], color=colors[::-1], height=0.6)
            ax.set_xlabel('share of |importance|', fontsize=8)
            ax.set_title(f'{t} · by {title}', fontsize=9, loc='left')
            ax.tick_params(labelsize=8)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=rs.DIVERGING[2], label='net positive association with the target'),
                        Patch(color=rs.DIVERGING[0], label='net negative association')],
               loc='lower center', ncol=2, fontsize=8)
    fig.tight_layout(rect=(0, 0.5 / fig.get_figheight(), 1, 1))
    fig.savefig(out_png, dpi=120)
    plt.close(fig)


# --- pixel level --- #

def spot_feature_vector(code_maps: dict, layout) -> np.ndarray:
    x = np.zeros(ll.n_features(layout), dtype=np.float64)
    for s in layout:
        x[s.start:s.stop] = np.bincount(code_maps[(s.channel, s.radius)].ravel().astype(int), minlength=s.npoints + 2)[:s.npoints + 2]
    return x


def pixel_attribution(code_maps: dict, layout, contrib_input: np.ndarray, counts: np.ndarray):
    """Split every feature's contribution over the pixels carrying its code.

    Returns ``(attribution map, contribution of absent patterns)``.
    """
    shape = next(iter(code_maps.values())).shape
    attr = np.zeros(shape, dtype=np.float64)
    absent = 0.0
    for s in layout:
        c = contrib_input[s.start:s.stop]
        n = counts[s.start:s.stop]
        per_pixel = np.where(n > 0, c / np.maximum(n, 1), 0.0)
        absent += float(c[n == 0].sum())
        attr += per_pixel[np.clip(code_maps[(s.channel, s.radius)].astype(int), 0, s.npoints + 1)]
    return attr, absent


def highlight(patch: np.ndarray, code_maps: dict, feats: pd.DataFrame, colors: np.ndarray, alpha=0.75):
    """Colour the pixels whose LBP code is one of ``feats`` (rows with channel, radius, bin)."""
    out = (patch if patch.ndim == 3 else np.repeat(patch[..., None], 3, 2)).astype(float) * 0.6 + 40  # dim the patch
    for (_, f), col in zip(feats.iterrows(), colors):
        m = code_maps[(int(f['channel']), float(f['radius']))] == int(f['bin'])
        out[m] = (1 - alpha) * out[m] + alpha * col
    return np.clip(out, 0, 255).astype(np.uint8)


def occlusion_map(bundle, extractor, img, center, patchsize, target_idx, grid=4):
    """Prediction drop when each of ``grid x grid`` cells is replaced by the patch mean colour."""
    margin = int(np.ceil(max(getattr(extractor, 'radii', [0]) or [0]))) + 2
    size = patchsize + 2 * margin
    base = fe._crop(img, center, size)
    patch_mean = base[margin:margin + patchsize, margin:margin + patchsize].reshape(-1, base.shape[-1]).mean(0)
    cell = int(np.ceil(patchsize / grid))
    tiles = [base]
    for i in range(grid):
        for j in range(grid):
            t = base.copy()
            t[margin + i * cell:margin + min((i + 1) * cell, patchsize),
              margin + j * cell:margin + min((j + 1) * cell, patchsize)] = patch_mean.astype(np.uint8)
            tiles.append(t)
    mosaic = np.concatenate(tiles, axis=1)
    centers = np.array([[size // 2, k * size + size // 2] for k in range(len(tiles))])
    feats = extractor.extract_patches(np.ascontiguousarray(mosaic), centers, patchsize)
    if bundle['kind'] == 'regression':
        pred = sm.predict(bundle, feats)[:, target_idx]
    else:
        scores = sm.predict_proba(bundle, feats)
        pred = scores[:, target_idx] if scores is not None else (sm.predict(bundle, feats) == bundle['classes'][target_idx]).astype(float)
    drop = (pred[0] - pred[1:]).reshape(grid, grid)
    return np.kron(drop, np.ones((cell, cell)))[:patchsize, :patchsize], float(pred[0])


# --- driver --- #

class SampleImages:
    """Lazy, cached access to the training images (same source/scale as feature extraction)."""

    def __init__(self, sheet: pd.DataFrame, image_info_per_sample: dict):
        self.sheet = sheet.set_index('sample')
        self.info = image_info_per_sample
        self.cache = {}

    def get(self, sample):
        if sample not in self.cache:
            import anndata as ad
            row = self.sheet.loc[sample]
            adata = ad.read_h5ad(row['adata'], backed='r') if row.get('adata') else None
            img, scale, _ = sio.load_sample_image(adata, row.get('image') or None,
                                                  float(row['image_scale']) if row.get('image_scale') else None,
                                                  row.get('image_transform') or None)
            info = self.info.get(sample, {})
            patchsize = int(info.get('patchsize_px') or round(float(info['patchsize_fullres']) * scale))
            self.cache = {sample: (img, scale, patchsize)}  # keep one slide in memory
        return self.cache[sample]


def choose_spots(train, values: np.ndarray, n_high: int, n_low: int, available: set) -> list[tuple[int, str]]:
    ok = np.flatnonzero(train.obs['sample'].astype(str).isin(available).to_numpy())
    if not len(ok):
        return []
    order = ok[np.argsort(values[ok])]
    picks = [(int(i), 'high') for i in order[::-1][:n_high]] + [(int(i), 'low') for i in order[:n_low]]
    return picks


def target_figure(rows: list[dict], target: str, pos_feats, neg_feats, out_png: str, linear: bool):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    import report_style as rs
    rs.apply_mpl_style()
    cols = ['patch', 'codes ↑ target', 'codes ↓ target', 'pixel attribution' if linear else 'occlusion']
    if linear and any('occlusion' in r for r in rows):
        cols.append('occlusion')
    from scipy import ndimage
    fig, axes = plt.subplots(len(rows), len(cols), figsize=(2.6 * len(cols), 2.7 * len(rows) + 1.0), squeeze=False)
    for i, (ax_row, r) in enumerate(zip(axes, rows)):
        panels = [r['patch'], r.get('hl_pos'), r.get('hl_neg'),
                  r.get('attribution') if linear else r.get('occlusion')] + ([r.get('occlusion')] if len(cols) == 5 else [])
        for k, (ax, img) in enumerate(zip(ax_row, panels)):
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            if img is None:
                ax.text(0.5, 0.5, 'n/a', ha='center', va='center', color='#94a3b8', transform=ax.transAxes)
            elif img.ndim == 3:
                ax.imshow(img)
            else:
                # light smoothing for display only; robust symmetric colour scale
                disp = ndimage.gaussian_filter(img.astype(float), sigma=max(0.6, img.shape[0] / 40))
                v = np.nanpercentile(np.abs(disp), 99) or 1
                ax.imshow(r['patch'])
                ax.imshow(disp, cmap=rs.diverging_cmap(), vmin=-v, vmax=v, alpha=0.8)
            if i == 0:
                ax.set_title(cols[k], fontsize=9, fontweight='bold')
            if k == 0:
                ax.set_ylabel(f'{r["sample"]} [{r["which"]}]\nobs {r["observed"]:.2f} | pred {r["predicted"]:.2f}',
                              fontsize=7)
    def leg(feats, cols_):
        return '; '.join(f'{c}: {getattr(f, "channel_name", "ch" + str(int(f.channel)))} r{f.radius:g} bin{int(f.bin)}'
                         for (_, f), c in zip(feats.iterrows(), cols_))
    fig.suptitle(f'{target}\nred/orange/yellow = codes raising the prediction ({leg(pos_feats, ["red", "orange", "yellow"])})\n'
                 f'blue/cyan/purple = codes lowering it ({leg(neg_feats, ["blue", "cyan", "purple"])})', fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.9 / fig.get_figheight()))
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--model', required=True)
    p.add_argument('--training', required=True, help='training h5ad the model was fitted on')
    p.add_argument('--samplesheet', required=True, help='TSV: sample, adata, image, image_scale, image_transform')
    p.add_argument('--targets', default='', help='comma-separated targets (default: best by CV R2)')
    p.add_argument('--n_targets', type=int, default=3)
    p.add_argument('--n_spots', type=int, default=4, help='spots with the highest target value')
    p.add_argument('--n_low_spots', type=int, default=2, help='spots with the lowest target value')
    p.add_argument('--top_features', type=int, default=3)
    p.add_argument('--occlusion', default='auto', choices=['auto', 'always', 'never'])
    p.add_argument('--occlusion_grid', type=int, default=4)
    p.add_argument('--ncpus', type=int, default=1)
    a = p.parse_args(argv)

    import anndata as ad
    bundle = sm.load_bundle(a.model)
    prefix = sio.file_stem(a.model).replace('.model', '')
    train = ad.read_h5ad(a.training)
    ft = bundle['ftransform']
    X_raw = np.asarray(train.obsm['features'], dtype=np.float64)
    X_t = ft(X_raw)
    input_idx = ft.input_indices(X_raw.shape[1])
    layout = ft.layout
    imp, method, W = importance_matrix(bundle, X_t)
    kind = bundle['kind']
    names = bundle['target_names'] if kind == 'regression' else bundle['classes']
    if imp.shape[0] != len(names):  # binary classifiers / tree importances: one row for all
        names_imp = [names[-1]] * imp.shape[0] if kind == 'classification' else names[:imp.shape[0]]
    else:
        names_imp = names

    # targets to explain
    if a.targets:
        targets = [t for t in a.targets.split(',') if t in names]
    elif kind == 'regression':
        targets = [t for t in pd.DataFrame(bundle['train_stats']['cv_metrics']).sort_values(
            'r2', ascending=False)['target'] if t in names][:a.n_targets]
    else:
        targets = names[:a.n_targets]

    result = {'model': prefix, 'importance_method': method, 'targets': [], 'pixel_level': bool(layout)}
    groups = {}
    top_rows = []
    for t in targets:
        r = names_imp.index(t) if t in names_imp else 0
        if layout:
            g = group_importance(imp[r], input_idx, layout)
            groups[t] = g
            g = g.sort_values('abs_importance', ascending=False).assign(target=t)
            top_rows.append(g.head(25))
        else:
            fn = bundle.get('feature_names') or [str(i) for i in range(X_raw.shape[1])]
            top_rows.append(pd.DataFrame({'target': t, 'feature': input_idx, 'feature_name': [fn[i] for i in input_idx],
                                          'importance': imp[r], 'abs_importance': np.abs(imp[r])})
                            .sort_values('abs_importance', ascending=False).head(25))
    pd.concat(top_rows).to_csv(f'{prefix}.top_features.tsv', sep='\t', index=False)
    if groups:
        pd.concat([g.assign(target=t) for t, g in groups.items()]).groupby(
            ['target', 'channel_name', 'radius', 'pattern'])[['importance', 'abs_importance']].sum().reset_index() \
            .to_csv(f'{prefix}.feature_groups.tsv', sep='\t', index=False)
        summary_figure(groups, f'{prefix}.importance_summary.png')
        result['importance_summary_png'] = f'{prefix}.importance_summary.png'

    # pixel level
    if bundle['extractor']['name'] == 'precomputed':
        print('precomputed features: pixel-level interpretation not possible')
        targets = []
    sheet = pd.read_csv(a.samplesheet, sep='\t', dtype=str).fillna('')
    images = SampleImages(sheet, json.loads(train.uns.get('image_info_per_sample', '{}')))
    extractor = fe.extractor_from_metadata(bundle['extractor'], **({'ncpus': a.ncpus} if bundle['extractor']['name'] == 'fastlbp' else {}))
    code_ok = layout is not None and extractor.supports_code_maps
    use_occlusion = a.occlusion == 'always' or (a.occlusion == 'auto' and (W is None or not code_ok))
    x_mean = np.asarray(bundle['train_stats']['X_mean'])
    available = set(sheet['sample'])

    for t in targets:
        r = names_imp.index(t) if t in names_imp else 0
        if kind == 'regression':
            j = names.index(t)
            values = np.asarray(train.X[:, j]).ravel()
        else:
            j = names.index(t)
            values = (train.obs['label'].astype(str) == t).to_numpy().astype(float)
            scores = sm.predict_proba(bundle, X_raw)
            if scores is not None:
                values = values + 1e-3 * scores[:, j]  # rank true members by model confidence
        picks = choose_spots(train, values, a.n_spots, a.n_low_spots, available)
        if code_ok:
            g = groups[t].sort_values('importance')
            pos = g[g['importance'] > 0].tail(a.top_features)[::-1]
            neg = g[g['importance'] < 0].head(a.top_features)
            if method != 'standardised_coefficient':  # unsigned importances: show top features only
                pos, neg = groups[t].sort_values('abs_importance', ascending=False).head(a.top_features), neg.iloc[:0]
        rows = []
        for idx, which in sorted(picks, key=lambda x: str(train.obs['sample'].iloc[x[0]])):
            sample = str(train.obs['sample'].iloc[idx])
            img, scale, patchsize = images.get(sample)
            center = np.round(np.asarray(train.obsm['spatial'][idx])[::-1] * scale).astype(int)
            patch = fe._crop(img, center, patchsize)
            row = {'sample': sample, 'which': which, 'observed': float(values[idx]), 'patch': patch}
            pred_all = sm.predict(bundle, X_raw[idx:idx + 1])
            row['predicted'] = float(pred_all[0, j]) if kind == 'regression' else float(pred_all[0] == t)
            if code_ok:
                maps = extractor.code_maps(img, center[None], patchsize)[0]
                counts = spot_feature_vector(maps, layout)
                row['hl_pos'] = highlight(patch, maps, pos, POS_COLORS)
                row['hl_neg'] = highlight(patch, maps, neg, NEG_COLORS) if len(neg) else None
                if W is not None:
                    xt = ft(counts[None])[0]
                    contrib_t = W[r] * (xt - x_mean)
                    contrib_in = np.zeros(ll.n_features(layout))
                    contrib_in[input_idx] = contrib_t
                    attr, absent = pixel_attribution(maps, layout, contrib_in, counts)
                    row['attribution'] = attr
                    row['absent_pattern_contribution'] = absent
                    row['attribution_total'] = float(attr.sum())
            if use_occlusion:
                row['occlusion'], _ = occlusion_map(bundle, extractor, img, center, patchsize, j, a.occlusion_grid)
            rows.append(row)
        if not rows:
            continue
        png = f'{prefix}.interpretation_{sio.safe_name(t)}.png'
        if code_ok:
            target_figure(rows, t, pos, neg, png, linear=W is not None)
        else:
            target_figure(rows, t, pd.DataFrame(columns=['channel', 'radius', 'bin']),
                          pd.DataFrame(columns=['channel', 'radius', 'bin']), png, linear=False)
        result['targets'].append({
            'target': t, 'png': png,
            'spots': [{k: v for k, v in rr.items() if not isinstance(v, np.ndarray)} for rr in rows],
            'top_positive': pos[['channel', 'channel_name', 'radius', 'bin', 'pattern', 'importance']].to_dict('records') if code_ok else [],
            'top_negative': neg[['channel', 'channel_name', 'radius', 'bin', 'pattern', 'importance']].to_dict('records') if code_ok else [],
        })
        print(f'{t}: {len(rows)} spots explained -> {png}')
    with open(f'{prefix}.interpretation.json', 'w') as f:
        json.dump(sm.jsonable(result), f, indent=2)


if __name__ == '__main__':
    main()
