#!/usr/bin/env python3
"""
Apply a trained image-to-target model bundle.

``spots`` mode (held-out samples with spot features)
    Predict every spot of ``--features`` (from ``spatial_extract_features.py``). With
    ``--adata`` the observed targets are computed with the *training* target definition
    and the predictions are evaluated (per-target R2/Pearson or macro F1).

``image`` mode (image-to-expression translation of any H&E image)
    Tile the image into non-overlapping patches of the training patch size, compute the
    features with the training extractor, predict every patch and save whole-slide maps.

    * Resolution matching: with ``--mpp`` (microns per pixel of the new image) the image is
      rescaled to the training resolution before tiling; otherwise its pixels are assumed
      to have the training size (a warning is printed).
    * Tissue mask: Otsu threshold of the patch mean intensity (tissue darker than glass),
      optionally cleaned by ``--min_tissue_frac``.
    * Reference validation (``--reference_image`` + ``--reference_target``): a stain image
      of the same section (e.g. ISH for the predicted gene, roughly aligned) is quantified
      per patch as the proportion of probe pixels (optical density threshold) and
      correlated with the predicted map.

Outputs: ``<sample>__<model>.predictions.h5ad`` (spots/patches x targets with coordinates),
``.metrics.tsv`` (spots mode with observed data / reference validation), ``.summary.json``
and ``.maps.png``.
"""

from __future__ import annotations

import argparse
import json
import os

import numpy as np
import pandas as pd
from PIL import Image

import feature_extractors as fe
import spatial_io as sio
import spatial_models as sm


# --- reference stain quantification (ISH-like) --- #

def stain_masks(rgb: np.ndarray, tissue_gray_thresh: int = 235, probe_od_thresh: float = 0.35):
    """Tissue = darker than glass (cleaned); probe = mean red/green optical density > threshold
    (NBT/BCIP precipitate absorbs red and green strongly)."""
    from scipy import ndimage
    gray = rgb.mean(axis=2)
    tissue = gray < tissue_gray_thresh
    st = ndimage.generate_binary_structure(2, 1)
    tissue = ndimage.binary_closing(ndimage.binary_opening(tissue, st, iterations=2), st, iterations=2)
    od = -np.log10(np.clip(rgb[..., :2].astype(np.float32), 1.0, 255.0) / 255.0).mean(axis=2)
    return tissue, (od > probe_od_thresh) & tissue


def patch_stain_proportion(rgb: np.ndarray, grid_shape: tuple[int, int], min_tissue_frac: float = 0.5,
                           **kw) -> np.ndarray:
    """Probe-pixel proportion of every grid cell (``nan`` where tissue < ``min_tissue_frac``)."""
    tissue, probe = stain_masks(rgb, **kw)
    gh, gw = grid_shape
    ph, pw = rgb.shape[0] // gh, rgb.shape[1] // gw
    t = tissue[:gh * ph, :gw * pw].reshape(gh, ph, gw, pw).sum(axis=(1, 3)).astype(float)
    p = probe[:gh * ph, :gw * pw].reshape(gh, ph, gw, pw).sum(axis=(1, 3)).astype(float)
    with np.errstate(invalid='ignore', divide='ignore'):
        prop = p / t
    prop[t / (ph * pw) < min_tissue_frac] = np.nan
    return prop


# --- helpers --- #

def model_name(path: str) -> str:
    return sio.file_stem(path).replace('.model', '')


def training_resolution(bundle: dict) -> tuple[float | None, int]:
    info = bundle['image_info']
    return info.get('mpp_image'), int(info.get('patchsize_px') or 0)


def tissue_grid(img: np.ndarray, patchsize: int, min_tissue_frac: float) -> np.ndarray:
    mask = sio.otsu_tissue_mask(img, blur=5)
    gh, gw = img.shape[0] // patchsize, img.shape[1] // patchsize
    frac = mask[:gh * patchsize, :gw * patchsize].reshape(gh, patchsize, gw, patchsize).mean(axis=(1, 3))
    return frac >= min_tissue_frac


def ranked_targets(bundle: dict, n: int) -> list[str]:
    cv = pd.DataFrame(bundle['train_stats'].get('cv_metrics') or [])
    if bundle['kind'] == 'regression' and 'r2' in cv:
        return cv.sort_values('r2', ascending=False)['target'].head(n).tolist()
    return bundle['target_names'][:n]


def maps_figure(img, maps: dict[str, np.ndarray], tissue, title, out_png, reference=None, ref_title='',
                classes: list[str] | None = None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    import report_style as rs
    rs.apply_mpl_style()
    panels = [('H&E', None)] + [(k, v) for k, v in maps.items()] + ([(ref_title, reference)] if reference is not None else [])
    ncol = min(4, len(panels))
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 4 * nrow * img.shape[0] / img.shape[1] + 0.6), squeeze=False)
    thumb = sio.resize_image(img, min(1.0, 1200 / max(img.shape[:2])))
    for ax, (name, m) in zip(axes.flat, panels):
        if m is None:
            ax.imshow(thumb)
        else:
            mm = np.where(tissue, m, np.nan) if m.dtype != bool else m
            if name == 'predicted class' and classes:
                from matplotlib.patches import Patch
                cmap = rs.categorical_cmap(len(classes))
                cmap.set_bad(alpha=0)
                ax.imshow(mm, cmap=cmap, vmin=-0.5, vmax=len(classes) - 0.5, interpolation='nearest')
                ax.legend(handles=[Patch(color=cmap(i), label=c) for i, c in enumerate(classes)], fontsize=7,
                          loc='upper left', bbox_to_anchor=(1, 1))
            else:
                vmin, vmax = np.nanpercentile(mm, [2, 98]) if np.isfinite(mm).any() else (0, 1)
                cmap = rs.sequential_cmap_2() if name == ref_title else rs.sequential_cmap()
                cmap.set_bad(alpha=0)  # background (non-tissue) patches transparent
                im = ax.imshow(mm, cmap=cmap, vmin=vmin, vmax=vmax, interpolation='nearest')
                fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        ax.set_title(name, fontsize=10)
        ax.axis('off')
    for ax in list(axes.flat)[len(panels):]:
        ax.axis('off')
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


# --- modes --- #

def predict_spots(bundle, features_path, adata_path, out_prefix):
    import anndata as ad
    import spatial_targets as st
    feats = ad.read_h5ad(features_path)
    sample = str(feats.obs['sample'].iloc[0])
    pred = sm.predict(bundle, np.asarray(feats.X))
    names = bundle['target_names']
    summary = {'mode': 'spots', 'sample': sample, 'model': out_prefix, 'n_spots': int(feats.n_obs),
               'kind': bundle['kind'], 'target_set': bundle['target_spec']['name'], 'dataset': bundle['dataset']}
    obs = feats.obs[['sample']].copy()
    if bundle['kind'] == 'regression':
        out = ad.AnnData(X=pred, obs=obs, var=pd.DataFrame(index=names))
    else:
        obs['predicted'] = pd.Categorical(pred.astype(str), categories=bundle['classes'])
        out = ad.AnnData(X=np.zeros((len(pred), 1), np.float32), obs=obs, var=pd.DataFrame(index=names))
    out.obsm['spatial'] = np.asarray(feats.obsm['spatial'])

    metrics = None
    if adata_path:
        adata = ad.read_h5ad(adata_path)
        adata.obs_names_make_unique()
        adata = adata[adata.obs_names.intersection(feats.obs_names)].copy()
        adata.obs['sample'] = sample
        Y, _, spots, _ = st.compute_targets(adata, bundle['target_spec'],
                                            target_names=names if bundle['kind'] == 'regression' else None,
                                            classes=bundle['classes'])
        idx = feats.obs_names.get_indexer(spots)
        if bundle['kind'] == 'regression':
            obs_full = np.full(pred.shape, np.nan, np.float32)
            obs_full[idx] = Y
            out.layers['observed'] = obs_full
            metrics = pd.DataFrame([{'target': t, **sm.regression_metrics(Y[:, j], pred[idx, j])}
                                    for j, t in enumerate(names)]).sort_values('r2', ascending=False)
            summary.update({'median_r2': float(metrics['r2'].median()),
                            'median_pearson': float(metrics['pearson_r'].median()),
                            'n_targets_r2_gt_0.1': int((metrics['r2'] > 0.1).sum())})
        else:
            m = sm.classification_metrics(Y[:, 0], pred[idx].astype(str), bundle['classes'])
            out.obs['observed'] = pd.Categorical(pd.Series(Y[:, 0], index=spots).reindex(feats.obs_names).astype(str),
                                                 categories=bundle['classes'])
            metrics = pd.DataFrame({'class': bundle['classes'],
                                    'f1': [m['per_class_f1'][c] for c in bundle['classes']]})
            summary.update({k: m[k] for k in ('macro_f1', 'balanced_accuracy', 'accuracy', 'confusion_matrix')})
            summary['classes'] = bundle['classes']
    return out, metrics, summary


def predict_image(bundle, image_path, out_prefix, sample, mpp=None, image_transform=None, ncpus=1,
                  min_tissue_frac=0.5, reference_image=None, reference_target=None, n_maps=7, adata_path=None,
                  max_pixels=None):
    import anndata as ad
    if bundle['extractor']['name'] == 'precomputed':
        raise ValueError('Models trained on precomputed embeddings cannot be applied to images.')
    if image_path:
        img = sio.read_image(image_path, image_transform)
    else:  # image embedded in an AnnData (hires)
        adata = ad.read_h5ad(adata_path)
        img, scale, _ = sio.load_sample_image(adata, None, None, image_transform)
        fr = sio.estimate_fullres_mpp(adata)
        mpp = mpp or (fr / scale if fr else None)
    train_mpp, patchsize = training_resolution(bundle)
    factor = 1.0
    if mpp and train_mpp:
        factor = float(mpp) / float(train_mpp)
        img = sio.resize_image(img, factor)
    elif not mpp:
        print('WARNING: --mpp not given; assuming the image has the training resolution '
              f'({train_mpp} um/px)' if train_mpp else 'WARNING: training resolution unknown')
    if max_pixels and img.shape[0] * img.shape[1] > max_pixels:
        raise ValueError(f'Image of {img.shape} after resolution matching exceeds max_pixels={max_pixels}')
    if img.shape[0] < patchsize or img.shape[1] < patchsize:
        raise ValueError(f'Image {img.shape} smaller than the patch size {patchsize}')

    ex = fe.extractor_from_metadata(bundle['extractor'], ncpus=ncpus if bundle['extractor']['name'] == 'fastlbp' else None)
    print(f'{sample}: image {img.shape} (x{factor:.3g}), patch {patchsize}px, extractor {ex.name}')
    dense = ex.extract_dense(img, patchsize)
    gh, gw, nf = dense.shape
    tissue = tissue_grid(img, patchsize, min_tissue_frac)
    flat = dense.reshape(-1, nf)
    pred = sm.predict(bundle, flat)
    centers = fe.dense_grid_centers(img.shape, patchsize)
    # coordinates of patch centres in the *input* image pixels (x, y)
    xy = centers[:, ::-1] / factor

    names = bundle['target_names']
    obs = pd.DataFrame({'sample': sample, 'grid_row': centers[:, 0] // patchsize,
                        'grid_col': centers[:, 1] // patchsize, 'in_tissue': tissue.ravel()},
                       index=[f'{sample}_r{r}_c{c}' for r, c in centers // patchsize])
    summary = {'mode': 'image', 'sample': sample, 'model': out_prefix, 'grid_shape': [gh, gw],
               'patchsize_px': patchsize, 'resize_factor': factor, 'n_patches': int(gh * gw),
               'n_tissue_patches': int(tissue.sum()), 'kind': bundle['kind'],
               'target_set': bundle['target_spec']['name']}
    if bundle['kind'] == 'regression':
        out = ad.AnnData(X=pred, obs=obs, var=pd.DataFrame(index=names))
        maps = {t: pred[:, names.index(t)].reshape(gh, gw) for t in ranked_targets(bundle, n_maps)}
    else:
        classes = bundle['classes']
        lab = pd.Categorical(pred.astype(str), categories=classes)
        obs['predicted'] = lab
        out = ad.AnnData(X=np.zeros((len(pred), 1), np.float32), obs=obs, var=pd.DataFrame(index=names))
        maps = {'predicted class': lab.codes.reshape(gh, gw).astype(float)}
        proba = sm.predict_proba(bundle, flat)
        if proba is not None:
            out.obsm['class_scores'] = proba.astype(np.float32)
            for i, c in enumerate(classes[:n_maps - 1]):
                maps[f'score: {c}'] = proba[:, i].reshape(gh, gw)
    out.obsm['spatial'] = xy
    out.uns['grid'] = {'shape': [gh, gw], 'patchsize_px_input': patchsize / factor}

    metrics, reference = None, None
    if reference_image and reference_target:
        if reference_target not in names:
            raise ValueError(f'reference_target {reference_target!r} is not predicted by the model')
        ref = sio.read_image(reference_image)
        if ref.shape[:2] != img.shape[:2]:  # assumes the reference covers the same field of view
            ref = np.asarray(Image.fromarray(ref).resize((img.shape[1], img.shape[0]), Image.Resampling.BILINEAR))
        reference = patch_stain_proportion(ref, (gh, gw))
        p = pred[:, names.index(reference_target)].reshape(gh, gw)
        ok = np.isfinite(reference) & tissue
        m = sm.regression_metrics(reference[ok], p[ok]) if ok.sum() > 2 else {}
        metrics = pd.DataFrame([{'target': reference_target, 'n_patches': int(ok.sum()),
                                 'pearson_r': m.get('pearson_r'), 'spearman_r': m.get('spearman_r')}])
        out.obs['reference_stain_proportion'] = reference.ravel()
        summary['reference_validation'] = metrics.to_dict('records')[0]
        maps.setdefault(reference_target, p)
    maps_figure(img, maps, tissue, f'{sample}: {bundle["target_spec"]["name"]} predicted from H&E',
                f'{out_prefix}.maps.png', reference, f'reference stain ({reference_target})',
                classes=bundle['classes'] if bundle['kind'] == 'classification' else None)
    return out, metrics, summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--model', required=True)
    p.add_argument('--mode', choices=['spots', 'image'], required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--features', default='')
    p.add_argument('--adata', default='')
    p.add_argument('--image', default='')
    p.add_argument('--image_transform', default='none')
    p.add_argument('--mpp', default='')
    p.add_argument('--reference_image', default='')
    p.add_argument('--reference_target', default='')
    p.add_argument('--min_tissue_frac', type=float, default=0.5)
    p.add_argument('--max_pixels', type=float, default=None)
    p.add_argument('--ncpus', type=int, default=1)
    a = p.parse_args(argv)

    bundle = sm.load_bundle(a.model)
    prefix = f'{sio.safe_name(a.sample)}__{model_name(a.model)}'
    if a.mode == 'spots':
        out, metrics, summary = predict_spots(bundle, a.features, a.adata, prefix)
    else:
        out, metrics, summary = predict_image(bundle, a.image, prefix, a.sample, float(a.mpp) if a.mpp else None,
                                              a.image_transform, a.ncpus, a.min_tissue_frac, a.reference_image or None,
                                              a.reference_target or None, adata_path=a.adata or None,
                                              max_pixels=a.max_pixels)
    out.uns['summary'] = json.dumps(sm.jsonable(summary))
    out.write_h5ad(f'{prefix}.predictions.h5ad', compression='gzip')
    if metrics is not None:
        metrics.to_csv(f'{prefix}.metrics.tsv', sep='\t', index=False)
    with open(f'{prefix}.summary.json', 'w') as f:
        json.dump(sm.jsonable(summary), f, indent=2)
    print(json.dumps({k: v for k, v in summary.items() if k != 'confusion_matrix'}, default=str))
    return os.path.abspath(f'{prefix}.predictions.h5ad')


if __name__ == '__main__':
    main()
