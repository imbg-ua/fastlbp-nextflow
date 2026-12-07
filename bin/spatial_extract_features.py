#!/usr/bin/env python3
"""
Extract per-spot image features for one spatial transcriptomics sample.

A ``patchsize`` x ``patchsize`` patch (full-resolution pixels, or ``spot`` for the spot
diameter) is centred on every spot and turned into a feature vector by the selected
extractor (see ``feature_extractors.py``).

Output ``<sample>.features.h5ad``:

* ``X``                       features (spots x features, float32), ``var_names`` = feature names
* ``obs``                     spot metadata of the input AnnData + ``sample``, ``group``, ``in_tissue_otsu``
* ``obsm['spatial']``         spot centres (full-resolution pixels)
* ``uns['feature_extractor']`` JSON: extractor name, parameters, histogram layout
* ``uns['image_info']``        JSON: image source, scale, patch size, microns per pixel
* ``uns['spatial']``          the embedded low-res image + scale factors (for plotting)

and ``<sample>.spots_qc.png``: spots drawn over the image to check alignment/orientation.
"""

from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

import feature_extractors as fe
import spatial_io as sio


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--group', default='')
    p.add_argument('--role', default='train')
    p.add_argument('--image', default='', help='full-resolution image (default: embedded hires image)')
    p.add_argument('--image_scale', default='', help='factor mapping obsm["spatial"] to image pixels')
    p.add_argument('--image_transform', default='none', choices=sio.IMAGE_TRANSFORMS)
    p.add_argument('--mpp', default='', help='microns per pixel of the full-resolution coordinates')
    p.add_argument('--extractor', default='{"name": "fastlbp"}', help='extractor spec (JSON)')
    p.add_argument('--patchsize', default='spot', help='patch size in full-resolution pixels or "spot"')
    p.add_argument('--tissue_filter', default='auto', choices=['auto', 'none', 'in_tissue', 'otsu', 'both'],
                   help='auto = obs["in_tissue"] if present, otherwise none')
    p.add_argument('--model', default='', help='take extractor and patch size from a trained model bundle '
                                                   '(guarantees features identical to the training ones)')
    p.add_argument('--ncpus', type=int, default=1)
    p.add_argument('--out', default='')
    return p.parse_args(argv)


def spot_qc_figure(img, centers_rc, patchsize, keep, title, out_png, max_side=1500):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PatchCollection

    import report_style as rs
    rs.apply_mpl_style()
    from matplotlib.patches import Rectangle

    f = min(1.0, max_side / max(img.shape[:2]))
    thumb = sio.resize_image(img, f)
    fig, ax = plt.subplots(figsize=(8, 8 * thumb.shape[0] / thumb.shape[1]))
    ax.imshow(thumb)
    half = patchsize / 2 * f
    for flag, color in ((True, rs.STATUS['good']), (False, rs.STATUS['critical'])):
        sel = keep == flag
        rects = [Rectangle((c * f - half, r * f - half), patchsize * f, patchsize * f) for r, c in centers_rc[sel]]
        ax.add_collection(PatchCollection(rects, facecolor='none', edgecolor=color, linewidth=0.4))
    ax.set_title(f'{title}\ngreen: used spots ({keep.sum()}), red: excluded ({(~keep).sum()})', fontsize=9)
    ax.axis('off')
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def build_features_adata(adata, feats, var_names, sample, group, role, meta, image_info, keep):
    import anndata as ad
    sub = adata[keep]
    obs = sub.obs.copy()
    obs['sample'] = sample
    obs['group'] = group or sample
    obs['role'] = role
    # h5ad cannot store mixed-type object columns: keep simple dtypes only
    for col in obs.columns:
        if obs[col].dtype == object:
            obs[col] = obs[col].astype(str)
    out = ad.AnnData(X=np.asarray(feats, dtype=np.float32), obs=obs, var=pd.DataFrame(index=var_names))
    out.obsm['spatial'] = np.asarray(sub.obsm['spatial'], dtype=np.float64)[:, :2]
    out.uns['feature_extractor'] = json.dumps(meta)
    out.uns['image_info'] = json.dumps(image_info)
    lib = sio.spatial_library(adata)
    if lib:
        images = {k: v for k, v in lib.get('images', {}).items() if k == 'lowres'}
        out.uns['spatial'] = {sample: {'images': images, 'scalefactors': dict(lib.get('scalefactors', {}))}}
    return out


def main(argv=None):
    a = parse_args(argv)
    import anndata as ad

    adata = ad.read_h5ad(a.adata)
    adata.obs_names_make_unique()
    spec = json.loads(a.extractor)
    if a.model:
        import spatial_models as sm
        bundle = sm.load_bundle(a.model)
        spec = {'name': bundle['extractor']['name'], **bundle['extractor'].get('params', {})}
        a.patchsize = bundle['image_info'].get('patchsize_fullres') or a.patchsize
        print(f'extractor and patch size ({a.patchsize} full-res px) taken from {a.model}')
    if spec.get('name') == 'fastlbp':
        spec.setdefault('ncpus', a.ncpus)
    extractor = fe.get_extractor(spec)

    if extractor.name == 'precomputed':
        key = extractor.params['key']
        if key not in adata.obsm:
            raise KeyError(f'obsm[{key!r}] not found in {a.adata}; available: {list(adata.obsm)}')
        keep = np.ones(adata.n_obs, dtype=bool)
        if a.tissue_filter in ('auto', 'in_tissue', 'both') and 'in_tissue' in adata.obs:
            keep &= adata.obs['in_tissue'].astype(float).to_numpy() > 0
        feats = np.asarray(adata.obsm[key], dtype=np.float32)[keep]
        meta = extractor.metadata()
        image_info = {'source': 'precomputed', 'obsm_key': key, 'mpp_fullres': sio.estimate_fullres_mpp(adata)}
        var_names = [f'{key}_{i}' for i in range(feats.shape[1])]
    else:
        img, scale, source = sio.load_sample_image(adata, a.image or None,
                                                   float(a.image_scale) if a.image_scale else None,
                                                   a.image_transform)
        centers = sio.spot_centers_rc(adata, scale)
        patchsize = sio.resolve_patchsize(a.patchsize, adata, scale)

        keep = sio.in_bounds(centers, img.shape, 1)  # spot centre inside the image
        if a.tissue_filter in ('auto', 'in_tissue', 'both') and 'in_tissue' in adata.obs:
            keep &= adata.obs['in_tissue'].astype(float).to_numpy() > 0
        otsu = sio.spots_in_tissue(img, centers)
        adata.obs['in_tissue_otsu'] = otsu
        if a.tissue_filter in ('otsu', 'both'):
            keep &= otsu
        if not keep.any():
            raise ValueError(f'{a.sample}: no spots left after filtering (check image orientation/scale).')

        print(f'{a.sample}: image {img.shape} ({source}, scale {scale:.4g}), patch {patchsize}px, '
              f'{keep.sum()}/{len(keep)} spots, extractor {extractor.name}')
        feats = extractor.extract_patches(img, centers[keep], patchsize)
        nch = 1 if img.ndim == 2 else img.shape[-1]
        meta = extractor.metadata(nch)
        meta['nchannels'] = nch
        var_names = extractor.feature_names(nch, feats.shape[1])
        mpp_fullres = float(a.mpp) if a.mpp else sio.estimate_fullres_mpp(adata)
        image_info = {
            'source': source, 'image_path': a.image or None, 'scale': scale,
            'image_shape': list(img.shape), 'patchsize_px': patchsize,
            'patchsize_fullres': patchsize / scale, 'image_transform': a.image_transform,
            'mpp_fullres': mpp_fullres,
            'mpp_image': mpp_fullres / scale if mpp_fullres else None,
        }
        out_png = (a.out or f'{a.sample}.features.h5ad').replace('.features.h5ad', '') + '.spots_qc.png'
        spot_qc_figure(img, centers, patchsize, keep, f'{a.sample} ({source} image)', out_png)

    meta['n_features'] = int(feats.shape[1])
    out = build_features_adata(adata, feats, var_names, a.sample, a.group, a.role, meta, image_info, keep)
    out.write_h5ad(a.out or f'{a.sample}.features.h5ad', compression='gzip')
    print(f'wrote {out.n_obs} spots x {out.n_vars} features')


if __name__ == '__main__':
    main()
