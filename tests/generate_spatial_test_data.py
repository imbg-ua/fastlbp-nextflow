#!/usr/bin/env python3
"""Generate a synthetic Visium-like spatial transcriptomics dataset for tests.

Every sample has a full-resolution H&E-like image with four textured tissue regions on
bright glass, spots on a hexagonal grid and raw UMI counts where

* ``TEX_<region>_<i>`` genes are expressed in one texture region (learnable from LBP),
* ``GRAD_<i>`` genes follow a spatial gradient across the tissue (pseudotime signal),
* ``MT-*`` and ``RPS*``/``RPL*`` genes are abundant housekeeping noise,
* ``NOISE_<i>`` genes are pure noise.

``obs`` holds ``in_tissue``, soft niche abundances (``niche_<region>``) and the categorical
``histology`` label; ``uns['spatial']`` the hires/lowres images and Space Ranger scale factors.
Region placement is shuffled per sample so that models must learn texture, not position.

Usage: python tests/generate_spatial_test_data.py <outdir> [--n_samples 6] [--size 1200]
"""

from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd
from PIL import Image

REGIONS = ('stroma', 'tumour', 'necrosis', 'vessels')
H_E_TINT = np.array([0.85, 0.55, 0.80])  # pinkish purple


def _texture(kind: str, shape, rng) -> np.ndarray:
    h, w = shape
    yy, xx = np.mgrid[0:h, 0:w]
    if kind == 'stroma':      # fibres: oriented stripes + noise
        base = 120 + 50 * np.sin((xx + 0.3 * yy) / 3.0) + rng.normal(0, 12, shape)
    elif kind == 'tumour':    # dense dark nuclei (blobs)
        base = np.full(shape, 170.0) + rng.normal(0, 8, shape)
        n = h * w // 120
        rr, cc = rng.integers(0, h, n), rng.integers(0, w, n)
        for r, c in zip(rr, cc):
            base[max(0, r - 2):r + 3, max(0, c - 2):c + 3] = 60
    elif kind == 'necrosis':  # smooth, pale, low texture
        from scipy import ndimage
        base = 200 + ndimage.gaussian_filter(rng.normal(0, 30, shape), 6)
    else:                     # vessels: rings/checker
        base = 140 + 60 * (((xx // 6) + (yy // 6)) % 2) + rng.normal(0, 6, shape)
    return np.clip(base, 0, 255)


def make_sample(seed: int, size: int = 1200, spot_spacing: float = 50.0, spot_diameter: float = 30.0,
                n_tex_genes: int = 8, n_grad_genes: int = 10, n_noise_genes: int = 60):
    import anndata as ad
    rng = np.random.default_rng(seed)

    # --- image: tissue disc split into 4 texture sectors with a random rotation --- #
    yy, xx = np.mgrid[0:size, 0:size]
    cy = cx = size / 2
    radius = size * 0.42
    in_disc = (yy - cy) ** 2 + (xx - cx) ** 2 < radius ** 2
    angle = (np.degrees(np.arctan2(yy - cy, xx - cx)) + rng.uniform(0, 360)) % 360
    order = rng.permutation(len(REGIONS))
    region_map = np.full((size, size), -1, dtype=int)
    region_map[in_disc] = order[(angle[in_disc] // 90).astype(int)]

    gray = np.full((size, size), 240.0) + rng.normal(0, 3, (size, size))  # glass
    for k, name in enumerate(REGIONS):
        m = region_map == k
        gray[m] = _texture(name, (size, size), rng)[m]
    tinted = gray[..., None] * H_E_TINT[None, None] / H_E_TINT.max()  # constant pink hue, any brightness
    img = np.clip(np.where(in_disc[..., None], tinted, gray[..., None]), 0, 255).astype(np.uint8)  # glass stays grey

    # --- spots on a hexagonal grid --- #
    centers = []
    for i, y in enumerate(np.arange(spot_spacing, size - spot_spacing, spot_spacing * np.sqrt(3) / 2)):
        for x in np.arange(spot_spacing + (i % 2) * spot_spacing / 2, size - spot_spacing, spot_spacing):
            centers.append((x, y))
    xy = np.asarray(centers)
    r_idx, c_idx = xy[:, 1].astype(int), xy[:, 0].astype(int)
    region = region_map[r_idx, c_idx]
    in_tissue = region >= 0
    n = len(xy)

    # soft niche abundances: fraction of each region within the spot neighbourhood
    half = int(spot_diameter)
    abund = np.zeros((n, len(REGIONS)))
    for s, (r, c) in enumerate(zip(r_idx, c_idx)):
        win = region_map[max(0, r - half):r + half, max(0, c - half):c + half]
        for k in range(len(REGIONS)):
            abund[s, k] = (win == k).mean()

    # pseudotime-like gradient across the tissue
    direction = rng.normal(size=2)
    direction /= np.linalg.norm(direction)
    grad = (xy - size / 2) @ direction
    grad = (grad - grad.min()) / (np.ptp(grad) + 1e-9)

    # --- counts --- #
    genes, means = [], []
    for k, name in enumerate(REGIONS):
        for i in range(n_tex_genes):
            genes.append(f'TEX_{name}_{i}')
            means.append(0.3 + 12 * abund[:, k])
    for i in range(n_grad_genes):
        genes.append(f'GRAD_{i}')
        means.append(0.5 + 10 * (grad if i % 2 == 0 else 1 - grad))
    for i in range(5):
        genes.append(f'MT-CO{i}')
        means.append(np.full(n, 30.0))
    for g in ('RPS3', 'RPS6', 'RPL10', 'RPL13', 'MRPL1'):
        genes.append(g)
        means.append(np.full(n, 20.0))
    for i in range(n_noise_genes):
        genes.append(f'NOISE_{i}')
        means.append(np.full(n, rng.uniform(0.5, 4)))
    lib_size = rng.lognormal(0, 0.2, n)
    mu = np.stack(means, axis=1) * lib_size[:, None] * np.where(in_tissue, 1.0, 0.05)[:, None]
    counts = rng.poisson(mu).astype(np.float32)

    obs = pd.DataFrame(index=[f'spot{s:04d}-{seed}' for s in range(n)])
    obs['in_tissue'] = in_tissue.astype(int)
    obs['array_row'] = np.arange(n) // 25
    obs['array_col'] = np.arange(n) % 25
    for k, name in enumerate(REGIONS):
        obs[f'niche_{name}'] = abund[:, k]
    obs['histology'] = pd.Categorical([REGIONS[k] if k >= 0 else 'background' for k in region])
    var = pd.DataFrame(index=genes)
    var['feature_types'] = 'Gene Expression'

    adata = ad.AnnData(X=counts, obs=obs, var=var)
    adata.obsm['spatial'] = xy
    hires_f, lowres_f = 0.25, 0.1
    lib = f'synthetic_{seed}'
    adata.uns['spatial'] = {lib: {
        'images': {
            'hires': np.asarray(Image.fromarray(img).resize((int(size * hires_f),) * 2)) / 255.0,
            'lowres': np.asarray(Image.fromarray(img).resize((int(size * lowres_f),) * 2)) / 255.0,
        },
        'scalefactors': {'tissue_hires_scalef': hires_f, 'tissue_lowres_scalef': lowres_f,
                         'spot_diameter_fullres': spot_diameter, 'fiducial_diameter_fullres': spot_diameter * 1.6},
    }}
    return adata, img


def write_gene_sets(path: str, n_random: int = 30, seed: int = 0) -> str:
    """GMT with sets enriched for the simulated programmes + random sets (offline GSEA/ORA tests)."""
    rng = np.random.default_rng(seed)
    universe = [f'TEX_{r}_{i}' for r in REGIONS for i in range(8)] + [f'GRAD_{i}' for i in range(10)] + \
        [f'NOISE_{i}' for i in range(60)]
    sets = {
        'GRADIENT_UP (GO:0000001)': [f'GRAD_{i}' for i in range(0, 10, 2)] + [f'NOISE_{i}' for i in range(5)],
        'GRADIENT_DOWN (GO:0000002)': [f'GRAD_{i}' for i in range(1, 10, 2)] + [f'NOISE_{i}' for i in range(5, 10)],
        'GRADIENT_ALL (GO:0000003)': [f'GRAD_{i}' for i in range(10)] + [f'NOISE_{i}' for i in range(10, 14)],
    }
    for r in REGIONS:
        sets[f'{r.upper()}_PROGRAMME (GO:00001{REGIONS.index(r)})'] = [f'TEX_{r}_{i}' for i in range(8)] + \
            [f'NOISE_{i}' for i in rng.choice(60, 4, replace=False)]
    for k in range(n_random):
        sets[f'RANDOM_SET_{k} (GO:00009{k:02d})'] = list(rng.choice(universe, int(rng.integers(10, 25)), replace=False))
    with open(path, 'w') as f:
        for name, genes in sets.items():
            f.write('\t'.join([name, ''] + list(genes)) + '\n')
    return path


def write_dataset(outdir: str, n_samples: int = 6, size: int = 1200, n_groups: int = 2,
                  n_test: int = 1, image_mode: str = 'fullres') -> str:
    """Write AnnDatas, images and a samplesheet; returns the samplesheet path."""
    os.makedirs(outdir, exist_ok=True)
    rows = []
    for s in range(n_samples):
        adata, img = make_sample(seed=s, size=size)
        name = f'sample{s}'
        adata_path = os.path.join(outdir, f'{name}.h5ad')
        adata.write_h5ad(adata_path)
        img_path = ''
        if image_mode == 'fullres':
            import tifffile
            img_path = os.path.join(outdir, f'{name}.tif')
            tifffile.imwrite(img_path, img)
        role = 'test' if s >= n_samples - n_test else 'train'
        rows.append({'sample': name, 'adata': adata_path, 'image': img_path, 'role': role,
                     'group': f'patient{s % n_groups}'})
    # an image without expression data to predict on (image-to-expression translation)
    _, img = make_sample(seed=100, size=size)
    pred_img = os.path.join(outdir, 'new_slide.png')
    Image.fromarray(img).save(pred_img)
    rows.append({'sample': 'new_slide', 'adata': '', 'image': pred_img, 'role': 'predict', 'group': ''})
    write_gene_sets(os.path.join(outdir, 'gene_sets.gmt'))
    sheet = os.path.join(outdir, 'samplesheet.csv')
    pd.DataFrame(rows).to_csv(sheet, index=False)
    return sheet


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('outdir')
    p.add_argument('--n_samples', type=int, default=6)
    p.add_argument('--size', type=int, default=1200)
    p.add_argument('--image_mode', choices=['fullres', 'embedded'], default='fullres')
    a = p.parse_args()
    print(write_dataset(a.outdir, a.n_samples, a.size, image_mode=a.image_mode))


if __name__ == '__main__':
    main()
