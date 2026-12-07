#!/usr/bin/env python3
"""
I/O helpers for spatial transcriptomics (Visium-like) AnnDatas and their H&E images.

Coordinates
-----------
``adata.obsm['spatial']`` holds spot centres as ``(x, y)`` in *full-resolution* image
pixels (Space Ranger convention). An image used for feature extraction has a
``scale`` factor mapping those coordinates to its own pixels:

* a full-resolution image given in the samplesheet: ``scale = image_scale`` (default 1);
* no image given: the ``hires`` (or ``lowres``) image embedded in ``adata.uns['spatial']``
  is used with its ``tissue_hires_scalef`` (``tissue_lowres_scalef``).

Patch sizes are always expressed in full-resolution pixels and converted with ``scale``.
"""

from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd
from PIL import Image


Image.MAX_IMAGE_PIXELS = None

VISIUM_SPOT_DIAMETER_UM = 55.0
IMAGE_TRANSFORMS = ('none', 'transpose', 'rot90', 'rot180', 'rot270', 'fliplr', 'flipud')
MITO_PREFIXES = ('MT-',)
RIBO_PREFIXES = ('RPS', 'RPL', 'MRPS', 'MRPL')


# --- images --- #

def to_uint8_rgb(img: np.ndarray) -> np.ndarray:
    """Convert any 2D/3D image array to uint8 with 1 or 3 channels."""
    img = np.asarray(img)
    if img.ndim == 3 and img.shape[0] in (3, 4) and img.shape[-1] not in (3, 4):
        img = np.moveaxis(img, 0, -1)  # channels-first tiff
    if img.ndim == 3 and img.shape[-1] == 4:
        img = img[..., :3]
    if img.ndim == 3 and img.shape[-1] == 1:
        img = img[..., 0]
    if img.dtype != np.uint8:
        img = img.astype(np.float64)
        vmax = img.max() if img.size else 1.0
        if vmax <= 1.0:  # float images in [0, 1] (e.g. scanpy hires images)
            img = img * 255.0
        elif vmax > 255:
            img = img / vmax * 255.0
        img = np.clip(np.round(img), 0, 255).astype(np.uint8)
    return np.ascontiguousarray(img)


def apply_image_transform(img: np.ndarray, transform: str | None) -> np.ndarray:
    """Orientation fixes for images that do not match the spot coordinates."""
    transform = transform or 'none'
    if transform not in IMAGE_TRANSFORMS:
        raise ValueError(f'Unknown image transform {transform!r}; choose from {IMAGE_TRANSFORMS}')
    ops = {
        'none': lambda x: x,
        'transpose': lambda x: np.swapaxes(x, 0, 1),
        'rot90': lambda x: np.rot90(x, 1),
        'rot180': lambda x: np.rot90(x, 2),
        'rot270': lambda x: np.rot90(x, 3),
        'fliplr': lambda x: x[:, ::-1],
        'flipud': lambda x: x[::-1],
    }
    return np.ascontiguousarray(ops[transform](img))


def read_image(path: str, transform: str | None = None) -> np.ndarray:
    """Read an image (tif/tiff/ndpi/svs via tifffile, npy, anything PIL can open) as uint8 RGB."""
    path = str(path)
    lower = path.lower()
    if lower.endswith(('.tif', '.tiff', '.ndpi', '.svs', '.btf')):
        import tifffile
        img = tifffile.imread(path)  # full-resolution level
    elif lower.endswith('.npy'):
        img = np.load(path)
    else:
        img = np.asarray(Image.open(path).convert('RGB'))
    return apply_image_transform(to_uint8_rgb(img), transform)


def resize_image(img: np.ndarray, factor: float) -> np.ndarray:
    if factor == 1:
        return img
    h, w = img.shape[:2]
    new = (max(1, int(round(w * factor))), max(1, int(round(h * factor))))
    resample = Image.Resampling.LANCZOS if factor < 1 else Image.Resampling.BICUBIC
    return np.asarray(Image.fromarray(img).resize(new, resample))


# --- AnnData spatial metadata --- #

def spatial_library(adata) -> dict | None:
    spatial = adata.uns.get('spatial')
    if not spatial:
        return None
    return spatial[list(spatial.keys())[0]]


def scalefactors(adata) -> dict:
    lib = spatial_library(adata)
    return dict(lib.get('scalefactors', {})) if lib else {}


def embedded_image(adata, prefer: tuple[str, ...] = ('hires', 'lowres')) -> tuple[np.ndarray, float, str] | None:
    lib = spatial_library(adata)
    if not lib or 'images' not in lib:
        return None
    sf = lib.get('scalefactors', {})
    for key in prefer:
        if key in lib['images'] and f'tissue_{key}_scalef' in sf:
            return to_uint8_rgb(lib['images'][key]), float(sf[f'tissue_{key}_scalef']), key
    return None


def estimate_fullres_mpp(adata) -> float | None:
    """Microns per full-resolution pixel from the Visium spot diameter (55 um)."""
    d = scalefactors(adata).get('spot_diameter_fullres')
    return VISIUM_SPOT_DIAMETER_UM / float(d) if d else None


def load_sample_image(adata, image_path: str | None = None, image_scale: float | None = None,
                      image_transform: str | None = None) -> tuple[np.ndarray, float, str]:
    """Return ``(image, scale, source)``; ``scale`` maps ``obsm['spatial']`` to image pixels."""
    if image_path:
        img = read_image(image_path, image_transform)
        return img, float(image_scale) if image_scale else 1.0, 'fullres'
    emb = embedded_image(adata)
    if emb is None:
        raise ValueError('No image: provide an `image` path in the samplesheet or an AnnData with '
                         '`uns["spatial"][<library>]["images"]["hires"]` and its scale factors.')
    img, scale, key = emb
    return apply_image_transform(img, image_transform), scale, key


def spot_centers_rc(adata, scale: float) -> np.ndarray:
    """Spot centres as integer (row, col) image coordinates."""
    xy = np.asarray(adata.obsm['spatial'], dtype=float)[:, :2]
    return np.round(xy[:, ::-1] * scale).astype(np.int64)


def resolve_patchsize(patchsize, adata, scale: float, min_size: int = 4) -> int:
    """Patch size in image pixels. ``patchsize`` is in full-resolution pixels or ``'spot'``."""
    if patchsize in (None, 'spot', 'auto'):
        d = scalefactors(adata).get('spot_diameter_fullres')
        if not d:
            raise ValueError('`patchsize: spot` needs `spot_diameter_fullres` in the AnnData scale factors.')
        patchsize = float(d)
    return max(min_size, int(round(float(patchsize) * scale)))


def in_bounds(centers_rc: np.ndarray, shape: tuple[int, ...], patchsize: int) -> np.ndarray:
    """Spots whose whole patch lies inside the image."""
    half = patchsize // 2
    r, c = centers_rc[:, 0], centers_rc[:, 1]
    return (r - half >= 0) & (c - half >= 0) & (r - half + patchsize <= shape[0]) & (c - half + patchsize <= shape[1])


def otsu_tissue_mask(img: np.ndarray, blur: int = 0, method: str = 'auto', clean: bool = True) -> np.ndarray:
    """Tissue mask of a bright-field image.

    * ``saturation``: Otsu threshold of the HSV saturation (stained tissue is coloured, glass is
      grey/white; robust to pale tissue such as necrosis) - the default for colour images;
    * ``gray``: tissue darker than the Otsu threshold of the grey levels (paper default,
      used for grayscale images).

    ``clean`` closes gaps in textured tissue, fills holes and removes small specks.
    """
    from skimage.filters import threshold_otsu
    color = img.ndim == 3 and img.shape[-1] >= 3
    if method == 'auto':
        method = 'saturation' if color else 'gray'
    if method == 'saturation':
        if not color:
            raise ValueError('saturation tissue mask needs a colour image')
        rgb = img[..., :3].astype(np.float32)
        mx, mn = rgb.max(axis=2), rgb.min(axis=2)
        chan = np.where(mx > 0, (mx - mn) / np.maximum(mx, 1e-6), 0.0)
        darker = False
    elif method == 'gray':
        chan = img.mean(axis=2) if img.ndim == 3 else img.astype(float)
        darker = True
    else:
        raise ValueError(f'Unknown tissue mask method {method!r}')
    from scipy import ndimage
    if blur:
        chan = ndimage.uniform_filter(chan, size=blur)
    if np.ptp(chan) == 0:
        return np.zeros(chan.shape, dtype=bool)
    thr = threshold_otsu(chan)
    mask = chan < thr if darker else chan > thr
    if clean:
        # close texture gaps (e.g. bright nuclei-free pixels), fill holes, drop specks
        r = max(1, int(round(min(mask.shape) / 200)))
        st = ndimage.iterate_structure(ndimage.generate_binary_structure(2, 1), r)
        mask = ndimage.binary_fill_holes(ndimage.binary_closing(mask, st, iterations=2))
        lab, n = ndimage.label(mask)
        if n > 1:
            sizes = ndimage.sum(mask, lab, index=np.arange(1, n + 1))
            mask = np.isin(lab, 1 + np.flatnonzero(sizes >= max(16, 1e-4 * mask.size)))
    return mask


def spots_in_tissue(img: np.ndarray, centers_rc: np.ndarray, blur: int = 5) -> np.ndarray:
    mask = otsu_tissue_mask(img, blur=blur)
    r = np.clip(centers_rc[:, 0], 0, mask.shape[0] - 1)
    c = np.clip(centers_rc[:, 1], 0, mask.shape[1] - 1)
    return mask[r, c]


# --- expression helpers --- #

def dense(X) -> np.ndarray:
    import scipy.sparse as sp
    return X.toarray() if sp.issparse(X) else np.asarray(X)


def gene_expression_view(adata, feature_type: str | None = 'Gene Expression'):
    """Columns of ``X`` that are genes (GBMSpace AnnDatas mix several modalities in X)."""
    if feature_type and 'feature_types' in adata.var:
        keep = (adata.var['feature_types'] == feature_type).to_numpy()
        if keep.any():
            return adata[:, keep]
    return adata


def mito_ribo_mask(var_names, mito_prefixes=MITO_PREFIXES, ribo_prefixes=RIBO_PREFIXES) -> tuple[np.ndarray, np.ndarray]:
    up = pd.Index(var_names).astype(str).str.upper()
    mito = up.str.startswith(tuple(p.upper() for p in mito_prefixes)) if mito_prefixes else np.zeros(len(up), bool)
    ribo = up.str.startswith(tuple(p.upper() for p in ribo_prefixes)) if ribo_prefixes else np.zeros(len(up), bool)
    return np.asarray(mito), np.asarray(ribo)


def looks_like_counts(X, n_check: int = 2000) -> bool:
    """True if a sample of the non-zero values are all integers (raw counts)."""
    import scipy.sparse as sp
    vals = X.data if sp.issparse(X) else np.asarray(X).ravel()
    vals = vals[vals != 0][:n_check]
    return vals.size > 0 and bool(np.all(np.abs(vals - np.round(vals)) < 1e-6)) and bool(np.all(vals >= 0))


def normalize_log1p(adata, target_sum: float = 1e4, mode: str = 'auto'):
    """CP10k + log1p (in place) when ``mode`` is ``'true'`` or ``'auto'`` and X looks like raw counts."""
    import scanpy as sc
    do = mode is True or str(mode).lower() == 'true' or (str(mode).lower() == 'auto' and looks_like_counts(adata.X))
    if do:
        sc.pp.normalize_total(adata, target_sum=target_sum)
        sc.pp.log1p(adata)
    adata.uns['expression_normalized_by_pipeline'] = bool(do)
    return adata


# --- samplesheet --- #

SAMPLESHEET_COLUMNS = ('sample', 'adata', 'image', 'role', 'group', 'mpp', 'image_scale',
                       'image_transform', 'reference_image')
ROLES = ('train', 'test', 'predict')


def read_samplesheet(path: str) -> pd.DataFrame:
    sep = '\t' if str(path).endswith(('.tsv', '.txt')) else ','
    df = pd.read_csv(path, sep=sep, dtype=str).fillna('')
    if 'sample' not in df:
        raise ValueError('The samplesheet needs a `sample` column.')
    for col in SAMPLESHEET_COLUMNS:
        if col not in df:
            df[col] = ''
    df['role'] = df['role'].replace('', 'train').str.lower()
    bad = set(df['role']) - set(ROLES)
    if bad:
        raise ValueError(f'Unknown roles {bad}; use one of {ROLES}.')
    if df['sample'].duplicated().any():
        raise ValueError(f'Duplicated sample ids: {df["sample"][df["sample"].duplicated()].tolist()}')
    missing = df[(df['adata'] == '') & (df['image'] == '')]
    if len(missing):
        raise ValueError(f'Samples without `adata` and `image`: {missing["sample"].tolist()}')
    return df


def safe_name(name: str) -> str:
    return re.sub(r'[^A-Za-z0-9._-]+', '_', str(name)).strip('_') or 'x'


def file_stem(path: str) -> str:
    base = os.path.basename(str(path))
    for ext in ('.features.h5ad', '.h5ad', '.npz', '.npy', '.json'):
        if base.endswith(ext):
            return base[: -len(ext)]
    return os.path.splitext(base)[0]
