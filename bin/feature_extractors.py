#!/usr/bin/env python3
"""
Pluggable patch feature extractors.

Every extractor turns image patches into fixed-length feature vectors:

* ``extract_patches(img, centers_rc, patchsize)`` -> ``(n_patches, n_features)``,
  one patch of ``patchsize`` x ``patchsize`` pixels centred on each ``(row, col)``;
* ``extract_dense(img, patchsize)`` -> ``(img_h // patchsize, img_w // patchsize, n_features)``,
  non-overlapping grid used to predict whole-slide maps;
* ``metadata()`` -> JSON-serialisable description stored next to the features (and in
  trained models, so that new images are processed exactly like the training data).

Available extractors (``name`` in the extractor spec):

==================  ==========================================================================
``fastlbp``         multi-radius, multi-channel uniform LBP histograms (fastLBP, default).
                    Keeps raw LBP code maps on request for pixel-level interpretation.
``skimage_lbp``     the same LBP histograms computed with scikit-image (no fastLBP needed).
``glcm``            grey-level co-occurrence (Haralick-style) texture statistics.
``color_stats``     per-channel intensity statistics (a cheap morphology-agnostic baseline).
``timm``            any deep model from ``timm`` / the Hugging Face hub (``model: resnet50``,
                    ``model: hf-hub:bioptimus/H-optimus-0``, ...). Needs torch + timm.
``custom``          a user function ``path/to/module.py:function`` mapping a batch of patches
                    ``(n, h, w, c) uint8`` to ``(n, d)`` features.
``precomputed``     embeddings already stored in ``adata.obsm[<key>]`` (no image needed;
                    cannot be used to predict on new images).
==================  ==========================================================================
"""

from __future__ import annotations

import importlib.util
import os
import tempfile

import numpy as np

import lbp_layout as ll


def _crop(img: np.ndarray, center_rc, patchsize: int) -> np.ndarray:
    """``patchsize`` x ``patchsize`` crop centred on ``center_rc`` (reflect-padded at borders)."""
    half = patchsize // 2
    r0, c0 = int(center_rc[0]) - half, int(center_rc[1]) - half
    r1, c1 = r0 + patchsize, c0 + patchsize
    h, w = img.shape[:2]
    if r0 >= 0 and c0 >= 0 and r1 <= h and c1 <= w:
        return img[r0:r1, c0:c1]
    pad = [(max(0, -r0), max(0, r1 - h)), (max(0, -c0), max(0, c1 - w))] + [(0, 0)] * (img.ndim - 2)
    sub = img[max(0, r0):min(h, r1), max(0, c0):min(w, c1)]
    mode = 'reflect' if min(sub.shape[:2]) > 1 else 'edge'
    return np.pad(sub, pad, mode=mode)


def dense_grid_centers(shape: tuple[int, ...], patchsize: int) -> np.ndarray:
    """Centres of the non-overlapping ``patchsize`` grid (same tiling as fastLBP dense mode)."""
    gh, gw = shape[0] // patchsize, shape[1] // patchsize
    rr, cc = np.meshgrid(np.arange(gh), np.arange(gw), indexing='ij')
    return np.stack([rr.ravel() * patchsize + patchsize // 2, cc.ravel() * patchsize + patchsize // 2], axis=1)


class FeatureExtractor:
    name = 'base'
    #: features are concatenated histograms with a fastLBP layout (enables histogram transforms)
    has_layout = False
    #: can return per-pixel LBP code maps (pixel-level interpretation)
    supports_code_maps = False
    batch_size = 256

    def __init__(self, **params):
        self.params = params

    # -- to implement -- #
    def extract_batch(self, patches: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    # -- generic implementations -- #
    def extract_patches(self, img: np.ndarray, centers_rc: np.ndarray, patchsize: int) -> np.ndarray:
        out = []
        for i in range(0, len(centers_rc), self.batch_size):
            batch = np.stack([_crop(img, c, patchsize) for c in centers_rc[i:i + self.batch_size]])
            out.append(np.asarray(self.extract_batch(batch), dtype=np.float32))
        return np.concatenate(out, axis=0) if out else np.zeros((0, 0), np.float32)

    def extract_dense(self, img: np.ndarray, patchsize: int) -> np.ndarray:
        gh, gw = img.shape[0] // patchsize, img.shape[1] // patchsize
        feats = self.extract_patches(img, dense_grid_centers(img.shape, patchsize), patchsize)
        return feats.reshape(gh, gw, -1)

    def layout(self, nchannels: int) -> list[ll.SubHist] | None:
        return None

    def feature_names(self, nchannels: int, n_features: int) -> list[str]:
        layout = self.layout(nchannels)
        if layout:
            return [f'{d["channel_name"]}_r{d["radius"]:g}_p{d["npoints"]}_bin{d["bin"]}'
                    for d in ll.feature_details(layout, channel_names(nchannels))]
        return [f'{self.name}_{i}' for i in range(n_features)]

    def metadata(self, nchannels: int = 3) -> dict:
        layout = self.layout(nchannels)
        return {
            'name': self.name,
            'params': {k: v for k, v in self.params.items()},
            'has_layout': bool(layout),
            'layout': ll.layout_to_records(layout) if layout else None,
            'supports_code_maps': self.supports_code_maps,
        }


def channel_names(nchannels: int) -> list[str]:
    if nchannels == 3:
        return ['R', 'G', 'B']
    if nchannels == 1:
        return ['gray']
    return [f'ch{i}' for i in range(nchannels)]


# --- LBP extractors --- #

class _LBPBase(FeatureExtractor):
    has_layout = True

    def __init__(self, radii='default', npoints=None, max_radius: int = 45, **params):
        super().__init__(radii=radii, npoints=npoints, max_radius=max_radius, **params)
        self.radii = ll.resolve_radii(radii, max_radius)
        self.npoints = [int(p) for p in (npoints if npoints else ll.get_p_for_r(self.radii))]
        if len(self.npoints) != len(self.radii):
            raise ValueError('`npoints` must have the same length as `radii`.')
        self.params.update(radii=self.radii, npoints=self.npoints)

    def layout(self, nchannels: int) -> list[ll.SubHist]:
        return ll.layout_from_params(nchannels, self.radii, self.npoints)


class FastLBPExtractor(_LBPBase):
    """fastLBP (https://pypi.org/project/fastlbp/) uniform LBP histograms."""
    name = 'fastlbp'
    supports_code_maps = True

    def __init__(self, ncpus: int = 1, dense_backend: str = 'cpu', chunksize: int = 20, **params):
        super().__init__(**params)
        self.ncpus = int(ncpus)
        self.dense_backend = dense_backend
        self.chunksize = int(chunksize)
        self.params.update(dense_backend=dense_backend)

    @staticmethod
    def _fastlbp():
        import fastlbp
        return fastlbp

    def extract_patches(self, img, centers_rc, patchsize):
        fl = self._fastlbp()
        if len(centers_rc) == 0:
            return np.zeros((0, ll.n_features(self.layout(_nch(img)))), np.float32)
        coords = [tuple(map(int, c)) for c in centers_rc]
        feats, _ = fl.run_patch_fastlbp(img, coords, self.radii, self.npoints, int(patchsize),
                                        ncpus=self.ncpus, verbosity=0)
        return np.asarray(feats, dtype=np.float32)

    def code_maps(self, img, centers_rc, patchsize) -> list[dict[tuple[int, float], np.ndarray]]:
        """Raw LBP code maps: for each centre a ``{(channel, radius): (patchsize, patchsize) codes}`` dict.

        Bin ``b`` of the (channel, radius) sub-histogram counts the pixels with code ``b``.
        """
        import pandas as pd
        fl = self._fastlbp()
        coords = [tuple(map(int, c)) for c in centers_rc]
        with tempfile.TemporaryDirectory() as tmp:
            jobs_csv = os.path.join(tmp, 'jobs.csv')
            _, raw = fl.run_patch_fastlbp(img, coords, self.radii, self.npoints, int(patchsize),
                                          ncpus=self.ncpus, jobs_csv_savefile=jobs_csv,
                                          return_raw_features=True, verbosity=0)
            jobs = pd.read_csv(jobs_csv)
        out = [dict() for _ in coords]
        index = {c: i for i, c in enumerate(coords)}
        # raw code maps are returned in the order of the jobs table rows
        for row_idx, row in enumerate(jobs.itertuples(index=False)):
            center = tuple(int(v) for v in str(row.patch_center_coords).strip('()').split(','))
            out[index[center]][(int(row.channel), float(row.radius))] = np.asarray(raw[row_idx])
        return out

    def extract_dense(self, img, patchsize):
        fl = self._fastlbp()
        with tempfile.TemporaryDirectory() as tmp:
            savefile = os.path.join(tmp, 'dense_lbp.npy')
            kwargs = dict(savefile=savefile, overwrite_output=True, verbosity=0)
            if self.dense_backend == 'cuda':
                res = fl.run_cuda_fastlbp(img, self.radii, self.npoints, int(patchsize), **kwargs)
            elif self.dense_backend == 'chunked':
                res = fl.run_chunked_fastlbp(img, self.radii, self.npoints, int(patchsize), self.ncpus,
                                             chunksize=self.chunksize, **kwargs)
            else:
                res = fl.run_fastlbp(img, self.radii, self.npoints, int(patchsize), self.ncpus, **kwargs)
            path = getattr(res, 'output_abspath', savefile)
            return np.load(path).astype(np.float32)


class SkimageLBPExtractor(_LBPBase):
    """Uniform LBP histograms with scikit-image (same layout as fastLBP, slower)."""
    name = 'skimage_lbp'
    supports_code_maps = True

    def _codes(self, patch_channel_padded, p, r):
        from skimage.feature import local_binary_pattern
        return local_binary_pattern(patch_channel_padded, p, r, method='uniform').astype(np.int64)

    def code_maps(self, img, centers_rc, patchsize):
        pad = int(np.ceil(max(self.radii))) + 1
        out = []
        for c in centers_rc:
            big = _crop(img, c, patchsize + 2 * pad)
            big = big[..., None] if big.ndim == 2 else big
            maps = {}
            for ch in range(big.shape[-1]):
                for r, p in zip(self.radii, self.npoints):
                    maps[(ch, float(r))] = self._codes(big[..., ch], p, r)[pad:pad + patchsize, pad:pad + patchsize]
            out.append(maps)
        return out

    def extract_patches(self, img, centers_rc, patchsize):
        layout = self.layout(_nch(img))
        feats = np.zeros((len(centers_rc), ll.n_features(layout)), np.float32)
        for i, maps in enumerate(self.code_maps(img, centers_rc, patchsize)):
            for s in layout:
                feats[i, s.start:s.stop] = np.bincount(maps[(s.channel, s.radius)].ravel(), minlength=s.npoints + 2)
        return feats


# --- other classical extractors --- #

class GLCMExtractor(FeatureExtractor):
    """Grey-level co-occurrence matrix statistics, averaged over 4 directions."""
    name = 'glcm'
    PROPS = ('contrast', 'dissimilarity', 'homogeneity', 'energy', 'correlation', 'ASM')

    def __init__(self, distances=(1, 2, 4, 8), levels: int = 32, **params):
        super().__init__(distances=list(distances), levels=int(levels), **params)

    def extract_batch(self, patches):
        from skimage.feature import graycomatrix, graycoprops
        levels = self.params['levels']
        out = []
        for p in patches:
            gray = p.mean(axis=2) if p.ndim == 3 else p
            q = np.clip((gray.astype(np.float32) / 256.0 * levels).astype(np.uint8), 0, levels - 1)
            m = graycomatrix(q, distances=self.params['distances'], angles=[0, np.pi / 4, np.pi / 2, 3 * np.pi / 4],
                             levels=levels, symmetric=True, normed=True)
            out.append(np.concatenate([np.nan_to_num(graycoprops(m, prop).mean(axis=1)) for prop in self.PROPS]))
        return np.asarray(out)

    def feature_names(self, nchannels, n_features):
        return [f'glcm_{p}_d{d}' for p in self.PROPS for d in self.params['distances']]


class ColorStatsExtractor(FeatureExtractor):
    """Per-channel mean, std and percentiles (+ grayscale entropy)."""
    name = 'color_stats'
    QUANTILES = (5, 25, 50, 75, 95)

    def extract_batch(self, patches):
        x = patches.reshape(len(patches), -1, patches.shape[-1] if patches.ndim == 4 else 1).astype(np.float32)
        feats = [x.mean(axis=1), x.std(axis=1)] + [np.percentile(x, q, axis=1) for q in self.QUANTILES]
        gray = x.mean(axis=2).astype(np.uint8)
        ent = []
        for g in gray:
            h = np.bincount(g, minlength=256) / g.size
            ent.append(-(h[h > 0] * np.log2(h[h > 0])).sum())
        return np.concatenate(feats + [np.asarray(ent)[:, None]], axis=1)

    def feature_names(self, nchannels, n_features):
        chs = channel_names(nchannels)
        stats = ['mean', 'std'] + [f'q{q}' for q in self.QUANTILES]
        return [f'{s}_{c}' for s in stats for c in chs] + ['gray_entropy']


# --- deep learning extractors --- #

class TimmExtractor(FeatureExtractor):
    """Pooled embeddings of a ``timm`` model (ImageNet or pathology foundation models)."""
    name = 'timm'

    def __init__(self, model: str = 'resnet50', pretrained: bool = True, input_size: int | None = None,
                 batch_size: int = 64, device: str = 'auto', **params):
        super().__init__(model=model, pretrained=bool(pretrained), input_size=input_size,
                         batch_size=int(batch_size), device=device, **params)
        self.batch_size = int(batch_size)
        self._model = None

    def _load(self):
        if self._model is not None:
            return
        try:
            import timm
            import torch
        except ImportError as e:  # pragma: no cover - depends on the environment
            raise ImportError('The `timm` extractor needs `torch` and `timm` '
                              '(use the `deep` profile / envs/deep_features.yaml).') from e
        kwargs = {k: v for k, v in self.params.items()
                  if k not in ('model', 'pretrained', 'input_size', 'batch_size', 'device')}
        self._model = timm.create_model(self.params['model'], pretrained=self.params['pretrained'],
                                        num_classes=0, **kwargs).eval()
        cfg = timm.data.resolve_data_config({}, model=self._model)
        size = self.params['input_size'] or cfg['input_size'][-1]
        self._size = int(size)
        self._mean = torch.tensor(cfg['mean']).view(1, 3, 1, 1)
        self._std = torch.tensor(cfg['std']).view(1, 3, 1, 1)
        device = self.params['device']
        if device == 'auto':
            device = 'cuda' if torch.cuda.is_available() else 'cpu'
        self._device = device
        self._model.to(device)

    def extract_batch(self, patches):
        import torch
        import torch.nn.functional as F
        self._load()
        x = torch.from_numpy(np.asarray(patches)).float() / 255.0
        if x.ndim == 3:
            x = x[..., None].repeat(1, 1, 1, 3)
        x = x.permute(0, 3, 1, 2)
        x = F.interpolate(x, size=(self._size, self._size), mode='bilinear', align_corners=False)
        x = ((x - self._mean) / self._std).to(self._device)
        with torch.inference_mode():
            return self._model(x).float().cpu().numpy()


# --- user plugins --- #

class CustomExtractor(FeatureExtractor):
    """``function: path/to/file.py:func`` with ``func(patches_uint8_nhwc, **params) -> (n, d)``."""
    name = 'custom'

    def __init__(self, function: str, **params):
        super().__init__(function=function, **params)
        path, _, func = str(function).rpartition(':')
        if not path or not func:
            raise ValueError('Custom extractor `function` must look like `path/to/module.py:function_name`.')
        spec = importlib.util.spec_from_file_location('custom_feature_extractor', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self._func = getattr(module, func)
        self._kwargs = {k: v for k, v in params.items()}

    def extract_batch(self, patches):
        return self._func(patches, **self._kwargs)


class PrecomputedExtractor(FeatureExtractor):
    """Embeddings already stored in ``adata.obsm[key]`` (handled by the extraction script)."""
    name = 'precomputed'

    def __init__(self, key: str = 'X_embedding', **params):
        super().__init__(key=key, **params)

    def extract_patches(self, img, centers_rc, patchsize):
        raise ValueError('`precomputed` features are read from `adata.obsm` and cannot be computed '
                         'from images (e.g. to predict on new slides).')

    extract_dense = extract_patches


EXTRACTORS = {cls.name: cls for cls in (FastLBPExtractor, SkimageLBPExtractor, GLCMExtractor,
                                        ColorStatsExtractor, TimmExtractor, CustomExtractor,
                                        PrecomputedExtractor)}


def _nch(img) -> int:
    return 1 if img.ndim == 2 else img.shape[-1]


def get_extractor(spec: dict | str | None) -> FeatureExtractor:
    """Build an extractor from ``{'name': ..., **params}`` (or just a name)."""
    if spec is None:
        spec = {'name': 'fastlbp'}
    if isinstance(spec, str):
        spec = {'name': spec}
    spec = dict(spec)
    name = spec.pop('name', 'fastlbp')
    if name not in EXTRACTORS:
        raise ValueError(f'Unknown feature extractor {name!r}; available: {sorted(EXTRACTORS)}')
    return EXTRACTORS[name](**spec)


def extractor_from_metadata(meta: dict, **overrides) -> FeatureExtractor:
    params = dict(meta.get('params', {}))
    params.update({k: v for k, v in overrides.items() if v is not None})
    return get_extractor({'name': meta['name'], **params})
