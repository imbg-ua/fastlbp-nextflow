#!/usr/bin/env python3
"""
fastLBP feature-vector layout and histogram transforms.

Feature layout
--------------
fastLBP returns, for each patch, the concatenation of one *sub-histogram* per
(channel, radius) pair, **channel-major**::

    [ ch0 r1 | ch0 r2 | ... | ch0 rN | ch1 r1 | ... | ch2 rN ]

Each sub-histogram has ``npoints + 2`` bins: bins ``0..npoints`` count *uniform*
patterns by their number of "1" bits and bin ``npoints + 1`` counts non-uniform
patterns. For radii 1..5 (npoints 7, 13, 19, 26, 32) that is 107 features per
channel and 321 for an RGB image.

Adapted from ``paper_2026/paper_utils/lbp_features.py`` (fastLBP-sandbox).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Callable, Iterable, Sequence

import numpy as np


# --- radii progressions --- #

#: Radii progressions evaluated in the fastLBP paper. Index ``i`` starts at 0.
RADII_FORMULAS: dict[str, Callable[[int], int]] = {
    'linear_a1_b5': lambda i: round(1 + 5 * float(i)),
    'power_a1_b1_c2': lambda i: round(1 + 1 * float(i) ** 2),
    'exp_a1.499_b1.327': lambda i: round(1.499 * 1.327 ** float(i)),
}

DEFAULT_RADII: list[int] = [1, 2, 3, 4, 5]


def get_radii_up_to(max_radius: int, idx_to_radius: Callable[[int], int]) -> list[int]:
    radii, i = [], 0
    while (radius := idx_to_radius(i)) <= max_radius:
        if not radii or radius != radii[-1]:
            radii.append(radius)
        i += 1
    return radii


def resolve_radii(radii: str | Sequence[int] | None, max_radius: int = 45) -> list[int]:
    """``None``/``'default'`` -> 1..5, a formula name -> its progression, a list -> itself."""
    if radii is None or radii == 'default':
        return list(DEFAULT_RADII)
    if isinstance(radii, str):
        if radii not in RADII_FORMULAS:
            raise ValueError(f'Unknown radii formula {radii!r}; choose from {["default", *RADII_FORMULAS]} '
                             f'or pass an explicit list of radii.')
        return get_radii_up_to(max_radius, RADII_FORMULAS[radii])
    return [int(r) for r in radii]


def get_p_for_r(radii: Iterable[float]) -> np.ndarray:
    """Same rule as ``fastlbp.get_p_for_r``: ``ceil(2*pi*r)``."""
    return np.ceil(2 * np.pi * np.asarray(list(radii), dtype=float)).astype(int)


# --- layout --- #

@dataclass(frozen=True)
class SubHist:
    channel: int
    radius: float
    npoints: int
    start: int

    @property
    def stop(self) -> int:
        return self.start + self.npoints + 2


def layout_from_params(nchannels: int, radii: Sequence[float],
                       npoints: Sequence[int] | None = None) -> list[SubHist]:
    """Channel-major layout computed from the fastLBP parameters."""
    if npoints is None:
        npoints = get_p_for_r(radii)
    layout, offset = [], 0
    for ch in range(nchannels):
        for r, p in zip(radii, npoints):
            layout.append(SubHist(ch, float(r), int(p), offset))
            offset += int(p) + 2
    return layout


def layout_to_records(layout: Sequence[SubHist]) -> list[dict]:
    return [asdict(s) for s in layout]


def layout_from_records(records: Sequence[dict]) -> list[SubHist]:
    return [SubHist(int(r['channel']), float(r['radius']), int(r['npoints']), int(r['start'])) for r in records]


def n_features(layout: Sequence[SubHist]) -> int:
    return max(s.stop for s in layout)


def pattern_name(bin_idx: int, npoints: int) -> str:
    """Human readable meaning of a uniform LBP bin.

    A neighbour is set to 1 when it is >= the centre pixel. The bin value of a
    uniform pattern is its number of 1 bits.
    """
    if bin_idx == npoints + 1:
        return 'non-uniform (noisy texture)'
    if bin_idx == 0:
        return 'bright spot (centre brighter than all neighbours)'
    if bin_idx == npoints:
        return 'dark spot / flat area (no neighbour darker than centre)'
    frac = bin_idx / npoints
    if frac < 0.3:
        return 'bright corner / line end'
    if frac > 0.7:
        return 'dark corner / concavity'
    return 'edge'


PATTERN_SHORT = {
    'bright spot (centre brighter than all neighbours)': 'bright spot',
    'bright corner / line end': 'bright corner',
    'edge': 'edge',
    'dark corner / concavity': 'dark corner',
    'dark spot / flat area (no neighbour darker than centre)': 'dark spot / flat',
    'non-uniform (noisy texture)': 'non-uniform',
}
PATTERN_ORDER = list(PATTERN_SHORT.values())


def feature_details(layout: Sequence[SubHist], channel_names: Sequence[str] | None = None) -> list[dict]:
    """One record per feature: index, channel, radius, npoints, bin and pattern description."""
    out = []
    for s in sorted(layout, key=lambda x: x.start):
        ch_name = channel_names[s.channel] if channel_names and s.channel < len(channel_names) else f'ch{s.channel}'
        for b in range(s.npoints + 2):
            out.append({'feature': s.start + b, 'channel': s.channel, 'channel_name': ch_name,
                        'radius': s.radius, 'npoints': s.npoints, 'bin': b,
                        'pattern': pattern_name(b, s.npoints),
                        'pattern_short': PATTERN_SHORT[pattern_name(b, s.npoints)]})
    return out


# --- transforms --- #

TRANSFORMS = ('none', 'clr', 'per_hist_normalised', 'hellinger', 'log1p')


def clr_transform(X: np.ndarray, pseudocount: float = 1) -> np.ndarray:
    """Centred log-ratio transform (rows = samples)."""
    X = np.asarray(X, dtype=float) + pseudocount
    X = X / X.sum(axis=1, keepdims=True)
    log_x = np.log(X)
    return log_x - log_x.mean(axis=1, keepdims=True)


def per_subhist_normalise(X: np.ndarray, layout: Sequence[SubHist],
                          include_last_subhist: bool = True) -> np.ndarray:
    """L1-normalise every (channel, radius) sub-histogram to a probability vector.

    ``include_last_subhist=False`` reproduces the behaviour of the published fastLBP
    paper models, which left the *last* sub-histogram as zeros. Use it only to apply
    models trained that way.
    """
    X = np.asarray(X, dtype=float)
    out = np.zeros_like(X, dtype=np.float32)
    subs = sorted(layout, key=lambda s: s.start)
    if not include_last_subhist:
        subs = subs[:-1]
    for s in subs:
        sub = X[:, s.start:s.stop]
        sums = sub.sum(axis=1, keepdims=True)
        out[:, s.start:s.stop] = sub / np.where(sums == 0, 1, sums)
    return out


def hellinger_transform(X: np.ndarray, layout: Sequence[SubHist], include_last_subhist: bool = True) -> np.ndarray:
    """Per-sub-histogram L1 normalisation followed by ``sqrt`` (Hellinger embedding)."""
    return np.sqrt(per_subhist_normalise(X, layout, include_last_subhist))


def apply_transform(X: np.ndarray, transform: str, layout: Sequence[SubHist] | None = None,
                    include_last_subhist: bool = True, clr_pseudocount: float = 1) -> np.ndarray:
    X = np.asarray(X)
    if transform in ('none', 'raw', None):
        return X.astype(np.float32, copy=False)
    if transform == 'log1p':
        return np.log1p(np.clip(X, 0, None)).astype(np.float32)
    if transform == 'clr':
        if np.any(X < 0):
            raise ValueError('CLR transform needs non-negative features (histograms/counts).')
        return clr_transform(X, clr_pseudocount).astype(np.float32)
    if layout is None:
        raise ValueError(f'Transform {transform!r} needs a histogram feature layout '
                         f'(only available for LBP-like extractors).')
    if transform == 'per_hist_normalised':
        return per_subhist_normalise(X, layout, include_last_subhist)
    if transform == 'hellinger':
        return hellinger_transform(X, layout, include_last_subhist)
    raise ValueError(f'Unknown transform {transform!r}; choose from {TRANSFORMS}')


def default_transform(has_layout: bool) -> str:
    return 'hellinger' if has_layout else 'none'


# --- sub-selection --- #

def mask_up_to_radius(layout: Sequence[SubHist], max_radius: float) -> np.ndarray:
    """Boolean mask selecting every channel's sub-histograms with ``radius <= max_radius``."""
    mask = np.zeros(n_features(layout), dtype=bool)
    for s in layout:
        if s.radius <= max_radius:
            mask[s.start:s.stop] = True
    return mask
