#!/usr/bin/env python3

import os
import re
import ast

import fire
import numpy as np
import pandas as pd
import tifffile as tf
from PIL import Image


Image.MAX_IMAGE_PIXELS = None

PIL_EXTENSIONS = ('.jpeg', '.jpg', '.png')
TIFFFILE_EXTENSIONS = ('.tif', '.tiff', '.ndpi')
NUMPY_EXTENSIONS = ('.npy',)

# label value reserved for the background (masked out area) in label images
BACKGROUND_LABEL = 0

# TODO: add zarr support


def read_img(path: str) -> np.ndarray:
    """
    Generic image reading function.
    """
    path = str(path)
    path_lower = path.lower()

    if path_lower.endswith(PIL_EXTENSIONS):
        return np.asarray(Image.open(path))

    if path_lower.endswith(TIFFFILE_EXTENSIONS):
        return tf.imread(path)  # returns numpy array

    if path_lower.endswith(NUMPY_EXTENSIONS):
        return np.load(path)

    # use PIL as a fallback to read an unknown image format
    ext = os.path.splitext(path)[1]
    try:
        return np.asarray(Image.open(path))
    except Exception as e:
        raise ValueError(f'Image format {ext} is not supported: {repr(e)}')


def convert_to_proper_type(val: str):
    """Convert a string to a Python literal if possible, otherwise return it unchanged."""
    try:
        return ast.literal_eval(val)
    except (ValueError, SyntaxError, TypeError):
        return val


# unquoted identifiers (e.g. `k_means`, `diag`, `true`) that must be quoted
# before the string can be evaluated as a Python literal. Identifiers that are
# already quoted or are part of a number (e.g. the `E` in `1.0E-5`) are skipped.
_UNQUOTED_WORD = re.compile(r"(?<![\w'\".-])[A-Za-z_](?:[\w.-]*\w)?(?![\w'\"])")
# booleans and nulls coming from the YAML/Groovy config (quoted at this point).
# NOTE: params may arrive already quoted when `fire` pre-parses the CLI argument.
_QUOTED_LITERAL = re.compile(r"'(true|false|null|None)'", flags=re.IGNORECASE)
_LITERALS = {'true': 'True', 'false': 'False', 'null': 'None', 'none': 'None'}


def _quote_word(match: re.Match) -> str:
    return f"'{match.group(0)}'"


def _literal(match: re.Match) -> str:
    return _LITERALS[match.group(1).lower()]


def parse_params_str(params_str: str) -> dict:
    """
    Parse a Groovy-style list of `[name, value]` pairs into a dict.

    Input example:
    params_str = "[[param_1, 10], [method, k_means], [radii, [1, 2]], [flag, true]]"
    """
    params_str = str(params_str)
    quoted = _UNQUOTED_WORD.sub(_quote_word, params_str)
    quoted = _QUOTED_LITERAL.sub(_literal, quoted)

    params_list = convert_to_proper_type(quoted)
    if isinstance(params_list, str):
        raise ValueError(f'Could not parse parameters string: {params_str!r}')

    return {param_name: param_val for param_name, param_val in params_list}


# === Jaccard score calculation utils === #

def load_and_resize(gt_path: str, patch_labels_path: str) -> tuple[np.ndarray, np.ndarray]:
    """Load predicted patch labels and ground truth resized to the patch grid.

    Nearest-neighbour resampling is used so that no new (interpolated) labels
    appear in the resized ground truth.
    """
    gt = read_img(gt_path)
    pred = read_img(patch_labels_path)

    target_shape = (pred.shape[1], pred.shape[0])
    gt_np = np.asarray(Image.fromarray(gt).resize(target_shape, Image.Resampling.NEAREST))
    return pred, gt_np


def pairwise_jaccard(gt_res: np.ndarray, pred: np.ndarray,
                     gt_lbls: np.ndarray, pred_lbls: np.ndarray) -> np.ndarray:
    """Jaccard index for every (gt label, pred label) pair.

    Computed from a single contingency table instead of one pass over the image
    per label pair.
    """
    gt_flat = gt_res.ravel()
    pred_flat = pred.ravel()

    gt_idx = np.searchsorted(gt_lbls, gt_flat)
    gt_valid = (gt_idx < len(gt_lbls)) & (gt_lbls[np.minimum(gt_idx, len(gt_lbls) - 1)] == gt_flat)
    pred_idx = np.searchsorted(pred_lbls, pred_flat)
    pred_valid = (pred_idx < len(pred_lbls)) & (pred_lbls[np.minimum(pred_idx, len(pred_lbls) - 1)] == pred_flat)

    both = gt_valid & pred_valid
    intersection = np.zeros((len(gt_lbls), len(pred_lbls)), dtype=np.int64)
    np.add.at(intersection, (gt_idx[both], pred_idx[both]), 1)

    gt_counts = np.bincount(gt_idx[gt_valid], minlength=len(gt_lbls))
    pred_counts = np.bincount(pred_idx[pred_valid], minlength=len(pred_lbls))
    union = gt_counts[:, None] + pred_counts[None, :] - intersection

    with np.errstate(divide='ignore', invalid='ignore'):
        jacc = np.where(union > 0, intersection / union, 0.0)
    return jacc


def make_pair_jacc(gt_res: np.ndarray, pred: np.ndarray, savefile: str | None = None) -> pd.DataFrame:
    """Table of Jaccard scores between every ground truth class and predicted cluster.

    The background label (0) is excluded from both the ground truth and the prediction.
    """
    gt_lbls = np.unique(gt_res)
    pred_lbls = np.unique(pred)
    gt_lbls = gt_lbls[gt_lbls != BACKGROUND_LABEL]
    pred_lbls = pred_lbls[pred_lbls != BACKGROUND_LABEL]

    jacc = np.round(pairwise_jaccard(gt_res, pred, gt_lbls, pred_lbls), 3)

    df = pd.DataFrame(jacc,
                      index=[f'gt_{lbl}' for lbl in gt_lbls],
                      columns=[f'pd_{lbl}' for lbl in pred_lbls])

    if savefile:
        df.to_csv(savefile)
    return df


def greedy_max_matching(df: pd.DataFrame) -> pd.DataFrame:
    """Greedily match rows (gt) to columns (pd) by repeatedly taking the largest score.

    Each step picks the maximum remaining value (ties resolved column-first, then row),
    records the pair and removes its row and column.
    """
    values = df.to_numpy(dtype=float)
    rows = list(df.index)
    cols = list(df.columns)
    row_alive = np.ones(len(rows), dtype=bool)
    col_alive = np.ones(len(cols), dtype=bool)

    matches = []
    for _ in range(min(values.shape)):
        sub = values[np.ix_(row_alive, col_alive)]
        alive_rows = np.flatnonzero(row_alive)
        alive_cols = np.flatnonzero(col_alive)
        # column-major argmax reproduces the "first column, then first row" tie-breaking
        flat_idx = int(np.argmax(sub.T))
        c, r = divmod(flat_idx, sub.shape[0])
        ri, ci = alive_rows[r], alive_cols[c]
        matches.append([rows[ri], cols[ci], values[ri, ci]])
        row_alive[ri] = False
        col_alive[ci] = False

    return pd.DataFrame(matches, columns=['gt', 'pd', 'max_Jacc'])


def run_paiwise_max_jacc(gt_path: str,
                         patch_labels_path: str,
                         savefile_all_pairs: str = 'all_pairs_jacc.csv',
                         savefile_max_pairs: str = 'pairs_max_jacc.csv') -> None:
    """
    Calculate pairwise greedy cluster matching based off Jaccard scores between classes/clusters.

    Parameters
    ----------
    gt_path : str
        Ground truth (annotation) path.

    patch_labels_path : str
        Path to the clustering result.

    savefile_all_pairs : str
        Where to save the csv with Jaccard scores for all class/cluster pairs.

    savefile_max_pairs : str
        Where to save the csv with greedily matched pairs.
    """
    pred, gt_res = load_and_resize(gt_path, patch_labels_path)

    df = make_pair_jacc(gt_res, pred, savefile=savefile_all_pairs)
    greedy_max_matching(df).to_csv(savefile_max_pairs)


# === Unsupervised labels remapping utils === #

def get_class_remapping(pairs_max_jaccard_csv_path: str) -> dict:
    """Return dict pred to true class labels.
    """
    dat = pd.read_csv(pairs_max_jaccard_csv_path)
    res = dict()
    for gt, pd_lbl, score in dat[['gt', 'pd', 'max_Jacc']].itertuples(index=False):
        res[pd_lbl.split('_')[-1]] = (gt.split('_')[-1], score)
    return res


def remap_patchimg(patch_img: np.ndarray, class_remapping_dict: dict) -> np.ndarray:
    """Remap predicted labels based on highest Jaccard score with the annotations (ground truth).

    Labels absent from the remapping dict are set to 0 (background).
    """
    res = np.zeros(shape=(patch_img.shape[0], patch_img.shape[1]), dtype=patch_img.dtype)

    for class_val in np.unique(patch_img):
        target = class_remapping_dict.get(str(class_val))
        if target is None:
            # skip labels that didn't get into the csv with the largest Jaccard scores between classes
            continue
        res[patch_img == class_val] = int(target[0])
    return res


if __name__ == '__main__':
    fire.Fire()
