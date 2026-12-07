import numpy as np
import pandas as pd
import pytest
from PIL import Image

import workflow_utils as ut


# --- reference implementation of the original (pre-refactoring) algorithm --- #

def _reference_pair_jacc(gt_res, pred):
    from sklearn.metrics import jaccard_score

    gt_lbls = np.unique(gt_res)
    pred_lbls = np.unique(pred)
    gt_lbls = gt_lbls[gt_lbls != 0]
    pred_lbls = pred_lbls[pred_lbls != 0]
    rows = []
    for gt_lbl in gt_lbls:
        gr_tr = np.where(gt_res == gt_lbl, 1, 0).astype(np.uint8)
        rows.append([round(jaccard_score(gr_tr, np.where(pred == p, 1, 0).astype(np.uint8),
                                         average='micro'), 3) for p in pred_lbls])
    return pd.DataFrame(rows, index=[f'gt_{g}' for g in gt_lbls],
                        columns=[f'pd_{p}' for p in pred_lbls])


def _reference_greedy(df):
    df = df.copy()
    out = []
    for _ in range(min(df.shape)):
        max_elem = df.max().max()
        found = next((ind, col) for col in df.columns for ind in df.index
                     if df.at[ind, col] == max_elem)
        out.append([found[0], found[1], max_elem])
        df = df.drop(columns=found[1]).drop(index=found[0])
    return pd.DataFrame(out, columns=['gt', 'pd', 'max_Jacc'])


# --- read_img --- #

@pytest.mark.parametrize('ext', ['.png', '.tif', '.npy', '.bmp'])
def test_read_img_roundtrip(tmp_path, ext):
    arr = (np.arange(48, dtype=np.uint8).reshape(6, 8))
    path = tmp_path / f'img{ext}'
    if ext == '.npy':
        np.save(path, arr)
    elif ext == '.tif':
        import tifffile
        tifffile.imwrite(path, arr)
    else:
        Image.fromarray(arr).save(path)
    np.testing.assert_array_equal(ut.read_img(str(path)), arr)


def test_read_img_unsupported(tmp_path):
    path = tmp_path / 'img.xyz'
    path.write_text('not an image')
    with pytest.raises(ValueError, match='not supported'):
        ut.read_img(str(path))


# --- params parsing --- #

@pytest.mark.parametrize('params_str, expected', [
    ('[[patchsize, 10], [radii, [1, 2]], [npoints, [8, 12]]]',
     {'patchsize': 10, 'radii': [1, 2], 'npoints': [8, 12]}),
    ('[[method, k_means], [n_clusters, 4], [random_state, 42]]',
     {'method': 'k_means', 'n_clusters': 4, 'random_state': 42}),
    ('[[method, gaussian_mixture], [covariance_type, diag], [tol, 0.005]]',
     {'method': 'gaussian_mixture', 'covariance_type': 'diag', 'tol': 0.005}),
    ('[[gen_min_span_tree, true], [flag, False], [x, null]]',
     {'gen_min_span_tree': True, 'flag': False, 'x': None}),
    ('[[tol, 1.0E-5], [min_dist, 0.0]]', {'tol': 1e-5, 'min_dist': 0.0}),
    ("[['method', 'pca'], ['flag', 'true']]", {'method': 'pca', 'flag': True}),
    ('[[metric, cosine-like], [name, a.b]]', {'metric': 'cosine-like', 'name': 'a.b'}),
])
def test_parse_params_str(params_str, expected):
    assert ut.parse_params_str(params_str) == expected


def test_parse_params_str_accepts_lists_preparsed_by_fire():
    # fire turns `[[method, pca], [flag, true]]` into a python list of strings
    assert ut.parse_params_str([['method', 'pca'], ['flag', 'true']]) == {'method': 'pca', 'flag': True}


def test_parse_params_str_invalid():
    with pytest.raises(ValueError):
        ut.parse_params_str('[[unbalanced, 1]')


def test_convert_to_proper_type():
    assert ut.convert_to_proper_type('[255, 255, 255]') == [255, 255, 255]
    assert ut.convert_to_proper_type('light') == 'light'
    assert ut.convert_to_proper_type('[1, 2') == '[1, 2'  # SyntaxError -> unchanged


# --- Jaccard scores and greedy matching --- #

@pytest.mark.parametrize('seed', range(5))
def test_make_pair_jacc_matches_reference(seed):
    rng = np.random.default_rng(seed)
    gt = rng.integers(0, 5, (30, 40)).astype(np.uint8)
    pred = rng.integers(0, 7, (30, 40)).astype(np.uint8)

    expected = _reference_pair_jacc(gt, pred)
    result = ut.make_pair_jacc(gt, pred)
    pd.testing.assert_frame_equal(result, expected, check_dtype=False)


def test_make_pair_jacc_excludes_only_background():
    # no background label: the smallest label must NOT be dropped
    gt = np.array([[1, 1], [2, 2]])
    pred = np.array([[3, 3], [3, 4]])
    df = ut.make_pair_jacc(gt, pred)
    assert list(df.index) == ['gt_1', 'gt_2']
    assert list(df.columns) == ['pd_3', 'pd_4']
    assert df.loc['gt_1', 'pd_3'] == pytest.approx(2 / 3, abs=1e-3)


def test_make_pair_jacc_labels_above_255():
    gt = np.array([[0, 300], [300, 300]], dtype=np.uint16)
    pred = np.array([[0, 256], [256, 256]], dtype=np.uint16)
    df = ut.make_pair_jacc(gt, pred)
    assert df.loc['gt_300', 'pd_256'] == 1.0


@pytest.mark.parametrize('seed', range(5))
def test_greedy_max_matching_matches_reference(seed):
    rng = np.random.default_rng(seed)
    n_gt, n_pd = rng.integers(2, 7, 2)
    # coarse values create ties, exercising tie-breaking
    values = np.round(rng.integers(0, 4, (n_gt, n_pd)) / 4, 3)
    df = pd.DataFrame(values, index=[f'gt_{i}' for i in range(n_gt)],
                      columns=[f'pd_{j}' for j in range(n_pd)])
    pd.testing.assert_frame_equal(ut.greedy_max_matching(df), _reference_greedy(df), check_dtype=False)


def test_run_pairwise_max_jacc_end_to_end(tmp_path, synthetic):
    _, annot, _ = synthetic
    gt_path = tmp_path / 'gt.npy'
    np.save(gt_path, annot)
    # a perfect prediction at patch level (patchsize 10) with permuted label ids
    patch_gt = annot[::10, ::10]
    perm = np.array([0, 5, 3, 4, 2], dtype=np.uint8)
    pred_path = tmp_path / 'pred.npy'
    np.save(pred_path, perm[patch_gt])

    all_pairs, max_pairs = tmp_path / 'all.csv', tmp_path / 'max.csv'
    ut.run_paiwise_max_jacc(str(gt_path), str(pred_path), str(all_pairs), str(max_pairs))

    res = pd.read_csv(max_pairs, index_col=0)
    assert list(res.columns) == ['gt', 'pd', 'max_Jacc']
    assert (res['max_Jacc'] == 1.0).all()
    mapping = ut.get_class_remapping(str(max_pairs))
    assert mapping == {'5': ('1', 1.0), '3': ('2', 1.0), '4': ('3', 1.0), '2': ('4', 1.0)}

    remapped = ut.remap_patchimg(perm[patch_gt], mapping)
    np.testing.assert_array_equal(remapped, patch_gt)


def test_load_and_resize_uses_nearest_neighbour(tmp_path):
    # bicubic resampling of label images creates labels that do not exist
    gt = np.zeros((100, 100), dtype=np.uint8)
    gt[:, 50:] = 10
    gt[::2, ::2] = 0
    np.save(tmp_path / 'gt.npy', gt)
    np.save(tmp_path / 'pred.npy', np.zeros((7, 9), dtype=np.uint8))
    pred, gt_resized = ut.load_and_resize(str(tmp_path / 'gt.npy'), str(tmp_path / 'pred.npy'))
    assert gt_resized.shape == pred.shape
    assert set(np.unique(gt_resized)) <= {0, 10}


def test_remap_patchimg_unknown_labels_become_background():
    img = np.array([[2, 3], [4, 2]], dtype=np.uint8)
    res = ut.remap_patchimg(img, {'2': ('7', 0.9)})
    np.testing.assert_array_equal(res, [[7, 0], [0, 7]])
