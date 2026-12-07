"""Tests for the CLI scripts in `bin/` (masks, deconvolution, clustering, dimred, metadata)."""

import os
import subprocess
import sys

import numpy as np
import pytest
from PIL import Image

import deconvolve_masked_labels as dc
import get_mask as gm
import params_to_hash as pth
import run_clustering as rc
import run_dimensionality_reduction as rd
import run_lbp as rl

from conftest import BIN_DIR


# --- get_mask --- #

def test_annot_to_tissue_binmask_rgb():
    annot = np.zeros((4, 4, 3), dtype=np.uint8)
    annot[1:3, 1:3] = [255, 0, 0]
    annot[0, 0] = [255, 255, 255]
    mask = gm.annot_to_tissue_binmask(annot, background_val=[255, 255, 255])
    assert mask.dtype == np.bool_
    assert not mask[0, 0] and mask[1, 1] and mask[3, 3]

    mask_default = gm.annot_to_tissue_binmask(annot)
    assert mask_default.sum() == 5


def test_annot_to_tissue_binmask_scalar_background_and_mismatch():
    annot = np.array([[0, 3], [3, 0]])
    np.testing.assert_array_equal(gm.annot_to_tissue_binmask(annot, 3), [[True, False], [False, True]])
    with pytest.raises(ValueError):
        gm.annot_to_tissue_binmask(np.zeros((2, 2, 3)), [0, 0])


@pytest.mark.parametrize('background_val_str', ['', '[0, 0, 0]', [0, 0, 0]])
def test_check_annotations_rgb(tmp_path, synthetic, background_val_str):
    _, annot, annot_rgb = synthetic
    Image.fromarray(annot_rgb).save(tmp_path / 'annot.png')
    gm.check_annotations(str(tmp_path / 'annot.png'), background_val_str, str(tmp_path / 'binmask.npy'))
    np.testing.assert_array_equal(np.load(tmp_path / 'binmask.npy'), annot > 0)


def test_check_annotations_2d_is_boolean(tmp_path, synthetic):
    _, annot, _ = synthetic
    np.save(tmp_path / 'annot.npy', annot)
    gm.check_annotations(str(tmp_path / 'annot.npy'), savefile=str(tmp_path / 'binmask.npy'))
    res = np.load(tmp_path / 'binmask.npy')
    assert res.dtype == np.bool_
    np.testing.assert_array_equal(res, annot > 0)


@pytest.mark.parametrize('channels', [None, 3, 4])
def test_img_arr_to_grayscale_shapes(channels):
    shape = (5, 6) if channels is None else (5, 6, channels)
    img = np.full(shape, 100, dtype=np.uint8)
    gray = gm.img_arr_to_grayscale(img)
    assert gray.shape == (5, 6)
    assert np.all(np.abs(gray.astype(int) - 100) <= 1)


@pytest.mark.parametrize('background', ['light', 'dark'])
def test_get_mask_otsu(tmp_path, synthetic, background):
    img, annot, _ = synthetic
    if background == 'dark':
        img = 255 - img
    Image.fromarray(img).save(tmp_path / 'img.png')
    gm.get_mask(str(tmp_path / 'img.png'), blur_k=3, background=background, savefile=str(tmp_path / 'm.npy'))
    mask = np.load(tmp_path / 'm.npy')
    assert mask.dtype == np.bool_
    # the textured tissue must be (almost entirely) inside the mask
    assert (mask & (annot > 0)).sum() / (annot > 0).sum() > 0.95
    assert (mask & (annot == 0)).sum() / (annot == 0).sum() < 0.1


def test_get_mask_grayscale_input(tmp_path, synthetic):
    img, annot, _ = synthetic
    Image.fromarray(img[..., 0]).save(tmp_path / 'img.png')
    gm.get_mask(str(tmp_path / 'img.png'), blur_k=3, savefile=str(tmp_path / 'm.npy'))
    assert np.load(tmp_path / 'm.npy').shape == annot.shape


def test_get_mask_invalid_background(tmp_path, synthetic):
    Image.fromarray(synthetic[0]).save(tmp_path / 'img.png')
    with pytest.raises(ValueError, match='Unknown background'):
        gm.get_mask(str(tmp_path / 'img.png'), background='grey')


def test_downscale_using_patchsize(tmp_path):
    mask = np.zeros((105, 98), dtype=bool)
    mask[:50] = True
    np.save(tmp_path / 'mask.npy', mask)
    gm.downscale_using_patchsize(str(tmp_path / 'mask.npy'), 10, str(tmp_path / 'out.npy'))
    out = np.load(tmp_path / 'out.npy')
    assert out.shape == (10, 9)
    assert out.dtype == np.bool_
    assert out[:4].all() and not out[6:].any()

    gm.downscale(str(tmp_path / 'mask.npy'), 5, 7, str(tmp_path / 'out2.npy'))
    assert np.load(tmp_path / 'out2.npy').shape == (5, 7)


# --- deconvolve --- #

def test_masked_labels_to_patch_img(tmp_path):
    mask = np.array([[0, 1, 1], [1, 0, 1]], dtype=bool)
    labels = np.array([-1, 0, 1, 2])
    np.save(tmp_path / 'mask.npy', mask)
    np.save(tmp_path / 'labels.npy', labels)
    dc.masked_labels_to_patch_img(str(tmp_path / 'labels.npy'), str(tmp_path / 'mask.npy'),
                                  savefile=str(tmp_path / 'out.npy'))
    out = np.load(tmp_path / 'out.npy')
    assert out.dtype == np.uint8
    np.testing.assert_array_equal(out, [[0, 1, 2], [3, 0, 4]])


def test_masked_labels_to_patch_img_many_labels_do_not_overflow(tmp_path):
    mask = np.ones((1, 300), dtype=bool)
    np.save(tmp_path / 'mask.npy', mask)
    np.save(tmp_path / 'labels.npy', np.arange(300))
    dc.masked_labels_to_patch_img(str(tmp_path / 'labels.npy'), str(tmp_path / 'mask.npy'),
                                  savefile=str(tmp_path / 'out.npy'))
    out = np.load(tmp_path / 'out.npy')
    np.testing.assert_array_equal(out[0], np.arange(300) + 2)


def test_masked_labels_to_patch_img_count_mismatch(tmp_path):
    np.save(tmp_path / 'mask.npy', np.ones((2, 2), dtype=bool))
    np.save(tmp_path / 'labels.npy', np.arange(3))
    with pytest.raises(ValueError, match='does not match'):
        dc.masked_labels_to_patch_img(str(tmp_path / 'labels.npy'), str(tmp_path / 'mask.npy'),
                                      savefile=str(tmp_path / 'out.npy'))


def test_labels_to_patch_img(tmp_path):
    np.save(tmp_path / 'labels.npy', np.arange(6))
    np.save(tmp_path / 'lbp.npy', np.zeros((2, 3, 4)))
    dc.labels_to_patch_img(str(tmp_path / 'labels.npy'), str(tmp_path / 'lbp.npy'),
                           savefile=str(tmp_path / 'out.npy'))
    np.testing.assert_array_equal(np.load(tmp_path / 'out.npy'), [[2, 3, 4], [5, 6, 7]])


def test_patch_to_pixel_img(tmp_path):
    patch = np.array([[1, 2], [3, 4]], dtype=np.uint8)
    np.save(tmp_path / 'patch.npy', patch)
    dc.patch_to_pixel_img(str(tmp_path / 'patch.npy'), 3, 1, 2, savefile=str(tmp_path / 'out.npy'))
    out = np.load(tmp_path / 'out.npy')
    assert out.shape == (7, 8)
    np.testing.assert_array_equal(out[:6, :6], np.kron(patch, np.ones((3, 3), dtype=np.uint8)))
    # remainder must be deterministic background, not uninitialised memory
    assert not out[6:].any() and not out[:, 6:].any()


# --- params to hash --- #

def test_params_list_str_to_rows(tmp_path):
    h1, h2 = 'a' * 32, 'b' * 32
    s = (f'[[[[patchsize; 10]; [radii; [1; 2]]]/[[method; pca]]/[[method; k_means]; [n_clusters; 3]], {h1}], '
         f'[[[patchsize; 20]]/[[method; pca]]/[[method; k_means]], {h2}]]')
    rows = pth.params_list_str_to_rows(s)
    assert rows == [
        (h1, '[[patchsize; 10]; [radii; [1; 2]]]/[[method; pca]]/[[method; k_means]; [n_clusters; 3]]'),
        (h2, '[[patchsize; 20]]/[[method; pca]]/[[method; k_means]]'),
    ]
    pth.main(s, savefile=str(tmp_path / 'out.tsv'))
    lines = (tmp_path / 'out.tsv').read_text().splitlines()
    assert lines[0] == 'hash\tparameters'
    assert lines[1].startswith(h1 + '\t[[patchsize; 10]')


def test_params_list_str_to_rows_odd():
    with pytest.raises(ValueError):
        pth.params_list_str_to_rows('[[a, b, c]]')


# --- clustering / dimensionality reduction --- #

@pytest.fixture
def blobs(tmp_path):
    rng = np.random.default_rng(0)
    data = np.concatenate([rng.normal(c, 0.1, (40, 6)) for c in (0, 5, 10)])
    path = tmp_path / 'data.npy'
    np.save(path, data)
    return str(path)


@pytest.mark.parametrize('params_str, n_expected', [
    ('[[method, k_means], [n_clusters, 3], [random_state, 0], [n_init, 3]]', 3),
    ('[[method, gaussian_mixture], [n_components, 3], [random_state, 0]]', 3),
    ('[[method, hdbscan], [min_cluster_size, 10], [cluster_selection_epsilon, 0.5], [gen_min_span_tree, false]]', 3),
])
def test_clustering_methods(tmp_path, blobs, monkeypatch, params_str, n_expected):
    pytest.importorskip('sklearn')
    if 'hdbscan' in params_str:
        pytest.importorskip('hdbscan')
    monkeypatch.chdir(tmp_path)
    rc.main(blobs, params_str)
    labels = np.load(tmp_path / 'clustering_labels.npy')
    assert labels.shape == (120,)
    assert len(np.unique(labels[labels >= 0])) == n_expected


def test_hdbscan_forwards_all_parameters(monkeypatch, tmp_path, blobs):
    hdbscan = pytest.importorskip('hdbscan')
    captured = {}

    class Fake:
        def __init__(self, **kwargs):
            captured.update(kwargs)

        def fit_predict(self, data):
            return np.zeros(len(data), dtype=int)

    monkeypatch.setattr(hdbscan, 'HDBSCAN', Fake)
    rc.run_hdbscan(blobs, cluster_selection_epsilon=0.3, gen_min_span_tree=False,
                   savefile=str(tmp_path / 'l.npy'))
    assert captured['cluster_selection_epsilon'] == 0.3
    assert captured['gen_min_span_tree'] is False


def test_clustering_unknown_method(blobs):
    with pytest.raises(ValueError, match='not a valid option'):
        rc.main(blobs, '[[method, nope]]')


@pytest.mark.parametrize('params_str, n_components', [
    ('[[method, pca], [n_components, 4]]', 4),
    ('[[method, tsne], [n_components, 3], [perplexity, 5], [random_state, 0]]', 3),
])
def test_dimred_methods(tmp_path, blobs, monkeypatch, params_str, n_components):
    pytest.importorskip('sklearn')
    monkeypatch.chdir(tmp_path)
    rd.main(blobs, params_str)
    assert np.load(tmp_path / 'embeddings.npy').shape == (120, n_components)


def test_dimred_unknown_method(blobs):
    with pytest.raises(ValueError, match='not a valid option'):
        rd.main(blobs, '[[method, nope]]')


# --- run_lbp --- #

def test_get_radii_list():
    assert rl.get_radii_list(1) == [1]
    radii = rl.get_radii_list(50)
    assert radii == sorted(radii) and radii[-1] <= 50 and radii[0] == 1


def test_run_lbp_requires_patch_mask_with_img_mask(tmp_path):
    pytest.importorskip('fastlbp_imbg')
    with pytest.raises(ValueError, match='patch_mask'):
        rl.run_lbp('img.png', patchsize=10, radii=[1], npoints=[8], img_mask='mask.npy')


@pytest.mark.parametrize('use_mask', [False, True])
def test_run_lbp_end_to_end(tmp_path, monkeypatch, synthetic, use_mask):
    pytest.importorskip('fastlbp_imbg')
    img, annot, _ = synthetic
    monkeypatch.chdir(tmp_path)
    Image.fromarray(img).save('img.png')
    kwargs = {}
    if use_mask:
        np.save('mask.npy', annot > 0)
        gm.downscale_using_patchsize('mask.npy', 10, 'patchmask.npy')
        kwargs = dict(img_mask='mask.npy', patch_mask='patchmask.npy')

    rl.main('img.png', '[[patchsize, 10], [radii, [1, 2]], [npoints, [8, 8]]]', ncpus=1, **kwargs)

    lbp = np.load(os.path.join('data', 'out', 'lbp_result.npy'))
    flat = np.load(os.path.join('data', 'out', 'lbp_result_flattened.npy'))
    assert lbp.shape[:2] == (12, 12)
    expected_rows = np.load('patchmask.npy').sum() if use_mask else 144
    assert flat.shape == (expected_rows, lbp.shape[-1])


# --- CLI smoke tests (fire entry points) --- #

@pytest.mark.parametrize('script, args', [
    ('get_mask.py', ['--help']),
    ('deconvolve_masked_labels.py', ['--help']),
    ('params_to_hash.py', ['--help']),
    ('run_lbp.py', ['--help']),
])
def test_cli_help(script, args):
    pytest.importorskip('fire')
    res = subprocess.run([sys.executable, os.path.join(BIN_DIR, script), *args],
                         capture_output=True, text=True, env={**os.environ, 'PAGER': 'cat'})
    assert res.returncode == 0, res.stderr


def test_cli_params_str_preparsed_by_fire(tmp_path, blobs):
    """`fire` converts `[[method, pca], ...]` to a list before it reaches parse_params_str."""
    pytest.importorskip('fire')
    res = subprocess.run([sys.executable, os.path.join(BIN_DIR, 'run_dimensionality_reduction.py'),
                          '--np_data_path', blobs, '--params_str', '[[method, pca], [n_components, 2]]'],
                         capture_output=True, text=True, cwd=tmp_path)
    assert res.returncode == 0, res.stderr
    assert np.load(tmp_path / 'embeddings.npy').shape == (120, 2)
