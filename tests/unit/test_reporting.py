import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

pytest.importorskip('plotly')
pytest.importorskip('jinja2')

import plotting_utils as pt  # noqa: E402
import generate_report as gr  # noqa: E402
import workflow_utils as ut  # noqa: E402


def test_shrink_discrete_img_to_uniform_range():
    img = np.array([[5, 7], [7, 100]])
    uniform, values = pt.shrink_discrete_img_to_uniform_range(img)
    np.testing.assert_array_equal(uniform, [[0, 1], [1, 2]])
    np.testing.assert_array_equal(values, [5, 7, 100])


def test_get_preconstructed_cmap():
    assert pt.get_preconstructed_cmap('viridis').name == 'viridis'
    for name in ('omer_colours', 'ben_colorblind', 'ben_colorblind_large'):
        assert pt.get_preconstructed_cmap(name) is not None
    with pytest.raises(ValueError):
        pt.get_preconstructed_cmap('definitely_not_a_cmap')


@pytest.fixture
def run_outdir(tmp_path, synthetic):
    """An output directory with two runs as produced by the grid search mode."""
    img, annot, _ = synthetic
    np.save(tmp_path / 'img.npy', img)
    np.save(tmp_path / 'annot.npy', annot)
    patch_gt = annot[::10, ::10]
    hashes = ['a' * 32, 'b' * 32]
    outdir = tmp_path / 'outdir'
    rng = np.random.default_rng(0)
    for h in hashes:
        run = outdir / h
        run.mkdir(parents=True)
        labels = patch_gt[patch_gt > 0] + 1
        np.save(run / 'clustering_labels.npy', labels)
        np.save(run / 'embeddings.npy', rng.normal(size=(len(labels), 3)))
        np.save(run / 'patch_labels.npy', np.where(patch_gt > 0, patch_gt + 1, 0).astype(np.uint8))
        ut.run_paiwise_max_jacc(str(tmp_path / 'annot.npy'), str(run / 'patch_labels.npy'),
                                str(run / 'all_pairs_jacc.csv'), str(run / 'pairs_max_jacc.csv'))
    with open(outdir / 'hash_to_combination.tsv', 'w') as f:
        f.write('hash\tparameters\n')
        for i, h in enumerate(hashes):
            f.write(f'{h}\t[[patchsize; 10]]/[[method; pca]]/[[method; k_means]; [n_clusters; {i + 3}]]\n')
    return tmp_path, outdir, hashes


def test_parse_metadata(run_outdir):
    _, outdir, hashes = run_outdir
    meta = gr.parse_metadata(str(outdir / 'hash_to_combination.tsv'))
    assert list(meta['hash']) == hashes
    assert meta['parameters_list_of_dicts'][1] == [{'patchsize': 10}, {'method': 'pca'},
                                                   {'method': 'k_means', 'n_clusters': 4}]


@pytest.mark.parametrize('backend', ['matplotlib', 'plotly'])
def test_create_report(run_outdir, backend):
    tmp_path, outdir, hashes = run_outdir
    n_figs_before = len(plt.get_fignums())
    gr.create_report(str(outdir), str(tmp_path / 'img.npy'),
                     annot_path=str(tmp_path / 'annot.npy'),
                     integer_annot_path=str(tmp_path / 'annot.npy'),
                     class_mapping_csv='pairs_max_jacc.csv',
                     plots_backend=backend,
                     savefile=str(tmp_path / 'report.html'))
    html = (tmp_path / 'report.html').read_text()
    for h in hashes:
        assert h in html
    # all matplotlib figures must be closed after rendering
    assert len(plt.get_fignums()) == n_figs_before


def test_plot_jaccard_grid_single_run(run_outdir):
    tmp_path, outdir, hashes = run_outdir
    fig = pt.plot_jaccard_grid(str(tmp_path / 'img.npy'), str(tmp_path / 'annot.npy'),
                               [str(outdir / hashes[0] / 'patch_labels.npy')], hashes[:1],
                               annot_legend_dict={1: 'one'}, cmap='omer_colours')
    assert fig is not None
    plt.close(fig)
