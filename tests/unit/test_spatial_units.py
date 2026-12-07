"""Unit tests of the spatial transcriptomics modules (need the spatial environment, envs/spatial.yaml)."""

import json
import os

import numpy as np
import pandas as pd
import pytest

pytest.importorskip('anndata')
pytest.importorskip('scanpy')

import feature_extractors as fe  # noqa: E402
import lbp_layout as ll  # noqa: E402
import spatial_io as sio  # noqa: E402
import spatial_models as sm  # noqa: E402


# --------------------------------------------------------------------------- lbp_layout

def test_layout_sizes_and_channel_major_order():
    layout = ll.layout_from_params(3, [1, 2, 3, 4, 5])
    assert ll.n_features(layout) == 321
    assert [s.npoints for s in layout[:5]] == [7, 13, 19, 26, 32]
    assert [s.channel for s in layout] == [0] * 5 + [1] * 5 + [2] * 5
    assert layout[5].start == 107


def test_layout_matches_fastlbp_feature_details():
    fastlbp = pytest.importorskip('fastlbp')
    radii = [1, 2, 3]
    npts = fastlbp.get_p_for_r(radii)
    det = fastlbp.get_all_features_details(3, radii, list(npts))
    ours = ll.feature_details(ll.layout_from_params(3, radii, npts))
    assert len(det) == len(ours)
    for a, b in zip(det, ours):
        assert (a.channel, a.R, a.lbp_code) == (b['channel'], b['radius'], b['bin'])


@pytest.mark.parametrize('formula, expected', [
    ('default', [1, 2, 3, 4, 5]),
    ('linear_a1_b5', [1, 6, 11, 16]),
    ('power_a1_b1_c2', [1, 2, 5, 10, 17]),
])
def test_resolve_radii(formula, expected):
    assert ll.resolve_radii(formula, max_radius=17) == expected


def test_resolve_radii_rejects_unknown():
    with pytest.raises(ValueError):
        ll.resolve_radii('cubic')


def test_hellinger_rows_are_unit_per_subhist_and_legacy_flag():
    layout = ll.layout_from_params(2, [1, 2])
    rng = np.random.default_rng(0)
    X = rng.integers(0, 50, size=(6, ll.n_features(layout))).astype(float)
    H = ll.hellinger_transform(X, layout)
    for s in layout:
        np.testing.assert_allclose((H[:, s.start:s.stop] ** 2).sum(1), 1, rtol=1e-5)
    legacy = ll.hellinger_transform(X, layout, include_last_subhist=False)
    last = layout[-1]
    assert np.all(legacy[:, last.start:last.stop] == 0)
    np.testing.assert_allclose(legacy[:, :last.start], H[:, :last.start])


def test_clr_and_transform_errors():
    X = np.abs(np.random.default_rng(1).normal(size=(4, 10))) * 10
    C = ll.apply_transform(X, 'clr')
    np.testing.assert_allclose(C.sum(1), 0, atol=1e-5)
    with pytest.raises(ValueError):
        ll.apply_transform(X, 'hellinger', layout=None)
    with pytest.raises(ValueError):
        ll.apply_transform(-X, 'clr')
    with pytest.raises(ValueError):
        ll.apply_transform(X, 'magic')


def test_mask_up_to_radius():
    layout = ll.layout_from_params(3, [1, 2, 3])
    m = ll.mask_up_to_radius(layout, 2)
    assert m.sum() == 3 * (9 + 15)


# --------------------------------------------------------------------------- feature extractors

@pytest.fixture(scope='module')
def texture_img():
    rng = np.random.default_rng(0)
    img = rng.integers(0, 255, (96, 96, 3)).astype(np.uint8)
    img[:, 48:] = 200
    return img


def test_crop_pads_at_borders(texture_img):
    c = fe._crop(texture_img, (0, 0), 11)
    assert c.shape == (11, 11, 3)
    np.testing.assert_array_equal(c[5:, 5:], texture_img[:6, :6])


def test_dense_grid_centers():
    c = fe.dense_grid_centers((50, 70), 10)
    assert len(c) == 5 * 7
    assert tuple(c[0]) == (5, 5) and tuple(c[-1]) == (45, 65)


@pytest.mark.parametrize('name', ['fastlbp', 'skimage_lbp'])
def test_lbp_extractors_histograms_and_code_maps(texture_img, name):
    if name == 'fastlbp':
        pytest.importorskip('fastlbp')
    ex = fe.get_extractor({'name': name, 'radii': [1, 2]})
    centers = np.array([[20, 20], [40, 70], [80, 30]])
    X = ex.extract_patches(texture_img, centers, 15)
    layout = ex.layout(3)
    assert X.shape == (3, ll.n_features(layout))
    for s in layout:  # every sub-histogram counts every pixel of the patch once
        np.testing.assert_array_equal(X[:, s.start:s.stop].sum(1), 15 * 15)
    # interpretation contract: bin b of (channel, radius) counts the pixels whose code is b
    maps = ex.code_maps(texture_img, centers, 15)
    for i, m in enumerate(maps):
        for s in layout:
            codes = m[(s.channel, s.radius)]
            assert codes.shape == (15, 15)
            np.testing.assert_array_equal(np.bincount(codes.ravel().astype(int), minlength=s.npoints + 2),
                                          X[i, s.start:s.stop])


def test_fastlbp_dense_shape(texture_img):
    pytest.importorskip('fastlbp')
    ex = fe.get_extractor({'name': 'fastlbp', 'radii': [1, 2]})
    D = ex.extract_dense(texture_img, 16)
    assert D.shape == (6, 6, ll.n_features(ex.layout(3)))
    np.testing.assert_array_equal(D[..., :9].sum(-1), 16 * 16)


def test_classical_extractors_and_metadata(texture_img):
    centers = np.array([[20, 20], [60, 60]])
    for name, n in (('color_stats', 7 * 3 + 1), ('glcm', 6 * 4)):
        ex = fe.get_extractor(name)
        X = ex.extract_patches(texture_img, centers, 16)
        assert X.shape == (2, n)
        assert len(ex.feature_names(3, n)) == n
        assert not ex.metadata()['has_layout']
    meta = fe.get_extractor({'name': 'skimage_lbp', 'radii': [1]}).metadata(3)
    assert meta['has_layout'] and len(meta['layout']) == 3


def test_custom_extractor(tmp_path, texture_img):
    plugin = tmp_path / 'plug.py'
    plugin.write_text('import numpy as np\ndef feats(patches, scale=1):\n'
                      '    return patches.reshape(len(patches), -1).mean(1, keepdims=True) * scale\n')
    ex = fe.get_extractor({'name': 'custom', 'function': f'{plugin}:feats', 'scale': 2})
    X = ex.extract_patches(texture_img, np.array([[10, 10]]), 8)
    np.testing.assert_allclose(X[0, 0], fe._crop(texture_img, (10, 10), 8).mean() * 2, rtol=1e-5)


def test_get_extractor_unknown():
    with pytest.raises(ValueError):
        fe.get_extractor('sift')


def test_extractor_roundtrip_from_metadata():
    ex = fe.get_extractor({'name': 'skimage_lbp', 'radii': 'linear_a1_b5', 'max_radius': 12})
    ex2 = fe.extractor_from_metadata(ex.metadata(3))
    assert ex2.radii == ex.radii == [1, 6, 11]


# --------------------------------------------------------------------------- spatial_io

def test_to_uint8_rgb_variants():
    f = np.full((4, 5, 3), 0.5, dtype=np.float32)
    assert sio.to_uint8_rgb(f).max() == 128
    chw = np.zeros((3, 6, 7), np.uint16)
    chw[0] = 1000
    out = sio.to_uint8_rgb(chw)
    assert out.shape == (6, 7, 3) and out.dtype == np.uint8 and out[..., 0].max() == 255
    assert sio.to_uint8_rgb(np.zeros((4, 4, 4), np.uint8)).shape == (4, 4, 3)


def test_image_transforms():
    img = np.arange(6).reshape(2, 3)
    assert sio.apply_image_transform(img, 'transpose').shape == (3, 2)
    np.testing.assert_array_equal(sio.apply_image_transform(img, 'fliplr'), img[:, ::-1])
    with pytest.raises(ValueError):
        sio.apply_image_transform(img, 'mirror')


def test_spot_centers_and_patchsize():
    import anndata as ad
    a = ad.AnnData(np.zeros((2, 1)))
    a.obsm['spatial'] = np.array([[100.0, 40.0], [10.0, 20.0]])  # (x, y)
    a.uns['spatial'] = {'lib': {'scalefactors': {'spot_diameter_fullres': 90.0}}}
    np.testing.assert_array_equal(sio.spot_centers_rc(a, 0.5), [[20, 50], [10, 5]])
    assert sio.resolve_patchsize('spot', a, 0.5) == 45
    assert sio.resolve_patchsize(100, a, 0.25) == 25
    assert sio.estimate_fullres_mpp(a) == pytest.approx(55 / 90)


def test_tissue_mask_saturation_and_gray():
    img = np.full((60, 60, 3), 240, np.uint8)
    img[10:50, 10:50] = (200, 120, 190)   # pale pink tissue
    for method in ('saturation', 'gray'):
        m = sio.otsu_tissue_mask(img, method=method)
        assert m[30, 30] and not m[2, 2]
    assert not sio.otsu_tissue_mask(np.full((10, 10, 3), 200, np.uint8)).any()


def test_mito_ribo_mask():
    mito, ribo = sio.mito_ribo_mask(['MT-CO1', 'mt-Nd1', 'RPS3', 'RPL10', 'MRPL1', 'ACTB', 'RPSAP58'])
    assert mito.tolist() == [True, True, False, False, False, False, False]
    assert ribo.tolist() == [False, False, True, True, True, False, True]


def test_looks_like_counts():
    assert sio.looks_like_counts(np.array([[0, 1, 5], [2, 0, 3]], float))
    assert not sio.looks_like_counts(np.array([[0, 1.5]]))


def test_read_samplesheet_validation(tmp_path):
    p = tmp_path / 's.csv'
    p.write_text('sample,adata,image,role\na,x.h5ad,,\nb,,img.png,predict\n')
    df = sio.read_samplesheet(str(p))
    assert df['role'].tolist() == ['train', 'predict']
    p.write_text('sample,adata,role\na,x.h5ad,validation\n')
    with pytest.raises(ValueError):
        sio.read_samplesheet(str(p))
    p.write_text('sample,adata\na,x\na,y\n')
    with pytest.raises(ValueError):
        sio.read_samplesheet(str(p))


# --------------------------------------------------------------------------- models

def _linear_data(n=200, p=12, t=3, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p)) * rng.uniform(0.5, 3, p) + rng.uniform(-2, 2, p)
    W = rng.normal(size=(t, p))
    return X, X @ W.T + rng.normal(scale=0.1, size=(n, t))


@pytest.mark.parametrize('spec', [{'name': 'ridge'}, {'name': 'ridge', 'scale': False}, {'name': 'hest', 'n_components': 8},
                                  {'name': 'pls', 'n_components': 4}])
def test_linear_weights_reproduce_predictions(spec):
    X, Y = _linear_data()
    m = sm.make_model(spec, 'regression', X.shape[1], Y.shape[1]).fit(X, Y)
    W, b, mean = sm.linear_weights(m, X.shape[1])
    pred = m.predict(X)
    lin = X @ W.T
    # same predictions up to a per-target constant
    np.testing.assert_allclose(pred - pred.mean(0), lin - lin.mean(0), atol=1e-6)


def test_feature_importance_methods():
    X, Y = _linear_data(t=1)
    rf = sm.make_model({'name': 'random_forest', 'n_estimators': 20}, 'regression', X.shape[1], 1).fit(X, Y.ravel())
    imp, method = sm.feature_importance(rf, X, Y.ravel())
    assert method == 'impurity' and imp.shape == (1, X.shape[1])
    lin = sm.make_model({'name': 'ridge'}, 'regression', X.shape[1], 1).fit(X, Y)
    imp, method = sm.feature_importance(lin, X, Y)
    assert method == 'standardised_coefficient'


def test_bundle_roundtrip_and_predict(tmp_path):
    layout = ll.layout_from_params(1, [1])
    rng = np.random.default_rng(0)
    X = rng.integers(0, 20, (50, 9)).astype(float)
    y = X[:, :2] @ np.array([[1.0], [2.0]])
    ft = sm.FeatureTransform('none', layout)
    m = sm.make_model({'name': 'ridge'}, 'regression', 9, 1).fit(ft(X), y)
    path = tmp_path / 'b.model.joblib'
    sm.save_bundle(str(path), m, ft, ['g'], 'regression', None, {'name': 'skimage_lbp', 'params': {}}, {}, {'name': 't'},
                   {'name': 'ridge'}, 'all', {'X_mean': [0] * 9, 'cv_metrics': []})
    b = sm.load_bundle(str(path))
    np.testing.assert_allclose(sm.predict(b, X), m.predict(X).reshape(-1, 1), rtol=1e-5)


def test_metrics():
    y = np.arange(10, dtype=float)
    r = sm.regression_metrics(y, y)
    assert r['r2'] == pytest.approx(1) and r['pearson_r'] == pytest.approx(1)
    assert np.isnan(sm.regression_metrics(np.ones(5), y[:5])['r2'])
    c = sm.classification_metrics(['a', 'b', 'a'], ['a', 'a', 'a'], ['a', 'b'])
    assert c['confusion_matrix'] == [[2, 0], [1, 0]]


# --------------------------------------------------------------------------- targets

@pytest.fixture(scope='module')
def synthetic_adatas():
    from generate_spatial_test_data import make_sample
    out = []
    for s in range(4):
        a, _ = make_sample(seed=s, size=500, spot_spacing=40, spot_diameter=24)
        a.obs['sample'] = f's{s}'
        a.obs['group'] = 'g'
        out.append(a)
    return out


def _hvg_adata(n_samples=4, n_spots=150, seed=0):
    """10 bimodal (highly variable) genes and 2 bimodal mito/ribo genes at different expression levels among
    300 Poisson genes spanning the same range of means (as in real data, every mean bin holds many genes)."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    hv_high = np.geomspace(6, 60, 12)
    flat_means = np.geomspace(0.5, 40, 300)
    blocks = []
    for s in range(n_samples):
        on = rng.random((n_spots, 12)) < 0.3
        hv = np.where(on, rng.poisson(hv_high, (n_spots, 12)), rng.poisson(0.3, (n_spots, 12)))
        flat = rng.poisson(flat_means, (n_spots, 300))
        a = ad.AnnData(np.hstack([hv, flat]).astype(np.float32))
        a.var_names = [f'HV{i}' for i in range(10)] + ['MT-CO1', 'RPL3'] + [f'FLAT{i}' for i in range(300)]
        a.obs_names = [f's{s}_{i}' for i in range(n_spots)]
        a.obs['sample'] = f's{s}'
        blocks.append(a)
    return ad.concat(blocks)


@pytest.mark.parametrize('strategy, kurt, flavor', [('global', 'none', 'seurat'), ('per_group', 'none', 'seurat'),
                                                    ('global', 'lowest', 'seurat'), ('global', 'none', 'seurat_v3')])
def test_hvg_selection_prefers_variable_genes(strategy, kurt, flavor):
    pytest.importorskip('skmisc') if flavor == 'seurat_v3' else None
    import spatial_targets as st
    a = _hvg_adata()
    Y, names, spots, _ = st.compute_targets(a, {'name': 'h', 'type': 'hvg', 'n_top_genes': 10, 'strategy': strategy,
                                                'kurtosis_filter': kurt, 'n_candidates': 12, 'min_counts': 100,
                                                'flavor': flavor})
    assert len(names) == 10 and Y.shape == (len(spots), 10)
    assert not {'MT-CO1', 'RPL3'} & set(names)          # mito/ribo excluded before selection
    assert sum(n.startswith('HV') for n in names) >= 8
    assert np.allclose(np.expm1(Y).sum(1) <= 1e4 + 1, True)  # CP10k + log1p of the expression


def test_kurtosis_filter_needs_four_samples(capsys):
    import spatial_targets as st
    a = _hvg_adata(n_samples=2)
    names = st.kurtosis_select(a, list(a.var_names[:20]), 5, 'lowest')
    assert names == list(a.var_names[:5]) and 'needs >= 4 samples' in capsys.readouterr().out


def test_obs_panel_and_classification_targets(synthetic_adatas):
    import spatial_targets as st
    a = synthetic_adatas[0]
    Y, names, spots, _ = st.compute_targets(a, {'name': 'n', 'type': 'obs', 'prefix': 'niche_'})
    assert names == [f'niche_{r}' for r in ('stroma', 'tumour', 'necrosis', 'vessels')]
    Y, names, spots, classes = st.compute_targets(a, {'name': 'c', 'type': 'classification',
                                                      'argmax_of': {'prefix': 'niche_'}, 'min_fraction': 0.9})
    assert set(classes) <= {'stroma', 'tumour', 'necrosis', 'vessels'}
    assert len(spots) < a.n_obs
    Y, names, _, _ = st.compute_targets(a, {'name': 'p', 'type': 'genes', 'genes': ['GRAD_0', 'NOPE'],
                                            'min_counts': 0})
    assert names == ['GRAD_0']
    # evaluating with fixed training targets keeps the column order, missing genes -> 0
    Y, names, _, _ = st.compute_targets(a, {'name': 'p', 'type': 'genes', 'min_counts': 0},
                                        target_names=['NOPE', 'GRAD_0'])
    assert names == ['NOPE', 'GRAD_0'] and np.all(Y[:, 0] == 0)


def test_select_columns_and_gene_file(tmp_path):
    import spatial_targets as st
    assert st.select_columns(['a_1', 'a_2', 'b'], {'prefix': 'a_', 'columns': ['b']}) == ['b', 'a_1', 'a_2']
    with pytest.raises(KeyError):
        st.select_columns(['a'], {'columns': ['z']})
    f = tmp_path / 'panel.txt'
    f.write_text('gene\nEPCAM\n# comment\nVIM,extra\n')
    assert st.read_gene_list({'file': str(f), 'genes': ['CD3E']}) == ['CD3E', 'EPCAM', 'VIM']


# --------------------------------------------------------------------------- pseudotime

def test_vectorised_spline_ols_matches_statsmodels():
    import statsmodels.formula.api as smf
    import spatial_pseudotime as spt
    rng = np.random.default_rng(0)
    n = 150
    pt = np.sort(rng.uniform(0, 1, n))
    cov = rng.normal(size=n)
    Y = np.stack([np.sin(3 * pt) + 0.3 * cov + rng.normal(0, 0.2, n), rng.normal(size=n), 2 * pt ** 2], 1)
    for c in (cov, None):
        res = spt.fit_gene_trends(Y, pt, c, ['a', 'b', 'c']).set_index('gene')
        for j, g in enumerate('abc'):
            df = pd.DataFrame({'expr': Y[:, j], 'pt': pt, 'cov': cov})
            model = smf.ols('expr ~ bs(pt, df=3)' + (' + cov' if c is not None else ''), data=df).fit()
            spline = [k for k in model.params.index if 'bs(' in k]
            p = float(model.f_test([f'{k} = 0' for k in spline]).pvalue)
            new = pd.DataFrame({'pt': [pt.min(), pt.max()], 'cov': [cov.mean()] * 2})
            eff = float(np.diff(model.predict(new))[0])
            assert res.loc[g, 'p_value'] == pytest.approx(p, rel=1e-6, abs=1e-300)
            assert res.loc[g, 'effect_size'] == pytest.approx(eff, rel=1e-6, abs=1e-9)
            assert res.loc[g, 'r2'] == pytest.approx(model.rsquared_adj, rel=1e-6)


def test_ranking_metric_signs():
    import spatial_pseudotime as spt
    df = pd.DataFrame({'gene': ['up', 'down', 'flat'], 'p_value': [1e-10, 1e-5, 0.9], 'effect_size': [1, -1, 0.1]})
    r = spt.ranking_metric(df)
    assert r.index.tolist() == ['up', 'flat', 'down']
    assert r['up'] == pytest.approx(10, abs=1e-6)


def test_load_gene_sets_formats(tmp_path):
    import spatial_pseudotime as spt
    gmt = tmp_path / 'x.gmt'
    gmt.write_text('SET_A\thttp://desc\tG1\tG2\tG3\nSET_B\tna\tG1\n')
    txt = tmp_path / 'x.txt'
    txt.write_text('SET_A\t\tG1\tG2\tG3\nSET_B\t\tG4,1.0\n')
    assert spt.load_gene_sets(str(gmt)) == {'SET_A': ['G1', 'G2', 'G3'], 'SET_B': ['G1']}
    assert spt.load_gene_sets(str(txt), min_size=2) == {'SET_A': ['G1', 'G2', 'G3']}


def test_confounder_covariate_detects_associated_columns():
    import spatial_pseudotime as spt
    rng = np.random.default_rng(0)
    pt = rng.uniform(0, 1, 300)
    ab = pd.DataFrame({'linked': pt + rng.normal(0, 0.05, 300), 'noise': rng.normal(size=300),
                       'const': np.ones(300)})
    pc1, tab = spt.confounder_covariate(ab, pt, n_permutations=10)
    assert tab.set_index('column').loc['linked', 'significant']
    assert not tab.set_index('column').loc['noise', 'significant']
    assert 'const' not in tab['column'].tolist()
    assert abs(np.corrcoef(pc1, pt)[0, 1]) > 0.9


# --------------------------------------------------------------------------- enrichment

def test_bh_ora_and_local_revigo():
    pytest.importorskip('gseapy')
    import spatial_enrichment as se
    genes = [f'G{i}' for i in range(200)]
    sets = {'PATH_A (GO:0000001)': genes[:20], 'PATH_A_DUP (GO:0000002)': genes[:18] + ['G150'],
            'PATH_B (GO:0000003)': genes[100:130]}
    fg = {'s1': genes[:15] + genes[180:183], 's2': genes[2:16]}
    res = se.ora(fg, genes, sets, min_genes=5)
    filt = se.filter_terms(res, {'padj': 0.05, 'min_size': 10, 'max_size': 50})
    freq = se.term_frequency(filt)
    assert set(freq['Term']) == {'PATH_A (GO:0000001)', 'PATH_A_DUP (GO:0000002)'}
    assert (freq['n_samples'] == 2).all()
    red = se.revigo_local(freq, sets, similarity=0.5)
    assert (red['representative'] == '').sum() == 1  # the duplicate is absorbed
    inp = se.revigo_input(filt, 10)
    assert set(inp['GO_ID']) == {'GO:0000001', 'GO:0000002'}

    tab = pd.DataFrame({'TermID': ['GO:0000001', 'GO:0000002'], 'Representative': [np.nan, 'GO:0000001']})
    assert se.representatives_from_revigo_table(tab) == {'GO:0000001'}

    df = pd.DataFrame({'sample': ['a'] * 3 + ['b'] * 2, 'p_value': [0.01, 0.02, 0.5, 0.01, 0.04]})
    out = se.bh_per_sample(df)
    np.testing.assert_allclose(out['fdr_bh'], [0.03, 0.03, 0.5, 0.02, 0.04])


# --------------------------------------------------------------------------- interpretation

def test_pixel_attribution_is_an_exact_decomposition():
    import spatial_interpret as si
    layout = ll.layout_from_params(2, [1, 2])
    rng = np.random.default_rng(0)
    maps = {(s.channel, s.radius): rng.integers(0, s.npoints + 2, (9, 9)) for s in layout}
    counts = si.spot_feature_vector(maps, layout)
    for s in layout:
        assert counts[s.start:s.stop].sum() == 81
    contrib = rng.normal(size=ll.n_features(layout))
    attr, absent = si.pixel_attribution(maps, layout, contrib, counts)
    assert attr.sum() + absent == pytest.approx(contrib.sum())
    present = counts > 0
    assert absent == pytest.approx(contrib[~present].sum())


def test_highlight_colours_selected_codes():
    import spatial_interpret as si
    patch = np.full((4, 4, 3), 100, np.uint8)
    codes = np.zeros((4, 4), int)
    codes[0, 0] = 3
    feats = pd.DataFrame([{'channel': 0, 'radius': 1.0, 'bin': 3}])
    out = si.highlight(patch, {(0, 1.0): codes}, feats, si.POS_COLORS, alpha=1.0)
    np.testing.assert_array_equal(out[0, 0], si.POS_COLORS[0].astype(np.uint8))
    assert (out[1, 1] != si.POS_COLORS[0]).any()


# --------------------------------------------------------------------------- prediction helpers

def test_patch_stain_proportion():
    import spatial_predict as sp
    rgb = np.full((40, 40, 3), 250, np.uint8)
    rgb[:20, :20] = (150, 150, 200)   # tissue, unstained
    rgb[:20, 20:] = (40, 40, 120)     # tissue, dark probe
    prop = sp.patch_stain_proportion(rgb, (2, 2), min_tissue_frac=0.5)
    assert prop[0, 0] < 0.1 and prop[0, 1] > 0.9
    assert np.isnan(prop[1]).all()


# --------------------------------------------------------------------------- report helpers

def test_report_style_helpers(tmp_path):
    import report_style as rs
    svg = rs.svg_hbar(['a', 'b<c'], [0.5, -0.2], title='t')
    assert svg.count('<path') == 2 and 'b&lt;c' in svg
    t = rs.df_table(pd.DataFrame({'x': [1.0, np.nan, 3.0], 'y': ['a', 'b', 'c']}))
    assert '<table' in t and '>1<' in t and '–' in t
    from PIL import Image
    p = tmp_path / 'x.png'
    Image.new('RGB', (3000, 10), 'white').save(p)
    uri = rs.file_to_data_uri(str(p))
    assert uri.startswith('data:image/webp')
    assert rs.img_tag(str(tmp_path / 'missing.png')) == ''


def test_classification_targets_missing_columns_on_new_sample():
    import anndata as ad
    import spatial_targets as st
    obs = pd.DataFrame({'A': [0.9, 0.1, 0.2], 'B': [0.1, 0.9, 0.1]}, index=['s0', 's1', 's2'])
    adata = ad.AnnData(np.zeros((3, 1), np.float32), obs=obs)
    spec = {'name': 'cls', 'type': 'classification', 'argmax_of': {'columns': ['A', 'B', 'C']}}
    with pytest.raises(KeyError):
        st.compute_targets(adata, spec)
    Y, _, spots, classes = st.compute_targets(adata, spec, classes=['A', 'B', 'C'])
    assert list(Y[:, 0]) == ['A', 'B', 'A'] and classes == ['A', 'B', 'C']
