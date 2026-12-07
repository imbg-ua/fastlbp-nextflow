"""End-to-end test of the spatial CLI chain on a tiny synthetic Visium-like dataset:
extract features -> build training set -> train -> predict (spots + image) -> interpret -> report."""
import glob
import json
import os
import subprocess
import sys

import pandas as pd
import pytest

pytest.importorskip('anndata')
pytest.importorskip('fastlbp')
pytest.importorskip('scanpy')

from conftest import BIN_DIR  # noqa: E402


def run(script, *args, cwd):
    cmd = [sys.executable, os.path.join(BIN_DIR, script), *map(str, args)]
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    assert res.returncode == 0, f'{script} failed:\n{res.stdout}\n{res.stderr}'
    return res


@pytest.fixture(scope='module')
def dataset(tmp_path_factory):
    from generate_spatial_test_data import write_dataset
    root = tmp_path_factory.mktemp('spatial')
    sheet = write_dataset(str(root / 'data'), n_samples=4, size=600, n_groups=2, n_test=1)
    return root, pd.read_csv(sheet)


def test_spatial_chain(dataset):
    root, sheet = dataset
    work = root / 'work'
    work.mkdir()
    rows = sheet[sheet['role'].isin(['train', 'test'])]
    extractor = json.dumps({'name': 'fastlbp', 'radii': [1, 2, 3]})
    for r in rows.itertuples():
        run('spatial_extract_features.py', '--adata', r.adata, '--image', r.image, '--sample', r.sample,
            '--group', r.group, '--role', r.role, '--extractor', extractor, '--out', f'{r.sample}.features.h5ad',
            cwd=work)
    train = rows[rows['role'] == 'train']
    pd.DataFrame({'sample': train['sample'], 'adata': train['adata'],
                  'features': [f'{s}.features.h5ad' for s in train['sample']]}).to_csv(
        work / 'samples.tsv', sep='\t', index=False)
    run('spatial_targets.py', '--samples', 'samples.tsv', '--min_samples', 2,
        '--target_spec', json.dumps({'name': 'hvg', 'type': 'hvg', 'n_top_genes': 20}), cwd=work)
    training = glob.glob(str(work / 'hvg__*.training.h5ad'))
    assert len(training) == 1

    run('spatial_train.py', '--training', training[0], '--cv_folds', 3,
        '--model_spec', json.dumps({'name': 'ridge', 'alpha': 10}), cwd=work)
    models = glob.glob(str(work / '*.model.joblib'))
    assert len(models) == 1
    cv = pd.read_csv(glob.glob(str(work / '*.cv_metrics.tsv'))[0], sep='\t')
    # texture-driven genes are learnable from LBP features
    assert cv['r2'].max() > 0.3

    test = rows[rows['role'] == 'test'].iloc[0]
    run('spatial_predict.py', '--model', models[0], '--mode', 'spots', '--sample', test['sample'],
        '--features', f'{test["sample"]}.features.h5ad', '--adata', test['adata'], cwd=work)
    held = pd.read_csv(glob.glob(str(work / f'{test["sample"]}__*.metrics.tsv'))[0], sep='\t')
    assert held['pearson_r'].median() > 0

    run('spatial_predict.py', '--model', models[0], '--mode', 'image', '--sample', 'wsi',
        '--image', test['image'], cwd=work)
    assert glob.glob(str(work / 'wsi__*.maps.png'))

    train[['sample', 'adata', 'image']].to_csv(work / 'images.tsv', sep='\t', index=False)
    run('spatial_interpret.py', '--model', models[0], '--training', training[0], '--samplesheet', 'images.tsv',
        '--n_targets', 1, '--n_spots', 2, '--n_low_spots', 1, cwd=work)
    assert glob.glob(str(work / '*.interpretation_*.png'))

    run('spatial_report.py', '--inputs', '.', '--out', 'report.html', cwd=work)
    html = (work / 'report.html').read_text()
    assert 'hvg' in html and '<svg' in html
