#!/usr/bin/env python3

import fire
import numpy as np

import workflow_utils as ut


DEFAULT_METHOD = 'umap'


def run_umap(
    np_data_path: str,
    n_components=2,
    savefile: str = 'embeddings.npy',
    **kwargs) -> None:
    import umap

    data = np.load(np_data_path)
    embeddings = umap.UMAP(n_components=n_components, **kwargs).fit_transform(data)
    np.save(savefile, embeddings)


def run_tsne(
    np_data_path: str,
    n_components=2,
    savefile: str = 'embeddings.npy',
    **kwargs) -> None:
    from sklearn.manifold import TSNE

    data = np.load(np_data_path)
    embeddings = TSNE(n_components=n_components, **kwargs).fit_transform(data)
    np.save(savefile, embeddings)


def run_pca(
    np_data_path: str,
    savefile: str = 'embeddings.npy',
    **kwargs) -> None:
    from sklearn.decomposition import PCA

    data = np.load(np_data_path)
    np.save(savefile, PCA(**kwargs).fit_transform(data))


DIMRED_METHODS = {
    'umap': run_umap,
    'pca': run_pca,
    'tsne': run_tsne,
}


def main(np_data_path: str, params_str: str) -> None:
    params_dict = ut.parse_params_str(params_str)
    # TODO: make explicit only?
    method = params_dict.pop('method', DEFAULT_METHOD)

    try:
        run_method = DIMRED_METHODS[method]
    except KeyError:
        raise ValueError(f'Dimensionality reduction method "{method}" is not a valid option. '
                         f'Available methods: {list(DIMRED_METHODS)}') from None

    run_method(np_data_path=np_data_path, **params_dict)


if __name__ == '__main__':
    fire.Fire(main)
