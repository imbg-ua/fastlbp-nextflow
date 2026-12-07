#!/usr/bin/env python3

import fire
import numpy as np

import workflow_utils as ut


DEFAULT_METHOD = 'hdbscan'


def run_hdbscan(
    np_data_path: str,
    min_samples=1,
    min_cluster_size=5,
    cluster_selection_epsilon=0.0,
    gen_min_span_tree=True,
    savefile: str = 'clustering_labels.npy',
    **kwargs) -> None:
    import hdbscan

    data = np.load(np_data_path)
    hdbscan_labels = hdbscan.HDBSCAN(min_samples=min_samples,
                                     min_cluster_size=min_cluster_size,
                                     cluster_selection_epsilon=cluster_selection_epsilon,
                                     gen_min_span_tree=gen_min_span_tree,
                                     **kwargs).fit_predict(data)
    np.save(savefile, hdbscan_labels)


def run_kmeans(
    np_data_path: str,
    savefile: str = 'clustering_labels.npy',
    **kwargs) -> None:
    from sklearn.cluster import KMeans

    data = np.load(np_data_path)
    np.save(savefile, KMeans(**kwargs).fit_predict(data))


def run_affinity_propagation(
    np_data_path: str,
    savefile: str = 'clustering_labels.npy',
    **kwargs) -> None:
    from sklearn.cluster import AffinityPropagation

    data = np.load(np_data_path)
    np.save(savefile, AffinityPropagation(**kwargs).fit_predict(data))


def run_gaussian_mixture(
    np_data_path: str,
    savefile: str = 'clustering_labels.npy',
    **kwargs) -> None:
    from sklearn.mixture import GaussianMixture

    data = np.load(np_data_path)
    np.save(savefile, GaussianMixture(**kwargs).fit_predict(data))


def run_leiden(
    np_data_path: str,
    n_neighbors: int = 10,
    resolution: float = 1.0,
    savefile: str = 'clustering_labels.npy',
    **kwargs) -> None:
    import anndata as adata
    import scanpy as sc

    data = np.load(np_data_path)
    ad = adata.AnnData(X=data)
    sc.pp.neighbors(ad, n_neighbors=n_neighbors, use_rep='X')
    sc.tl.leiden(ad, resolution=resolution, **kwargs)
    np.save(savefile, ad.obs['leiden'].astype(int).to_numpy())


CLUSTERING_METHODS = {
    'k_means': run_kmeans,
    'hdbscan': run_hdbscan,
    'leiden': run_leiden,
    'affinity_propagation': run_affinity_propagation,
    'gaussian_mixture': run_gaussian_mixture,
}


def main(np_data_path: str, params_str: str) -> None:
    params_dict = ut.parse_params_str(params_str)
    # TODO: remove default value?
    method = params_dict.pop('method', DEFAULT_METHOD)

    try:
        run_method = CLUSTERING_METHODS[method]
    except KeyError:
        raise ValueError(f'Clustering method "{method}" is not a valid option. '
                         f'Available methods: {list(CLUSTERING_METHODS)}') from None

    run_method(np_data_path=np_data_path, **params_dict)


if __name__ == '__main__':
    fire.Fire(main)
