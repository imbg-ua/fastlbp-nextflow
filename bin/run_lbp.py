#!/usr/bin/env python3

import os

import fire
import numpy as np

import workflow_utils as ut


# fastLBP always writes its results here (relative to the working directory)
FASTLBP_OUTDIR = os.path.join('data', 'out')


def get_radii_list(patchsize: int, a: float = 1.499, b: float = 1.327) -> list:
    """
    Progressively increase radii up to the size of patch.
    """
    radii = []
    i = 0
    while (radius := round(a * b ** float(i))) <= patchsize:
        radii.append(radius)
        i += 1
    return radii


def flattened_outfile_path(outfile_name: str) -> str:
    return os.path.join(FASTLBP_OUTDIR, f'{os.path.splitext(outfile_name)[0]}_flattened.npy')


def run_lbp(
    img_path: str,
    patchsize: int = 100,
    radii: list[int] | None = None,
    npoints: list[int] | None = None,
    ncpus: int = 1,
    img_mask: str | None = None,
    patch_mask: str | None = None,
    outfile_name: str = 'lbp_result.npy',
    img_name: str = 'lbp_result',
    save_intermediate_results: bool = False,
    flatten_result: bool = True) -> None:

    # imported lazily so that the helpers above can be used without fastLBP installed
    import fastlbp_imbg as fastlbp

    if radii is None:
        radii = get_radii_list(patchsize)

    if npoints is None:
        npoints = [fastlbp.get_p_for_r(r) for r in radii]

    if img_mask and not patch_mask:
        raise ValueError('`patch_mask` must be provided together with `img_mask`.')

    img = ut.read_img(img_path)

    extra_kwargs = {}
    if img_mask:
        extra_kwargs['img_mask'] = ut.read_img(img_mask).astype(np.bool_).astype(np.uint8)

    fastlbp.run_fastlbp(img, radii, npoints, patchsize, ncpus,
                        outfile_name=outfile_name, img_name=img_name,
                        save_intermediate_results=save_intermediate_results,
                        **extra_kwargs)

    # NOTE: if `mask_method == any`, then there could be patches that contain 1 non-zero pixel
    # but for which LBP is calculated. In a supervised dataset preparation scenario such patches
    # will be marked as `0` (background) but still have full-fledged LBP feature vectors instead of
    # all-zeroes. Applying the patch mask when flattening (below) leaves them out of the downstream
    # analysis.

    if flatten_result:
        lbp_result = np.load(os.path.join(FASTLBP_OUTDIR, outfile_name))
        if patch_mask:
            patch_mask_arr = ut.read_img(patch_mask).astype(np.bool_)
            lbp_result_flattened = lbp_result[patch_mask_arr]
        else:
            # reshape to 2d <patch, lbp codes>
            lbp_result_flattened = lbp_result.reshape((-1, lbp_result.shape[-1]))

        np.save(flattened_outfile_path(outfile_name), lbp_result_flattened)


def main(
    img_path: str,
    params_str: str,
    ncpus: int = 1,
    img_mask: str | None = None,
    patch_mask: str | None = None,
    outfile_name: str = 'lbp_result.npy',
    img_name: str = 'lbp_result',
    save_intermediate_results: bool = False,
    flatten_result: bool = True) -> None:

    params_dict = ut.parse_params_str(params_str)
    run_lbp(img_path=img_path,
            ncpus=ncpus,
            img_mask=img_mask,
            patch_mask=patch_mask,
            outfile_name=outfile_name,
            img_name=img_name,
            save_intermediate_results=save_intermediate_results,
            flatten_result=flatten_result,
            **params_dict)


# kept for backwards compatibility: grid search mode used to call a separate entry point
main_grid_search = main


if __name__ == '__main__':
    fire.Fire({'main': main, 'main_grid_search': main_grid_search, 'run_lbp': run_lbp})
