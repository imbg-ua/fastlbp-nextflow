#!/usr/bin/env python3

import fire
import numpy as np

import workflow_utils as ut


def _smallest_uint_dtype(max_value: int) -> np.dtype:
    """Smallest unsigned dtype (at least uint8) that can store `max_value`."""
    for dtype in (np.uint8, np.uint16, np.uint32):
        if max_value <= np.iinfo(dtype).max:
            return np.dtype(dtype)
    return np.dtype(np.uint64)


def masked_labels_to_patch_img(
    np_labels_path: str,
    np_mask_path: str,
    increment: int = 2,
    savefile: str = 'patch_labels.npy') -> None:
    """Place labels of the masked (tissue) patches back on the patch grid.

    Labels are shifted by `increment` so that 0 stays reserved for the background and
    HDBSCAN noise (-1) becomes 1.
    """
    labels = np.load(np_labels_path).astype(np.int64) + increment
    mask = np.load(np_mask_path).astype(np.bool_)  # patchmask

    if labels.size != np.count_nonzero(mask):
        raise ValueError(f'Number of labels ({labels.size}) does not match the number of '
                         f'masked patches ({np.count_nonzero(mask)}).')

    max_label = int(labels.max()) if labels.size else 0
    labels_img = np.zeros(shape=mask.shape, dtype=_smallest_uint_dtype(max_label))
    labels_img[mask] = labels

    np.save(savefile, labels_img)


def labels_to_patch_img(
    np_labels_path: str,
    lbp_output_path: str,
    increment: int = 2,
    savefile: str = 'patch_labels.npy') -> None:

    labels = np.load(np_labels_path)  # dtype = np.int_
    # only the shape is needed, so avoid reading the whole LBP result into memory
    lbp_res_shape = np.load(lbp_output_path, mmap_mode='r').shape

    labels_img = labels.reshape((lbp_res_shape[0], lbp_res_shape[1])) + increment

    np.save(savefile, labels_img)


def patch_to_pixel_img(
    np_patch_img_path: str,
    patchsize: int,
    remainder_x0: int = 0,
    remainder_x1: int = 0,
    dtype=np.uint8,
    savefile: str = 'img_labels.npy') -> None:
    """Upscale a patch label image to the pixel level.

    Every patch value is repeated over a `patchsize x patchsize` block. The remainder
    pixels (bottom/right borders not covered by full patches) are set to 0 (background).
    """
    patch_img = ut.read_img(np_patch_img_path)
    patchsize = int(patchsize)

    upscaled = np.repeat(np.repeat(patch_img, patchsize, axis=0), patchsize, axis=1)

    result = np.zeros((upscaled.shape[0] + int(remainder_x0),
                       upscaled.shape[1] + int(remainder_x1)), dtype=dtype)
    result[:upscaled.shape[0], :upscaled.shape[1]] = upscaled

    np.save(savefile, result)


if __name__ == '__main__':
    fire.Fire()
