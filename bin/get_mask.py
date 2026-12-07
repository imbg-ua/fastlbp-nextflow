#!/usr/bin/env python3

import fire
import numpy as np
from PIL import Image
from scipy import ndimage
from skimage import filters

import workflow_utils as ut


Image.MAX_IMAGE_PIXELS = None

BACKGROUND_TYPES = ('light', 'dark')


def annot_to_tissue_binmask(annot_img: np.ndarray, background_val: list | int | None = None) -> np.ndarray:
    """Convert (possibly multichannel) annotations to a boolean tissue mask.

    A pixel is background only if *all* its channels equal the corresponding
    `background_val` (default: 0 for every channel).
    """
    annot_img = annot_img.reshape((annot_img.shape[0], annot_img.shape[1], -1))
    channels_num = annot_img.shape[2]

    if background_val is None:
        background_val = np.zeros(channels_num, dtype=annot_img.dtype)
    else:
        background_val = np.atleast_1d(np.asarray(background_val))
        if background_val.size == 1:
            background_val = np.repeat(background_val, channels_num)
        elif background_val.size != channels_num:
            raise ValueError(f'Background value {background_val.tolist()} does not match '
                             f'the number of annotation channels ({channels_num}).')

    background_mask = np.all(annot_img == background_val.reshape((1, 1, -1)), axis=2)
    return ~background_mask


# TODO: make this step optional in the pipeline
# (if annotations are already a boolean mask, don't duplicate them in binmask.npy)
def check_annotations(annotations: str, background_val_str: str = "", savefile: str = 'binmask.npy') -> None:
    annot = ut.read_img(annotations)

    if annot.ndim < 2:
        raise ValueError(f'Annotations shape {annot.shape} is not valid.')

    background_val = None
    if background_val_str not in ("", None):
        background_val = ut.convert_to_proper_type(str(background_val_str))

    tissue_mask = annot_to_tissue_binmask(annot, background_val)
    np.save(savefile, tissue_mask)


def img_arr_to_grayscale(img_arr: np.ndarray) -> np.ndarray:
    if img_arr.ndim == 2:
        return img_arr.astype(np.uint8)
    if img_arr.shape[-1] < 3:
        return img_arr[..., 0].astype(np.uint8)
    return np.dot(img_arr[..., :3], np.array([0.299, 0.587, 0.114])).astype(np.uint8)


def blur_img(img_arr: np.ndarray, k: int = 54) -> np.ndarray:
    return ndimage.uniform_filter(img_arr, size=k)


def get_otsu_mask(grayscale_img_arr: np.ndarray) -> np.ndarray:
    """
    Apply Otsu thresholding and return the mask separating background from foreground.
    True values in the mask correspond to high intensity pixels.

    Parameters
    ----------
    grayscale_img_arr : np.ndarray
        Single channel input image.

    Returns
    -------
    otsu_mask : ndarray
        Boolean mask of the input image's high intensity pixels.
    """
    otsu_threshold = filters.threshold_otsu(grayscale_img_arr)
    return grayscale_img_arr > otsu_threshold


def _resize_and_save(img: np.ndarray, height: int, width: int, savefile: str, **kwargs) -> None:
    # PIL dimensions are swapped as compared to numpy arr
    resized = Image.fromarray(img).resize((width, height), **kwargs)
    np.save(savefile, np.asarray(resized))


# TODO: add downscaling method option
def downscale(
    img_path: str,
    height: int,
    width: int,
    savefile: str,
    **kwargs) -> None:

    _resize_and_save(ut.read_img(img_path), int(height), int(width), savefile, **kwargs)


# TODO: add downscaling method option
def downscale_using_patchsize(
    img_path: str,
    patchsize: int,
    savefile: str,
    **kwargs) -> None:

    img = ut.read_img(img_path)
    patchsize = int(patchsize)
    height, width = img.shape[0] // patchsize, img.shape[1] // patchsize
    _resize_and_save(img, height, width, savefile, **kwargs)


def get_mask(
    img_path: str,
    blur_k: int = 54,
    background: str = 'light',
    savefile: str = 'pixelmask.npy') -> None:

    if background not in BACKGROUND_TYPES:
        raise ValueError(f'Unknown background type "{background}". Choose from {BACKGROUND_TYPES}.')

    img = ut.read_img(img_path)
    img_blurred = blur_img(img_arr_to_grayscale(img), blur_k)
    bright_mask = get_otsu_mask(img_blurred)

    tissue_mask = ~bright_mask if background == 'light' else bright_mask
    np.save(savefile, tissue_mask)


if __name__ == '__main__':
    fire.Fire()
