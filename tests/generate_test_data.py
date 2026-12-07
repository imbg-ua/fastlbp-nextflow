#!/usr/bin/env python3
"""Generate a small synthetic dataset for pipeline smoke tests.

The image consists of four textured quadrants surrounded by a light background, so it
can be used with every masking mode (no mask, Otsu, provided annotations).

Usage: python tests/generate_test_data.py <outdir> [--size 240] [--n_images 1]
"""

import argparse
import os

import numpy as np
from PIL import Image


def make_textured_image(size: int = 240, border: int = 40, seed: int = 0):
    """Return (rgb_image, integer_annotation, rgb_annotation)."""
    rng = np.random.default_rng(seed)
    img = np.full((size, size, 3), 245, dtype=np.uint8)  # light background
    annot = np.zeros((size, size), dtype=np.uint8)

    inner = size - 2 * border
    half = inner // 2
    yy, xx = np.mgrid[0:half, 0:half]
    textures = [
        (rng.integers(40, 120, (half, half))),                       # noise
        (80 + 60 * ((xx // 4) % 2)),                                  # vertical stripes
        (80 + 60 * ((yy // 6) % 2)),                                  # horizontal stripes
        (80 + 60 * (((xx // 5) + (yy // 5)) % 2)),                    # checkerboard
    ]
    for label, tex in enumerate(textures, start=1):
        r0 = border + (label - 1) // 2 * half
        c0 = border + (label - 1) % 2 * half
        img[r0:r0 + half, c0:c0 + half] = np.asarray(tex, dtype=np.uint8)[..., None]
        annot[r0:r0 + half, c0:c0 + half] = label

    palette = np.array([[0, 0, 0], [255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 255, 0]], dtype=np.uint8)
    return img, annot, palette[annot]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('outdir')
    parser.add_argument('--size', type=int, default=240)
    parser.add_argument('--n_images', type=int, default=1)
    args = parser.parse_args()

    os.makedirs(os.path.join(args.outdir, 'images'), exist_ok=True)
    os.makedirs(os.path.join(args.outdir, 'annotations'), exist_ok=True)

    for i in range(args.n_images):
        img, annot, annot_rgb = make_textured_image(args.size, seed=i)
        name = f'img_{i}'
        Image.fromarray(img).save(os.path.join(args.outdir, 'images', f'{name}.png'))
        np.save(os.path.join(args.outdir, 'annotations', f'{name}_annotation.npy'), annot)
        Image.fromarray(annot_rgb).save(os.path.join(args.outdir, 'annotations', f'{name}_annotation.png'))


if __name__ == '__main__':
    main()
