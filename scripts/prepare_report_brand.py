#!/usr/bin/env python3
"""Prepare the CholeraFlow brand images embedded in the offline HTML report.

Development-time helper; it needs Pillow and NumPy, which are not runtime
dependencies of the pipeline or the report. It reads the project logo masters
in ``assets/cholera_logos/`` and writes small, trimmed, transparent PNG files
to ``assets/report_templates/brand/``. ``bin/report_assets.py`` embeds those
files as ``data:`` URIs, so the report never loads an image from elsewhere.

The masters have flat backgrounds (navy for the reversed logo, white for the
others). Each image is resized first and then "unmixed" from its background
(colour-to-alpha), which keeps anti-aliased edges clean on any surface.

    python3 scripts/prepare_report_brand.py
"""
import argparse
import json
import pathlib

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
MASTERS = ROOT / 'assets' / 'cholera_logos'
OUT = ROOT / 'assets' / 'report_templates' / 'brand'

# output file, master, target width (px, 2x the largest display size), keep tagline
VARIANTS = [
    ('wordmark-reversed.png', '04_CholeraFlow_Reversed_Dark.png', 440, False),
    ('logo-primary.png', '01_CholeraFlow_Primary_Horizontal.png', 720, True),
    ('mark.png', '02_CholeraFlow_Icon_Only.png', 192, True),
]


def background(rgb):
    """Median colour of the outer border (the masters use flat backgrounds)."""
    border = np.concatenate([rgb[:4].reshape(-1, 3), rgb[-4:].reshape(-1, 3),
                             rgb[:, :4].reshape(-1, 3), rgb[:, -4:].reshape(-1, 3)])
    bg = np.median(border, axis=0)
    # Near-white masters are white paper; snapping avoids turning the
    # brightest compression noise into opaque white speckles.
    return np.array([255.0, 255.0, 255.0]) if (bg >= 248).all() else bg


def foreground_mask(rgb, bg, tolerance=28):
    return np.abs(rgb.astype(float) - bg).max(axis=2) > tolerance


def runs(flags):
    """[(start, stop)] runs of True values."""
    out, start = [], None
    for index, flag in enumerate(list(flags) + [False]):
        if flag and start is None:
            start = index
        elif not flag and start is not None:
            out.append((start, index))
            start = None
    return out


def drop_tagline(rgb, bg):
    """Paint the tagline (the text line under the wordmark) with the background.

    Rows are measured right of the emblem, where only lettering appears; the
    tagline is every text band below the tallest (wordmark) band. Within those
    rows the tagline starts after the widest horizontal gap, which separates it
    from the lower strokes of the emblem.
    """
    mask = foreground_mask(rgb, bg)
    right = int(rgb.shape[1] * 0.45)
    bands = [band for band in runs(mask[:, right:].any(axis=1)) if band[1] - band[0] > 4]
    wordmark = max(bands, key=lambda band: band[1] - band[0])
    out = rgb.copy()
    for top, bottom in bands:
        if top <= wordmark[1]:
            continue
        columns = runs(mask[top:bottom].any(axis=0))
        gaps = [(columns[i + 1][0] - columns[i][1], i) for i in range(len(columns) - 1)]
        start = columns[max(gaps)[1] + 1][0] if gaps else columns[0][0]
        out[max(top - 2, 0):bottom + 2, start - 2:] = bg
    return out


def trim(rgb, bg, pad_ratio=0.03):
    mask = foreground_mask(rgb, bg)
    rows, cols = np.where(mask)
    pad = int(round(max(rgb.shape[:2]) * pad_ratio))
    top, bottom = max(rows.min() - pad, 0), min(rows.max() + pad + 1, rgb.shape[0])
    left, right = max(cols.min() - pad, 0), min(cols.max() + pad + 1, rgb.shape[1])
    return rgb[top:bottom, left:right]


def colour_to_alpha(rgb, bg, floor=0.06):
    """Unmix a flat background: pixel = alpha * colour + (1 - alpha) * bg.

    ``floor`` is a dead zone that keeps compression noise in the background
    fully transparent instead of leaving faint speckles.
    """
    pixels = rgb.astype(float)
    span = np.where(pixels > bg, 255.0 - bg, bg)
    ratio = np.abs(pixels - bg) / np.maximum(span, 1e-6)
    alpha = np.clip((ratio.max(axis=2) - floor) / (1 - floor), 0, 1)
    safe = np.maximum(alpha, 1e-6)[..., None]
    colour = np.clip((pixels - (1 - alpha[..., None]) * bg) / safe, 0, 255)
    colour[alpha == 0] = 0
    return np.dstack([colour, alpha * 255]).round().astype(np.uint8)


def prepare(master, width, keep_tagline):
    rgb = np.asarray(Image.open(MASTERS / master).convert('RGB'))
    bg = background(rgb)
    if not keep_tagline:
        rgb = drop_tagline(rgb, bg)
    rgb = trim(rgb, bg)
    height = max(1, round(rgb.shape[0] * width / rgb.shape[1]))
    resized = np.asarray(Image.fromarray(rgb).resize((width, height), Image.LANCZOS))
    return Image.fromarray(colour_to_alpha(resized, bg), 'RGBA'), bg


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--output', default=str(OUT))
    args = parser.parse_args()
    out = pathlib.Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for filename, master, width, keep_tagline in VARIANTS:
        image, bg = prepare(master, width, keep_tagline)
        quantised = image.quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
        quantised.save(out / filename, optimize=True)
        manifest[filename] = {'master': 'assets/cholera_logos/' + master, 'size': list(image.size),
                              'background_removed': '#%02x%02x%02x' % tuple(int(v) for v in bg),
                              'tagline': keep_tagline}
        print('{}: {}x{} {} bytes'.format(filename, image.size[0], image.size[1], (out / filename).stat().st_size))
    (out / 'brand.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
