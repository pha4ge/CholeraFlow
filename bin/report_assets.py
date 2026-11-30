"""Embed the report's bundled typefaces and brand images in the single HTML file.

Fonts are read from ``<template directory>/fonts`` (part of the staged template
bundle). Only the two allow-listed WOFF2 files are embedded, as base64 data
URIs permitted by the report's ``font-src data:`` Content Security Policy. When
a file is unavailable the report silently falls back to system fonts; nothing is
fetched at viewing time. Licences: ``<template directory>/LICENSES``.

Brand images are small transparent PNG files in ``<template directory>/brand``,
derived from the project logo masters in ``assets/cholera_logos`` by
``scripts/prepare_report_brand.py``. They are embedded as ``data:image/png``
URIs (allowed by the report's ``img-src data:`` policy). A missing or invalid
file is skipped and the report keeps its text brand.
"""
import base64
import hashlib
import os
import struct
import zlib

FONTS = [
    # CSS family, file, weight range, licence file
    ('Inter', 'inter-latin.woff2', '100 900', 'Inter-OFL.txt'),
    ('JetBrains Mono', 'jetbrains-mono-latin.woff2', '400 800', 'JetBrainsMono-OFL.txt'),
]
MAX_FONT_BYTES = 512 * 1024


def font_faces(template_dir):
    """Return {'css': str, 'fonts': [...]}; css is empty when nothing embeds."""
    rules, fonts = [], []
    for family, filename, weights, licence in FONTS:
        path = os.path.join(template_dir, 'fonts', filename)
        try:
            size = os.path.getsize(path)
            if not 0 < size <= MAX_FONT_BYTES:
                raise OSError('unexpected font size')
            with open(path, 'rb') as handle:
                data = handle.read()
        except OSError:
            fonts.append({'family': family, 'file': filename, 'embedded': False, 'bytes': None,
                          'sha256': None, 'licence': licence})
            continue
        if data[:4] != b'wOF2':
            fonts.append({'family': family, 'file': filename, 'embedded': False, 'bytes': size,
                          'sha256': None, 'licence': licence})
            continue
        encoded = base64.b64encode(data).decode('ascii')
        rules.append("@font-face{font-family:'%s';font-style:normal;font-weight:%s;font-display:swap;"
                     "src:url(data:font/woff2;base64,%s) format('woff2');}" % (family, weights, encoded))
        fonts.append({'family': family, 'file': filename, 'embedded': True, 'bytes': size,
                      'sha256': hashlib.sha256(data).hexdigest(), 'licence': licence})
    licences = []
    for filename in ('Inter-OFL.txt', 'JetBrainsMono-OFL.txt', 'lucide-ISC.txt'):
        try:
            with open(os.path.join(template_dir, 'LICENSES', filename), encoding='utf-8') as handle:
                licences.append({'file': filename, 'text': '\n'.join(line.rstrip() for line in handle.read().splitlines())})
        except OSError:
            continue
    return {'css': '\n'.join(rules), 'fonts': fonts, 'licences': licences}


BRAND_IMAGES = [
    # key, file, purpose
    ('wordmark_reversed', 'wordmark-reversed.png', 'Logo on dark navigation and hero surfaces'),
    ('logo_primary', 'logo-primary.png', 'Logo with tagline for light surfaces and print'),
    ('mark', 'mark.png', 'Emblem for the collapsed navigation, favicon and About page'),
]
MAX_BRAND_BYTES = 256 * 1024
PNG_SIGNATURE = b'\x89PNG\r\n\x1a\n'


def _png_size(data):
    """Dimensions of a complete, checksum-valid PNG container, or None.

    This bounded structural check needs no image-processing runtime. Browser QA
    separately verifies that the bundled images actually decode.
    """
    if not data.startswith(PNG_SIGNATURE):
        return None
    offset, dimensions, has_pixels = 8, None, False
    while offset + 12 <= len(data):
        length = int.from_bytes(data[offset:offset + 4], 'big')
        end = offset + 12 + length
        if end > len(data):
            return None
        kind = data[offset + 4:offset + 8]
        payload = data[offset + 8:offset + 8 + length]
        checksum = int.from_bytes(data[end - 4:end], 'big')
        if zlib.crc32(kind + payload) & 0xffffffff != checksum:
            return None
        if offset == 8:
            if kind != b'IHDR' or length != 13:
                return None
            width, height, depth, colour, compression, filtering, interlace = struct.unpack('>IIBBBBB', payload)
            if (not 0 < width * height <= 16 * 1024 * 1024 or
                    depth not in (1, 2, 4, 8, 16) or colour not in (0, 2, 3, 4, 6) or
                    compression != 0 or filtering != 0 or interlace not in (0, 1)):
                return None
            dimensions = width, height
        elif kind == b'IHDR':
            return None
        if kind == b'IDAT' and length:
            has_pixels = True
        if kind == b'IEND':
            return dimensions if length == 0 and has_pixels and end == len(data) else None
        offset = end
    return None


def brand_images(template_dir):
    """Return {key: {'uri', 'width', 'height', ...}} for the bundled brand PNGs."""
    images = {}
    for key, filename, purpose in BRAND_IMAGES:
        path = os.path.join(template_dir, 'brand', filename)
        try:
            size = os.path.getsize(path)
            if not 0 < size <= MAX_BRAND_BYTES:
                continue
            with open(path, 'rb') as handle:
                data = handle.read()
        except OSError:
            continue
        dimensions = _png_size(data)
        if dimensions is None:
            continue
        width, height = dimensions
        images[key] = {
            'uri': 'data:image/png;base64,' + base64.b64encode(data).decode('ascii'),
            'width': width, 'height': height, 'file': filename, 'bytes': size,
            'sha256': hashlib.sha256(data).hexdigest(), 'purpose': purpose,
        }
    return images
