"""Malformed optional logo assets must never break scientific report generation."""
import base64
import hashlib
from pathlib import Path
import struct
import zlib

import pytest

from test_generate_report import gr, TEMPLATE, _args
from report_assets import PNG_SIGNATURE, brand_images


def _chunk(kind, data):
    return struct.pack('>I', len(data)) + kind + data + struct.pack('>I', zlib.crc32(kind + data))


def _png(width=1, height=1):
    header = struct.pack('>IIBBBBB', width, height, 8, 6, 0, 0, 0)
    return (PNG_SIGNATURE + _chunk(b'IHDR', header)
            + _chunk(b'IDAT', zlib.compress(b'\x00\x10\x20\x30\xff')) + _chunk(b'IEND', b''))


@pytest.mark.parametrize('data', [
    b'', b'not a PNG', PNG_SIGNATURE + b'\0\0\0\rIHDR' + b'\0' * 8,
    _png(width=0), _png(height=0), _png(width=100000, height=100000),
    _png()[:-5], _png()[:33] + _chunk(b'IEND', b''),
    _png()[:-1] + b'\x01', _png() + b'extra bytes',
])
def test_invalid_brand_image_falls_back_to_text_without_render_failure(tmp_path, data):
    directory = tmp_path / 'brand'
    directory.mkdir()
    (directory / 'mark.png').write_bytes(data)
    assert brand_images(tmp_path) == {}
    # Match a staged template bundle with a missing or malformed optional logo.
    ctx = gr.build_context(_args(str(tmp_path)))
    ctx['brand'] = brand_images(tmp_path)
    html = gr.render(ctx, TEMPLATE, str(tmp_path / 'fallback.html'))
    assert 'Genomic Surveillance Explorer' in html


def test_embedded_asset_bytes_and_provenance_match_the_supplied_png(tmp_path):
    directory = tmp_path / 'brand'
    directory.mkdir()
    data = _png()
    (directory / 'mark.png').write_bytes(data)
    image = brand_images(tmp_path)['mark']
    assert (image['width'], image['height']) == (1, 1)
    assert base64.b64decode(image['uri'].split(',', 1)[1]) == data
    assert image['sha256'] == hashlib.sha256(data).hexdigest()


def test_actual_bundled_logos_are_embedded_with_positive_dimensions():
    images = brand_images(Path(TEMPLATE).parent)
    assert set(images) == {'logo_primary', 'wordmark_reversed', 'mark'}
    assert all(value['width'] > 0 and value['height'] > 0 for value in images.values())
