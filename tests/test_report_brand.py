"""Brand parity must survive report staging without depending on cohort data."""
import base64
import struct
import zlib

import pytest

from check_report_parity import check_parity, design_signature


def _png(colour):
    """A valid opaque 1×1 RGB PNG, using only standard-library fixtures."""
    def chunk(kind, data):
        return (struct.pack('>I', len(data)) + kind + data
                + struct.pack('>I', zlib.crc32(kind + data)))
    data = (b'\x89PNG\r\n\x1a\n'
            + chunk(b'IHDR', struct.pack('>IIBBBBB', 1, 1, 8, 2, 0, 0, 0))
            + chunk(b'IDAT', zlib.compress(b'\0' + bytes(colour)))
            + chunk(b'IEND', b''))
    return 'data:image/png;base64,' + base64.b64encode(data).decode('ascii')


PNG = _png((8, 127, 140))
OTHER_PNG = _png((16, 42, 67))
LOGO = '<img class="cf-brand-logo" src="{}" width="210" height="40" alt="CholeraFlow">'.format(PNG)
ICON = '<link rel="icon" type="image/png" href="{}">'.format(PNG)
REPORT = ('<style>body{color:teal}</style>' + ICON
          + '<section class="cf-page" id="overview">' + LOGO
          + '<svg class="cf-svg"><text>2</text></svg></section>'
          + '<script type="application/json">{"run":"demo","samples":2}</script>'
          + '<script>window.reportReady=true;</script>')


def test_branding_same_images_allow_different_run_data():
    other_run = REPORT.replace('"demo"', '"production"').replace('"samples":2', '"samples":9')
    assert check_parity(REPORT, other_run, figures=True) == (1, 1)
    # Default design parity continues to allow data-dependent scientific figures.
    assert check_parity(REPORT, other_run.replace('>2<', '>9<')) == (1, 1)


@pytest.mark.parametrize('original', [LOGO, ICON])
def test_branding_cannot_disappear_or_fall_back_silently(original):
    with pytest.raises(ValueError, match='branding'):
        check_parity(REPORT, REPORT.replace(original, ''))


@pytest.mark.parametrize('original', [LOGO, ICON])
def test_branding_stale_image_is_caught_even_without_figures_flag(original):
    candidate = REPORT.replace(original, original.replace(PNG, OTHER_PNG))
    with pytest.raises(ValueError, match='branding'):
        check_parity(REPORT, candidate)


@pytest.mark.parametrize('before,after', [
    ('alt="CholeraFlow"', 'alt=""'),
    ('width="210"', 'width="21"'),
    ('height="40"', 'height="4"'),
    ('class="cf-brand-logo"', 'class="cf-brand-emblem"'),
    ('alt="CholeraFlow"', 'alt="CholeraFlow" aria-hidden="true"'),
    ('alt="CholeraFlow"', 'alt="CholeraFlow" style="display:none"'),
    ('rel="icon"', 'rel="shortcut"'),
    ('type="image/png"', 'type="image/jpeg"'),
])
def test_branding_accessibility_and_layout_changes_are_caught(before, after):
    with pytest.raises(ValueError, match='branding'):
        check_parity(REPORT, REPORT.replace(before, after))


def test_brand_attributes_can_be_reordered_without_changing_design():
    reordered = '<img alt="CholeraFlow" height="40" src="{}" width="210" class="cf-brand-logo">'.format(PNG)
    assert check_parity(REPORT, REPORT.replace(LOGO, reordered), figures=True) == (1, 1)


def test_non_brand_sample_images_can_change_with_run_results():
    source = REPORT.replace('</section>', '<img class="sample-plot" src="{}"></section>'.format(PNG))
    actual = source.replace('class="sample-plot" src="{}"'.format(PNG),
                            'class="sample-plot" src="{}"'.format(OTHER_PNG))
    assert check_parity(source, actual, figures=True) == (1, 1)


@pytest.mark.parametrize('source', ['https://example.invalid/logo.png', 'data:image/png;base64,@@@'])
def test_brand_parity_rejects_non_embedded_or_invalid_encoded_images(source):
    with pytest.raises(ValueError, match='branding'):
        check_parity(REPORT, REPORT.replace(LOGO, LOGO.replace(PNG, source)))


def test_real_rendered_branding_matches_bundled_images(tmp_path):
    from test_generate_report import _full, gr, TEMPLATE
    html = gr.render(gr.build_context(_full(str(tmp_path))), TEMPLATE, str(tmp_path / 'report.html'))
    signature = design_signature(html)
    # All three supplied variants are used, with repeated mark placements and favicon.
    assert len(signature['branding']) == 6
    assert len({item['sha256'] for item in signature['branding']}) == 3
    classes = {dict(item['attrs']).get('class') for item in signature['branding']}
    assert {'cf-brand-logo', 'cf-brand-emblem', 'cf-hero-eyebrow-mark',
            'cf-print-logo', 'cf-hero-emblem'} <= classes
    assert check_parity(html, html, figures=True)[0] == 25
