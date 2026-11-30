#!/usr/bin/env python3
"""Check that a published report uses the demonstrated offline design.

Run identities and embedded results may differ. With --figures, the inputs must
also be identical: every non-icon SVG is compared, including source labels and
coordinates, rather than just checking that a chart container exists. Embedded
report branding is always compared, including its decoded image bytes and its
accessibility/layout attributes; sample-dependent raster figures are not brands.
"""
import argparse
import base64
import binascii
import hashlib
from html.parser import HTMLParser
from pathlib import Path
import re


# Branding slots are structural parts of the application rather than sample data.
# Match the report shell/hero slots explicitly so a future sample-dependent <img>
# can differ between runs without masking a stale or missing project logo.
BRAND_CLASSES = frozenset([
    'cf-brand-logo', 'cf-brand-emblem', 'cf-hero-eyebrow-mark',
    'cf-print-logo', 'cf-hero-emblem',
])


def _brand_asset(tag, attrs, source_key):
    source = attrs.get(source_key, '')
    prefix = re.match(r'^data:image/png;base64,', source, re.I)
    if not prefix:
        raise ValueError('Report branding must use embedded PNG data')
    try:
        image = base64.b64decode(source[prefix.end():], validate=True)
    except (binascii.Error, ValueError) as exc:
        raise ValueError('Report branding contains invalid base64 PNG data') from exc
    # Byte equality matters; the base64 encoding and HTML attribute order do not.
    display_attrs = dict(attrs)
    display_attrs.pop(source_key, None)
    for key in ('class', 'rel'):
        if key in display_attrs:
            display_attrs[key] = ' '.join(sorted(display_attrs[key].split()))
    return {'tag': tag, 'sha256': hashlib.sha256(image).hexdigest(),
            'attrs': sorted(display_attrs.items())}


class _Sections(HTMLParser):
    def __init__(self):
        super().__init__()
        self.pages = []
        self.branding = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == 'section' and 'cf-page' in attrs.get('class', '').split():
            self.pages.append(attrs.get('id'))
        if tag == 'img' and BRAND_CLASSES.intersection(attrs.get('class', '').split()):
            self.branding.append(_brand_asset(tag, attrs, 'src'))
        elif tag == 'link' and 'icon' in attrs.get('rel', '').lower().split():
            self.branding.append(_brand_asset(tag, attrs, 'href'))


def design_signature(html):
    sections = _Sections()
    sections.feed(html)
    styles = re.findall(r'<style\b[^>]*>(.*?)</style>', html, re.S)
    scripts = [body for attrs, body in re.findall(
        r'<script\b([^>]*)>(.*?)</script>', html, re.S)
        if not re.search(r'\btype=[\"\']application/(?:ld\+)?json[\"\']', attrs)]
    figures = [svg for svg in re.findall(r'<svg\b[^>]*>.*?</svg>', html, re.S)
               if not re.search(r'\bclass=[\"\'][^\"\']*\bcf-icon\b', svg.split('>', 1)[0])]
    if not styles or not scripts or not sections.pages:
        raise ValueError('Missing embedded styling, interactive scripts or report sections')
    return {'styles': styles, 'scripts': scripts, 'pages': sections.pages,
            'figures': figures, 'branding': sections.branding}


def check_parity(reference, candidate, *, figures=False):
    expected, actual = design_signature(reference), design_signature(candidate)
    for key, label in [('styles', 'embedded CSS and fonts'),
                       ('scripts', 'interactive JavaScript'), ('pages', 'report sections'),
                       ('branding', 'embedded branding and image layout/accessibility attributes')]:
        if expected[key] != actual[key]:
            raise ValueError(f'Published report differs from the reference: {label}')
    if figures and (not expected['figures'] or expected['figures'] != actual['figures']):
        raise ValueError('Published report differs from the reference: rendered SVG figures')
    return len(actual['pages']), len(actual['figures'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('--figures', action='store_true', help='Require identical SVGs for identical inputs')
    args = parser.parse_args()
    pages, figures = check_parity(args.reference.read_text(), args.candidate.read_text(),
                                 figures=args.figures)
    print(f'Report design parity passed: {pages} pages, identical embedded CSS/fonts, JavaScript and branding'
          + (f', {figures} identical SVG figures.' if args.figures else '.'))


if __name__ == '__main__':
    main()
