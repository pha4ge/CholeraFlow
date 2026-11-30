"""Regression tests for the Explorer upgrade: typing profile, topology-only tree,
evidence-matrix labels and the brand lockup. All inputs are synthetic fixtures."""
import re

from test_generate_report import gr, TEMPLATE, _args, _full, _write


def test_typing_profile_keeps_samples_without_a_characterisation_record(tmp_path):
    ctx = gr.build_context(_full(str(tmp_path)))
    profile = ctx['views']['markers']['typing']
    ids = [row['id'] for row in profile['rows']]
    assert ids == [sample['id'] for sample in ctx['model']['samples']]
    assert profile['total'] == 3 and profile['characterised'] == 2
    malawi = next(row for row in profile['rows'] if row['id'] == 'VC_MALAWI_002')
    assert not malawi['has_record']
    assert [cell['state'] for cell in malawi['cells'][:5]] == ['none'] * 5
    # Supplied values are kept verbatim; presence is only a display state.
    haiti = next(row for row in profile['rows'] if row['id'] == 'VC_HAITI_001')
    ctx_cell = next(cell for cell in haiti['cells'] if cell['key'] == 'ctx_prophage')
    assert ctx_cell['value'] == 'present (classical)' and ctx_cell['state'] == 'yes'


def test_typing_profile_marks_cross_source_discrepancies_on_the_affected_call(tmp_path):
    ctx = gr.build_context(_full(str(tmp_path)))
    rows = {row['id']: {cell['key']: cell for cell in row['cells']} for row in ctx['views']['markers']['typing']['rows']}
    assert rows['VC_KENYA_003']['ctx_prophage']['review']      # CTX call vs VirulenceFinder ctxA/ctxB
    assert rows['VC_HAITI_001']['sxt_element']['review']       # SXT element vs SXT-associated AMR pattern
    assert not rows['VC_HAITI_001']['ctx_prophage']['review']
    html = gr.render(ctx, TEMPLATE, str(tmp_path / 'report.html'))
    section = html.split('<section class="cf-page" id="typing"', 1)[1].split('<section class="cf-page"', 1)[0]
    assert section.count('data-cf-select="VC_MALAWI_002"') == 1
    assert 'samples without one are shown, not omitted' in section


def test_topology_only_view_uses_equal_edges_without_touching_supplied_lengths(tmp_path):
    newick = '((A:0.1,B:0.4)90:0.2,C:1.5);\n'
    ctx = gr.build_context(_args(str(tmp_path), treefile=_write(str(tmp_path), 'tree.nwk', newick)))
    explorer = ctx['views']['phylogeny']['cohort']
    clado, rect = explorer['cladogram'], explorer['svg']
    assert clado['svg']['scale'] is None and rect['scale'] is not None
    assert [tip['label'] for tip in clado['tips']] == [tip['label'] for tip in explorer['tips']] == ['A', 'B', 'C']
    # Equal steps: A and B (two edges below the root) align; C (one edge) sits halfway.
    xs = {tip['label']: tip['g']['x'] for tip in clado['tips']}
    left, width = clado['svg']['left'], clado['svg']['tree_width']
    assert xs['A'] == xs['B'] == left + width
    assert abs(xs['C'] - (left + width / 2)) < 0.2
    # The branch-length drawing keeps the supplied proportions.
    rx = {tip['label']: tip['g']['x'] for tip in explorer['tips']}
    assert rx['C'] > rx['B'] > rx['A']
    assert ctx['model']['newick_sources']['cohort'] == newick
    html = gr.render(ctx, TEMPLATE, str(tmp_path / 'tree.html'))
    assert 'id="cohort-tree-topology"' in html and 'Topology only.' in html


def test_evidence_matrix_group_labels_never_exceed_their_columns(tmp_path):
    from report_overview import evidence_matrix
    for samples in (3, 120):
        directory = tmp_path / str(samples)
        directory.mkdir()
        if samples == 3:
            ctx = gr.build_context(_full(str(directory)))
        else:
            from report_scale_fixtures import write_cohort
            ctx = gr.build_context(_args(str(directory), **write_cohort(str(directory), samples)))
        matrix = ctx['views']['overview']['matrix']
        for group in matrix['groups']:
            assert len(group['display']) * 7.6 <= group['width'] + 8, group


def test_brand_lockup_and_favicon_are_embedded_without_remote_sources(tmp_path):
    ctx = gr.build_context(_full(str(tmp_path)))
    html = gr.render(ctx, TEMPLATE, str(tmp_path / 'report.html'))
    assert re.search(r'<img class="cf-brand-logo" src="data:image/png;base64,[A-Za-z0-9+/=]+"[^>]*alt="CholeraFlow"', html)
    assert re.search(r'<link rel="icon" type="image/png" href="data:image/png;base64,', html)
    assert 'class="cf-print-logo"' in html
    assert not re.search(r'(?:src|href)="https?://', html)
