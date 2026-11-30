"""Recorded country/year cross-tab presentation; no geographic/temporal inference."""
import copy
import re
import xml.etree.ElementTree as ET

from test_generate_report import gr, TEMPLATE, _args, _full, _write
from report_metadata import country_year_matrix, COUNTRY_YEAR_MAX_ROWS, COUNTRY_YEAR_MAX_COLUMNS


def _sample(identifier, country, year):
    return {'id': identifier, 'derived': {'country': country, 'collection_year': year}}


def test_country_year_counts_include_every_report_identifier_once(tmp_path):
    context = gr.build_context(_full(str(tmp_path)))
    matrix = context['views']['metadata']['country_year_matrix']
    assert matrix['total'] == matrix['shown_records'] == 3
    source = {(row['country'], row['year']): row['count'] for row in matrix['source_rows']}
    assert source == {('Haiti', '2022'): 1, ('Kenya', '2023'): 1, ('Malawi', '2022'): 1}
    assert [column['year'] for column in matrix['columns']] == ['2022', '2023']
    assert sum(cell['count'] for row in matrix['rows'] for cell in row['cells']) == 3
    assert any(cell['count'] == 0 and not cell['missing_metadata']
               for row in matrix['rows'] for cell in row['cells'])
    assert matrix['bounded'] is False


def test_missing_country_and_year_have_distinct_dimension_labels_without_imputation():
    samples = [_sample('A', 'Not available', '2023'), _sample('B', 'Ghana', 'Not available'),
               _sample('C', 'Not available', 'Not available')]
    matrix = country_year_matrix(samples)
    assert matrix['missing_records'] == 3
    assert matrix['rows'][-1]['label'] == 'Country not recorded'
    assert matrix['columns'][-1]['label'] == 'Year not recorded'
    assert matrix['shown_records'] == 3
    assert next(cell for cell in matrix['rows'][-1]['cells'] if cell['year'] == 'Not available')['count'] == 1
    # A missing category never becomes an invented year or country.
    assert {column['year'] for column in matrix['columns']} == {'2023', 'Not available'}


def test_bounded_heatmap_retains_all_counts_and_missing_categories():
    samples = [_sample('S'+str(i), 'Country '+str(i), str(1900+i)) for i in range(50)]
    samples += [_sample('missing', 'Not available', 'Not available')]
    matrix = country_year_matrix(samples)
    assert matrix['bounded']
    assert matrix['shown_countries'] == COUNTRY_YEAR_MAX_ROWS
    assert matrix['shown_years'] == COUNTRY_YEAR_MAX_COLUMNS
    assert matrix['rows'][-1]['missing'] and matrix['columns'][-1]['missing']
    assert len(matrix['source_rows']) == 51
    assert sum(row['count'] for row in matrix['source_rows']) == 51
    assert matrix['shown_records'] <= matrix['total']
    assert 'highest sample counts' in matrix['rule'] and 'most recent recorded years' in matrix['rule']


def test_display_counts_do_not_mutate_source_values():
    samples = [_sample('sample', 'Côte d’Ivoire', '2024')]
    before = copy.deepcopy(samples)
    matrix = country_year_matrix(samples)
    assert samples == before
    assert matrix['source_rows'][0]['country'] == 'Côte d’Ivoire'
    assert matrix['rows'][0]['cells'][0]['count'] == 1


def test_empty_cohort_has_explicit_unavailable_chart(tmp_path):
    context = gr.build_context(_args(str(tmp_path)))
    matrix = context['views']['metadata']['country_year_matrix']
    assert matrix['status'] == 'empty' and matrix['total'] == 0
    html = gr.render(context, TEMPLATE, str(tmp_path / 'empty.html'))
    assert 'No country × year counts available' in html
    assert 'id="country-year-chart-title"' not in html


def test_country_year_svg_is_static_escaped_and_exportable(tmp_path):
    hostile = '<script>alert(1)</script>'
    metadata = _write(str(tmp_path), 'metadata.csv', 'sample_id,country,collection_date\nA,"'+hostile+'",2024-04-01\nB,Ghana,\n')
    context = gr.build_context(_args(str(tmp_path), metadata=metadata))
    html = gr.render(context, TEMPLATE, str(tmp_path / 'matrix.html'))
    match = re.search(r'<svg class="cf-svg cf-chart-cy".*?</svg>', html, re.S)
    assert match, 'heatmap is readable without JavaScript'
    svg = ET.fromstring(match.group())
    assert svg.find('{http://www.w3.org/2000/svg}title').text == 'Country by collection year: submitted sample counts'
    assert hostile not in html
    assert '&lt;script&gt;alert(1)&lt;/script&gt;' in match.group()
    assert 'data-exports="svg png csv"' in html
    assert 'Country by collection year' in html and 'Year not recorded' in match.group()
    assert 'not zero disease incidence' in html
    assert 'country-year-metadata-hatch' in match.group()
