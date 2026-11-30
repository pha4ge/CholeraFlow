"""Evidence-field coverage must not turn placeholders into recorded metadata.

All records are synthetic fixtures; these tests exercise presentation only.
"""
from copy import deepcopy

import pytest

from test_generate_report import GENOME_QC, _args, _write, gr
from report_overview import evidence_matrix


IDS = ['VC_HAITI_001', 'VC_KENYA_003', 'VC_MALAWI_002']


def _context(tmp_path, metadata=None):
    directory = str(tmp_path)
    files = {'genome_qc': _write(directory, 'qc.tsv', GENOME_QC)}
    if metadata is not None:
        files['metadata'] = _write(directory, 'metadata.csv', metadata)
    return gr.build_context(_args(directory, **files))


def _metadata_columns(context):
    return {column['key']: column for column in context['views']['overview']['matrix']['columns']
            if column['group'] == 'metadata'}


def _cells(context, key):
    matrix = context['views']['overview']['matrix']
    index, column = next((index, column) for index, column in enumerate(matrix['columns'])
                         if column['key'] == key)
    return {sample: tuple(column['values'][code][:2])
            for sample, code in zip(matrix['ids'], matrix['codes'][index])}


def test_no_metadata_source_omits_metadata_columns(tmp_path):
    context = _context(tmp_path)
    # All three samples still have derived "Not available" placeholders.
    assert context['model']['samples'][0]['derived']['country'] == 'Not available'
    assert _metadata_columns(context) == {}
    assert context['views']['overview']['matrix']['n'] == 3
    assert 'Sample metadata' in context['views']['overview']['matrix']['omitted']


@pytest.mark.parametrize('missing', ['', 'NA', 'N/A', 'not_run', 'not available', 'null', '-'])
def test_metadata_source_with_only_missing_fields_has_zero_coverage(tmp_path, missing):
    metadata = 'sample_id,country,collection_date,specimen_type\n' + ''.join(
        '{0},{1},{1},{1}\n'.format(sample, missing) for sample in IDS)
    context = _context(tmp_path, metadata)
    columns = _metadata_columns(context)
    assert set(columns) == {'meta_country', 'meta_collection_year', 'meta_specimen_type'}
    for key, column in columns.items():
        summary = column['summary']
        assert summary['text'] == '0/3'
        assert summary['recorded'] == 0
        assert summary['source_records'] == 3
        assert summary['fraction'] == 0
        assert '0 distinct value(s)' in summary['title']
        assert all(state == 'na' for state, _ in _cells(context, key).values())
        assert all(label == (missing or 'Not recorded')
                   for _, label in _cells(context, key).values())


def test_mixed_source_presence_and_missing_fields_keep_exact_denominators(tmp_path):
    context = _context(tmp_path,
        'sample_id,country,collection_date,specimen_type\n'
        'VC_HAITI_001,Haiti,2024-02-29,stool\n'
        'VC_KENYA_003,NA,,water\n')
    columns = _metadata_columns(context)
    for key, count in [('meta_country', 1), ('meta_collection_year', 1), ('meta_specimen_type', 2)]:
        summary = columns[key]['summary']
        assert summary['recorded'] == count
        assert summary['text'] == '{}/3'.format(count)
        assert summary['source_records'] == 2
        assert summary['fraction'] == count / 3
        assert _cells(context, key)['VC_MALAWI_002'] == ('none', 'No record in this output')
    assert _cells(context, 'meta_country')['VC_KENYA_003'] == ('na', 'NA')
    assert _cells(context, 'meta_collection_year')['VC_HAITI_001'] == ('cat', '2024')
    assert _cells(context, 'meta_collection_year')['VC_KENYA_003'] == ('na', 'Not recorded')


def test_unexpected_supplied_values_remain_verbatim_and_invalid_date_is_not_a_year(tmp_path):
    context = _context(tmp_path,
        'sample_id,country,collection_date,specimen_type,custom_note\n'
        'VC_HAITI_001,unknown,20240101,nonstandard specimen,keep this source field\n')
    before = deepcopy(context['model'])
    original = deepcopy(context['raw_sources'])
    evidence_matrix(context['model'], context['raw_sources'])
    # This presentation layer never rewrites raw fields or inferred/model fields.
    assert context['model'] == before
    assert context['raw_sources'] == original
    assert _cells(context, 'meta_country')['VC_HAITI_001'] == ('cat', 'unknown')
    assert _cells(context, 'meta_specimen_type')['VC_HAITI_001'] == ('cat', 'nonstandard specimen')
    assert _cells(context, 'meta_collection_year')['VC_HAITI_001'] == (
        'na', 'Collection date unavailable: 20240101')
    columns = _metadata_columns(context)
    assert columns['meta_collection_year']['summary']['recorded'] == 0
    assert columns['meta_collection_year']['summary']['source_records'] == 1
    record = next(record for record in context['model']['samples'][0]['records']
                  if record['source'] == 'metadata')
    assert record['fields']['collection_date'] == '20240101'
    assert record['fields']['custom_note'] == 'keep this source field'


def test_categorical_summaries_do_not_count_unassessed_typing_fields_as_values(tmp_path):
    # The categorical summary is shared by metadata and existing typing columns.
    # A supplied row alone is not a recorded serogroup or biotype call.
    typing = ('sample\toverall_status\tspecies_confirmation\tserogroup\tbiotype\tctx_prophage\tsxt_element\n'
              'A\tnot_run\tnot_run\tnot_run\tnot_run\tnot_run\tnot_run\n')
    context = gr.build_context(_args(str(tmp_path), typing=_write(str(tmp_path), 'typing.tsv', typing)))
    columns = {c['key']: c for c in context['views']['overview']['matrix']['columns']}
    for key in ('typing_serogroup', 'typing_biotype'):
        assert columns[key]['summary']['recorded'] == 0
        assert columns[key]['summary']['source_records'] == 1
        assert columns[key]['summary']['text'] == '0/1'
