"""Executive overview view model: the cohort evidence matrix.

The matrix puts every report sample on one row and every supplied evidence
field in a column, grouped as metadata, quality control, characterisation,
virulence markers, AMR drug classes, comparative outputs and review flags. It
only re-displays values already present in the per-sample report model
(``report_model.build_model``): nothing is inferred, reconciled or scored.

Cell states keep the report's missing-data vocabulary distinct:
``yes`` (reported present / detected / included), ``no`` (assessed, not
reported), ``na`` (record present but not assessed or value unavailable),
``none`` (no record for this sample in that output), ``amb`` (a value outside
the expected vocabulary, shown verbatim), status tones for QC and palette tones
for categorical fields.

Large cohorts stay compact: cells are drawn as one SVG path per column and
state, and vertically adjacent identical cells are merged once rows become
thinner than a usable glyph. No sample is dropped.
"""
from collections import Counter, OrderedDict

from report_model import is_missing

STATE_CLASS = {
    'yes': 'cf-ev-yes', 'no': 'cf-ev-no', 'na': 'cf-ev-na', 'none': 'cf-ev-none',
    'amb': 'cf-ev-amb', 'review': 'cf-ev-review',
}
STATE_LABEL = OrderedDict([
    ('yes', 'Reported present, detected or included'),
    ('no', 'Assessed, not reported'),
    ('na', 'Not assessed or value unavailable'),
    ('none', 'No record in this output'),
    ('amb', 'Other or unexpected value (shown verbatim)'),
    ('review', 'Records requiring review'),
])
STATUS_TONE = {'pass': 's-pass', 'warn': 's-warn', 'fail': 's-fail', 'not_assessed': 's-na'}
STATUS_LABEL = {'pass': 'Pass', 'warn': 'Warning', 'fail': 'Fail', 'not_assessed': 'Not assessed'}
GROUP_LABELS = OrderedDict([
    ('metadata', 'Metadata'), ('qc', 'Quality'), ('typing', 'Characterisation'),
    ('virulence', 'Virulence markers'), ('amr', 'AMR drug classes'),
    ('comparative', 'Comparative'), ('review', 'Review'),
])
GROUP_SHORT = {'metadata': 'Meta', 'qc': 'QC', 'typing': 'Typing', 'virulence': 'Vir.', 'amr': 'AMR',
               'comparative': 'Comp.', 'review': ''}
TYPING_FIELDS = [('species_confirmation', 'Species confirmation'), ('serogroup', 'Serogroup'),
                 ('biotype', 'Biotype'), ('ctx_prophage', 'CTX prophage'), ('sxt_element', 'SXT element')]
# Characterisation fields whose reported values describe presence. The cell shows
# the call (value equal to / beginning with "present", "confirmed" or "absent");
# every other value is shown verbatim as "other value". Tooltips keep the text.
TYPING_PRESENCE = {'species_confirmation', 'ctx_prophage', 'sxt_element'}
TYPING_TONES = {
    'serogroup': ['c5', 'c4', 'c6', 'c8', 'c7', 'c2', 'c3', 'c1'],
    'biotype': ['c4', 'c6', 'c8', 'c7', 'c2', 'c3', 'c1', 'c5'],
}
PRESENT_WORDS = {'present', 'yes', 'detected', 'positive', 'true', '1'}
ABSENT_WORDS = {'absent', 'no', 'not_detected', 'not detected', 'negative', 'false', '0'}
UNASSESSED_WORDS = {'', 'na', 'n/a', 'not_run', 'not run', 'not_assessed', 'not assessed', 'unknown', 'none',
                    'missing', 'unavailable', 'not_available'}


def _text(value):
    return '' if value is None else str(value).strip()


def _presence(raw):
    """Map one reported marker value to a display state without reinterpreting it."""
    value = _text(raw).casefold()
    if value in PRESENT_WORDS:
        return 'yes'
    if value in ABSENT_WORDS:
        return 'no'
    if value in UNASSESSED_WORDS:
        return 'na'
    return 'amb'


def _typing_presence(key, value):
    folded = value.casefold().strip()
    if folded in UNASSESSED_WORDS:
        return 'na'
    if key == 'species_confirmation':
        if folded == 'confirmed':
            return 'yes'
        return 'no' if folded in ('not confirmed', 'not_confirmed', 'unconfirmed') else 'amb'
    if folded == 'present' or folded.startswith('present '):
        return 'yes'
    if folded == 'absent' or folded.startswith('absent '):
        return 'no'
    return 'amb'


def _geometry(n):
    """Row height, cell width, label visibility and run merging for n samples."""
    if n <= 12:
        return {'row': 26, 'cell': 24, 'labels': True, 'merge': False, 'glyphs': True}
    if n <= 40:
        return {'row': 20, 'cell': 20, 'labels': True, 'merge': False, 'glyphs': True}
    if n <= 90:
        return {'row': 13, 'cell': 16, 'labels': True, 'merge': False, 'glyphs': False}
    if n <= 180:
        return {'row': 7, 'cell': 15, 'labels': False, 'merge': True, 'glyphs': False}
    return {'row': 4, 'cell': 15, 'labels': False, 'merge': True, 'glyphs': False}


class _Column(object):
    """One evidence field; ``cells`` maps sample id to (state, tone, label)."""

    def __init__(self, key, label, group, kind, source):
        self.key, self.label, self.group, self.kind, self.source = key, label, group, kind, source
        self.cells = {}
        self.values = OrderedDict()   # categorical label -> tone

    def put(self, sample_id, state, label, tone=None):
        self.cells[sample_id] = (state, tone, label)

    def summary(self, ids):
        states = [self.cells.get(sample_id, ('none', None, ''))[0] for sample_id in ids]
        recorded = sum(1 for state in states if state != 'none')
        if self.kind == 'categorical':
            # A source row with an empty/unavailable field is not a recorded
            # categorical value. Keep row presence separate from field coverage.
            source_records = recorded
            recorded = sum(1 for state in states if state == 'cat')
            distinct = len({self.cells[s][2] for s in ids if s in self.cells and self.cells[s][0] == 'cat'})
            return {'text': '{}/{}'.format(recorded, len(ids)), 'title': '{} of {} recorded; {} distinct value(s)'.format(
                recorded, len(ids), distinct), 'recorded': recorded, 'source_records': source_records,
                    'fraction': recorded / float(len(ids)) if ids else 0}
        if self.kind == 'status':
            passed = sum(1 for s in ids if s in self.cells and self.cells[s][2] == 'Pass')
            assessed = sum(1 for s in ids if s in self.cells and self.cells[s][2] in ('Pass', 'Warning', 'Fail'))
            return {'text': '{}/{}'.format(passed, assessed) if assessed else '—',
                    'title': '{} strict pass of {} assessed; {} with a record'.format(passed, assessed, recorded),
                    'recorded': recorded, 'fraction': passed / float(assessed) if assessed else 0}
        if self.kind == 'review':
            flagged = sum(1 for state in states if state == 'review')
            return {'text': str(flagged), 'title': '{} sample(s) with records to review'.format(flagged),
                    'recorded': recorded, 'fraction': flagged / float(len(ids)) if ids else 0}
        positive = sum(1 for state in states if state == 'yes')
        assessed = sum(1 for state in states if state in ('yes', 'no'))
        return {'text': '{}/{}'.format(positive, assessed) if assessed else '—',
                'title': '{} reported of {} assessed; {} with a record'.format(positive, assessed, recorded),
                'recorded': recorded, 'fraction': positive / float(assessed) if assessed else 0}


def _order(model, raw):
    """Sample order: supplied tree tip order when a tree exists, else cluster then id."""
    samples = model.get('samples') or []
    ids = [item['id'] for item in samples]
    view = raw.get('tree_view') or {}
    tip_rank = {}
    if view.get('status') == 'ok':
        leaves = [node.get('label') for node in view.get('nodes') or [] if node.get('leaf')]
        for item in samples:
            positions = [leaves.index(label) for label in item['comparative'].get('tree') or [] if label in leaves]
            if positions:
                tip_rank[item['id']] = min(positions)
    if tip_rank:
        rule = 'Rows follow the tip order of the supplied tree; samples without a tip follow in identifier order.'
        ordered = sorted(ids, key=lambda sid: (0, tip_rank[sid], '') if sid in tip_rank else (1, 0, sid))
        return ordered, rule, 'tree'
    by_id = {item['id']: item for item in samples}

    def cluster_key(sample_id):
        cluster = by_id[sample_id].get('cluster') or {}
        kind = {'multi_sample': 0, 'singleton': 1, 'unassigned': 2}.get(cluster.get('kind'), 3)
        return (kind, _text(cluster.get('cluster_id')), sample_id)
    if any(item.get('cluster') for item in samples):
        return sorted(ids, key=cluster_key), 'Rows are grouped by reported cluster, then sample identifier.', 'cluster'
    return sorted(ids), 'Rows are ordered by sample identifier.', 'id'


def _columns(model):
    samples = model.get('samples') or []
    palettes = model.get('palettes') or {}
    columns = []

    def categorical(key, label, group, field, source):
        palette = (palettes.get(field) or {}).get('values') or {}
        column = _Column(key, label, group, 'categorical', source)
        for item in samples:
            value = _text((item.get('derived') or {}).get(field))
            if source == 'metadata':
                # Derived display fields contain placeholders even without a
                # metadata row. Only the supplied metadata establishes presence.
                if source not in (item.get('sources') or []):
                    continue
                raw_field = 'collection_date' if field == 'collection_year' else field
                supplied = _text((item.get('meta') or {}).get(raw_field))
                if is_missing(supplied):
                    column.put(item['id'], 'na', supplied or 'Not recorded')
                    continue
                if is_missing(value):
                    # Invalid dates have no derived year. Retain the supplied
                    # date in cell details without inventing or repairing a year.
                    column.put(item['id'], 'na', 'Collection date unavailable: ' + supplied
                               if field == 'collection_year' else supplied)
                    continue
            elif not value:
                if source in item['sources']:
                    column.put(item['id'], 'na', 'Not recorded')
                continue
            entry = palette.get(value) or {}
            tone = entry.get('token') or 'other'
            column.put(item['id'], 'cat', value, tone)
            column.values.setdefault(value, tone)
        return column

    meta_fields = [('country', 'Country', 'country'), ('collection_year', 'Collection year', 'collection_year'),
                   ('specimen_type', 'Specimen', 'specimen_type')]
    if any('metadata' in (item.get('sources') or []) for item in samples):
        for key, label, field in meta_fields:
            columns.append(categorical('meta_' + key, label, 'metadata', field, 'metadata'))

    for key, label, record_key in [('genome_qc', 'Genome QC', 'genome_qc'), ('seq_qc', 'Mapping-sequence QC', 'seq_qc')]:
        if not any(item.get(record_key) for item in samples):
            continue
        column = _Column(key, label, 'qc', 'status', record_key)
        for item in samples:
            record = item.get(record_key)
            if not record:
                continue
            status = record.get('status')
            if status in STATUS_TONE:
                column.put(item['id'], 'status', STATUS_LABEL[status], STATUS_TONE[status])
            else:
                column.put(item['id'], 'na', _text(record.get('raw_status')) or 'Not recorded')
        columns.append(column)

    if any(item.get('typing') for item in samples):
        for key, label in TYPING_FIELDS:
            kind = 'presence' if key in TYPING_PRESENCE else 'categorical'
            column = _Column('typing_' + key, label, 'typing', kind, 'typing')
            counts = Counter()
            for item in samples:
                record = item.get('typing')
                if not record:
                    continue
                field = (record.get('fields') or {}).get(key) or {}
                value = _text(field.get('value'))
                if not field.get('assessed') or not value:
                    column.put(item['id'], 'na', value or 'Not assessed')
                elif kind == 'presence':
                    column.put(item['id'], _typing_presence(key, value), value)
                else:
                    counts[value] += 1
                    column.put(item['id'], 'cat', value)
            if kind == 'categorical':
                # Tones by frequency, then value, so sample order never repaints a category.
                ranked = sorted(counts, key=lambda value: (-counts[value], value.casefold()))
                tones = TYPING_TONES[key]
                lookup = {value: tones[i] if i < len(tones) else 'other' for i, value in enumerate(ranked)}
                for sample_id, (state, _tone, value) in list(column.cells.items()):
                    if state == 'cat':
                        column.cells[sample_id] = (state, lookup[value], value)
                for value in ranked:
                    column.values[value] = lookup[value]
            if column.cells:
                columns.append(column)

    markers = OrderedDict()
    for item in samples:
        for marker in ((item.get('virulence') or {}).get('markers') or {}):
            markers.setdefault(marker, None)
    for marker in markers:
        column = _Column('vir_' + marker, marker, 'virulence', 'presence', 'virulence')
        for item in samples:
            record = item.get('virulence')
            if not record:
                continue
            raw_value = (record.get('markers') or {}).get(marker)
            column.put(item['id'], _presence(raw_value), _text(raw_value) or 'Not recorded')
        columns.append(column)

    classes = OrderedDict()
    for item in samples:
        for class_key, entry in (((item.get('amr') or {}).get('classes')) or {}).items():
            classes.setdefault(class_key, entry.get('label') or class_key)
    amr_states = {'detected': 'yes', 'not_detected': 'no', 'not_assessed': 'na', 'unavailable': 'na'}
    for class_key, label in classes.items():
        column = _Column('amr_' + class_key, label, 'amr', 'presence', 'amr')
        for item in samples:
            record = item.get('amr')
            if not record:
                continue
            entry = (record.get('classes') or {}).get(class_key) or {}
            state = amr_states.get(entry.get('state'), 'amb')
            genes = ', '.join(entry.get('genes') or [])
            text = {'yes': 'Marker detected' + (': ' + genes if genes else ''), 'no': 'No marker reported',
                    'na': 'Not assessed or result unavailable'}.get(state, _text(entry.get('raw')) or 'Unrecognised value')
            column.put(item['id'], state, text)
        columns.append(column)
    if any(item.get('amr') for item in samples):
        column = _Column('amr_sxt_mdr', 'SXT-associated MDR pattern', 'amr', 'presence', 'amr')
        for item in samples:
            record = item.get('amr')
            if not record:
                continue
            entry = record.get('sxt_mdr') or {}
            state = amr_states.get(entry.get('state'), 'amb')
            markers_text = ', '.join(entry.get('markers') or [])
            text = {'yes': 'Pattern reported' + (': ' + markers_text if markers_text else ''),
                    'no': 'Pattern not reported', 'na': 'Not assessed'}.get(state, _text(entry.get('raw')) or 'Unrecognised value')
            column.put(item['id'], state, text)
        columns.append(column)

    sources = {row.get('key'): row.get('state') for row in model.get('availability') or []}
    comparative = [('tree', 'In supplied tree', 'tree'), ('snp_matrix', 'In SNP matrix', 'snp_matrix'),
                   ('cgmlst_matrix', 'In cgMLST matrix', 'cgmlst_matrix')]
    for key, label, source in comparative:
        if sources.get(source) not in ('available', 'partial'):
            continue
        column = _Column('cmp_' + key, label, 'comparative', 'presence', source)
        for item in samples:
            present = bool((item.get('comparative') or {}).get(key))
            column.put(item['id'], 'yes' if present else 'no', 'Included' if present else 'Not included')
        columns.append(column)
    if any(item.get('cluster') for item in samples):
        column = categorical('cmp_cluster', 'Reported cluster', 'comparative', 'cluster', 'cluster')
        columns.append(column)

    if any(item.get('flags') for item in samples):
        column = _Column('review', 'Records to review', 'review', 'review', 'model')
        for item in samples:
            flags = item.get('flags') or []
            if flags:
                column.put(item['id'], 'review', '; '.join(flag['title'] for flag in flags))
            else:
                column.put(item['id'], 'no', 'No review flags')
        columns.append(column)
    return columns


def _cell_class(state, tone):
    if state in ('cat', 'status'):
        return 'cf-tone-' + (tone or 'other')
    return STATE_CLASS.get(state, 'cf-ev-amb')


def _rect(x, y, w, h):
    return 'M{:g} {:g}h{:g}v{:g}h{:g}z'.format(x, y, w, h, -w)


GLYPHS = {
    # glyph -> path drawn centred on (0, 0) for a 12px box
    'check': 'm-3.6 .2 2.4 2.4 4.8-5', 'cross': 'm-3 -3 6 6m0-6-6 6', 'warn': 'm0-3.8v4.4m0 2.6v.2',
    'dash': 'm-3 0h6', 'dot': 'm-.01 0h.02', 'q': 'm-2.2-1.6c.3-1.6 4.4-1.6 4.4.6 0 1.6-2.2 1.5-2.2 3m0 2.2v.2',
}


def _glyph(state, label):
    if state == 'status':
        return {'Pass': 'check', 'Warning': 'warn', 'Fail': 'cross', 'Not assessed': 'dash'}.get(label)
    return {'yes': 'check', 'no': 'dash', 'amb': 'q', 'review': 'warn'}.get(state)


def evidence_matrix(model, raw):
    """Server-rendered geometry plus a compact per-cell code table for tooltips."""
    samples = model.get('samples') or []
    ids, order_rule, order_kind = _order(model, raw)
    columns = _columns(model)
    n = len(ids)
    if not n or not columns:
        return {'status': 'empty', 'reason': 'No sample records were supplied.' if not n else
                'No evidence fields were supplied for these samples.', 'n': n}
    geo = _geometry(n)
    row_h, cell_w = geo['row'], geo['cell']
    gap = 0 if geo['merge'] else 2
    longest = max(len(sample_id) for sample_id in ids)
    label_w = min(196, max(96, int(longest * 7.4) + 22)) if geo['labels'] else 26
    header_h = 150
    group_gap = 12
    x = label_w
    col_meta, groups = [], []
    previous_group = None
    for index, column in enumerate(columns):
        if column.group != previous_group:
            if previous_group is not None:
                x += group_gap
            groups.append({'key': column.group, 'label': GROUP_LABELS[column.group], 'x': x, 'count': 0})
            previous_group = column.group
        groups[-1]['count'] += 1
        col_meta.append({'index': index, 'key': column.key, 'label': column.label, 'group': column.group,
                         'kind': column.kind, 'x': x, 'cx': x + cell_w / 2.0,
                         'summary': column.summary(ids), 'source': column.source})
        x += cell_w
    width = x + 86  # room for the last rotated column headings
    for group in groups:
        group['width'] = group['count'] * cell_w
        group['cx'] = group['x'] + group['width'] / 2.0
        # Uppercase 10.5px labels need ~7.6px per character; shorten rather than overlap.
        room = group['width'] + group_gap - 4
        short = GROUP_SHORT[group['key']]
        group['display'] = (group['label'] if len(group['label']) * 7.6 <= room
                            else short if len(short) * 7.6 <= room else '')
    top = header_h
    height = top + n * row_h + (34 if n <= 9 else 18)
    paths = OrderedDict()
    glyphs = OrderedDict()
    codes = []
    legend_values = OrderedDict()
    for column, meta in zip(columns, col_meta):
        values = []      # tooltip dictionary for this column
        value_index = {}
        column_codes = []
        run = None
        for row_index, sample_id in enumerate(ids):
            state, tone, label = column.cells.get(sample_id, ('none', None, 'No record in this output'))
            css = _cell_class(state, tone)
            key = (state, label)
            if key not in value_index:
                value_index[key] = len(values)
                values.append([state, label, tone])
            column_codes.append(value_index[key])
            y = top + row_index * row_h
            if geo['merge']:
                if run and run[0] == css and run[2] == row_index:
                    run[2] = row_index + 1
                else:
                    if run:
                        paths.setdefault(run[0], []).append(_rect(meta['x'] + 1, top + run[1] * row_h, cell_w - 2,
                                                                  (run[2] - run[1]) * row_h))
                    run = [css, row_index, row_index + 1]
            else:
                paths.setdefault(css, []).append(_rect(meta['x'] + gap / 2.0, y + gap / 2.0, cell_w - gap,
                                                       row_h - gap))
                if geo['glyphs']:
                    glyph = _glyph(state, label)
                    if glyph:
                        tone_class = 'review' if state == 'review' else 'dark' if state in ('no', 'amb') or css in (
                            'cf-tone-s-warn', 'cf-tone-s-na') else 'light'
                        glyphs.setdefault((glyph, tone_class), []).append('M{:g} {:g}{}'.format(
                            meta['cx'], y + row_h / 2.0, GLYPHS[glyph]))
            if state == 'cat':
                legend_values.setdefault(column.key, OrderedDict()).setdefault(label, tone)
        if run:
            paths.setdefault(run[0], []).append(_rect(meta['x'] + 1, top + run[1] * row_h, cell_w - 2,
                                                      (run[2] - run[1]) * row_h))
        meta['values'] = values
        codes.append(column_codes)
    by_id = {item['id']: item for item in samples}
    rows = []
    for row_index, sample_id in enumerate(ids):
        item = by_id[sample_id]
        rows.append({'id': sample_id, 'y': top + row_index * row_h, 'cy': top + row_index * row_h + row_h / 2.0,
                     'flags': len(item.get('flags') or []),
                     'label': sample_id if len(sample_id) <= 26 else sample_id[:24] + '…'})
    states_present = OrderedDict()
    for column, meta in zip(columns, col_meta):
        for state, _label, _tone in meta['values']:
            if state in STATE_LABEL:
                states_present[state] = STATE_LABEL[state]
    status_present = OrderedDict()
    for column in columns:
        if column.kind == 'status':
            for state, tone, label in column.cells.values():
                if state == 'status':
                    status_present[label] = tone
    categorical_legends = []
    for column in columns:
        if column.kind == 'categorical' and column.key in legend_values:
            entries = [{'label': label, 'token': tone} for label, tone in legend_values[column.key].items()]
            categorical_legends.append({'label': column.label, 'entries': entries[:12],
                                        'more': max(0, len(entries) - 12)})
    omitted = [row.get('label') for row in model.get('availability') or []
               if row.get('state') in ('not_performed', 'not_supplied', 'empty', 'invalid', 'failed')]
    return {
        'status': 'ok', 'n': n, 'ids': ids, 'order_rule': order_rule, 'order_kind': order_kind,
        'width': width, 'height': height, 'top': top, 'row_h': row_h, 'cell_w': cell_w, 'label_w': label_w,
        'labels': geo['labels'], 'merged': geo['merge'], 'groups': groups, 'columns': col_meta, 'rows': rows,
        'paths': [{'cls': css, 'd': ''.join(parts)} for css, parts in paths.items()],
        'glyphs': [{'glyph': glyph, 'tone': tone, 'd': ''.join(parts)} for (glyph, tone), parts in glyphs.items()],
        'states': [{'state': state, 'label': label, 'cls': STATE_CLASS[state]} for state, label in states_present.items()],
        'status_legend': [{'label': label, 'token': tone} for label, tone in status_present.items()],
        'categorical_legends': categorical_legends, 'omitted': omitted,
        'codes': codes,
        'summary_y': top + n * row_h + 10,
        'summary_numbers': n <= 9,
        'field_count': len(columns),
    }


def _timestamp(value):
    """Readable 'YYYY-MM-DD HH:MM UTC' for ISO-8601 UTC stamps; other text verbatim."""
    text = _text(value)
    if 'T' in text and (text.endswith('Z') or text.endswith('+00:00')):
        date, _, clock = text.partition('T')
        return '{} {} UTC'.format(date, clock[:5])
    return text or 'Not recorded'


def build_overview_view(ctx, model, raw):
    """Return a JSON-serialisable dict consumed by the overview page partial."""
    run = ctx.get('run') or {}
    hero = {'generated': _timestamp(run.get('generated_at') or run.get('date')),
            'generated_iso': _text(run.get('generated_at') or run.get('date'))}
    matrix = evidence_matrix(model, raw)
    lookup = None
    if matrix.get('status') == 'ok':
        # Compact tooltip table: per column, the distinct (state, label) values and per-row indexes.
        lookup = {'ids': matrix['ids'], 'columns': [
            {'label': column['label'], 'group': GROUP_LABELS[column['group']],
             'values': [[state, label] for state, label, _tone in column['values']],
             'codes': _codes(codes)}
            for column, codes in zip(matrix['columns'], matrix['codes'])]}
    return {'hero': hero, 'matrix': matrix, 'matrix_lookup': lookup}


CODE_ALPHABET = '0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def _codes(indexes):
    """One character per cell while a column has at most 62 distinct values, else a list."""
    if all(index < len(CODE_ALPHABET) for index in indexes):
        return ''.join(CODE_ALPHABET[index] for index in indexes)
    return list(indexes)
