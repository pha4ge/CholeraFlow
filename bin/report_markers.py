"""Faithful marker matrices with per-column assessment denominators."""

def build_markers_view(ctx, model, raw):
    samples = model['samples']
    blocks = {}
    for kind in ('virulence', 'amr'):
        if kind == 'virulence':
            keys = ctx['virulence'].get('markers', [])
            columns = [{'key': key, 'label': key} for key in keys]
        else:
            columns = [{'key': key, 'label': label} for key, _, label in ctx['amr'].get('classes', [])]
        rows = []
        for sample in samples:
            record = sample[kind]
            cells = []
            for col in columns:
                if kind == 'virulence':
                    state = record['markers'].get(col['key'], 'not_tested') if record else 'unavailable'
                    genes = []
                else:
                    call = record['classes'].get(col['key'], {}) if record else {}
                    state, genes = call.get('state', 'unavailable'), call.get('genes', [])
                cells.append({'state': state, 'detected': state in ('present', 'detected'),
                              'assessed': state in ('present', 'absent', 'detected', 'not_detected'),
                              'genes': genes})
            rows.append({'id': sample['id'], 'cells': cells, 'flags': [f for f in sample['flags'] if kind in f['evidence']]})
        for index, col in enumerate(columns):
            col['detected'] = sum(row['cells'][index]['detected'] for row in rows)
            col['assessed'] = sum(row['cells'][index]['assessed'] for row in rows)
        blocks[kind] = {'columns': columns, 'rows': rows, 'records': sum(s[kind] is not None for s in samples),
                        'assessed': sum(any(c['assessed'] for c in r['cells']) for r in rows),
                        'positive': sum(any(c['detected'] for c in r['cells']) for r in rows), 'total': len(samples)}
    blocks['typing'] = typing_profile(model)
    return blocks


# ── Species and typing profile: one row per report sample ───────────────────
TYPING_COLUMNS = [('species_confirmation', 'Species call'), ('serogroup', 'Serogroup'), ('biotype', 'Biotype'),
                  ('ctx_prophage', 'CTX prophage'), ('sxt_element', 'SXT element')]
FLAG_COLUMN = {'ctx_discordant': 'ctx_prophage', 'sxt_discordant': 'sxt_element'}


def typing_profile(model):
    """Every report sample with its supplied characterisation calls (verbatim).

    Samples without a characterisation record are kept as explicit
    "no record" rows. Presence-type calls use the same display rule as the
    overview evidence matrix; serogroup and biotype share its tones; MLST uses
    the cohort palette. Cross-source review flags mark the affected column.
    """
    from report_overview import TYPING_PRESENCE, TYPING_TONES, _typing_presence
    samples = model.get('samples') or []
    mlst_palette = ((model.get('palettes') or {}).get('mlst') or {}).get('values') or {}
    counts = {key: {} for key in TYPING_TONES}
    for sample in samples:
        fields = (sample.get('typing') or {}).get('fields') or {}
        for key in TYPING_TONES:
            field = fields.get(key) or {}
            if field.get('assessed') and field.get('value'):
                counts[key][field['value']] = counts[key].get(field['value'], 0) + 1
    tones = {}
    for key, values in counts.items():
        ranked = sorted(values, key=lambda value: (-values[value], value.casefold()))
        tones[key] = {value: TYPING_TONES[key][i] if i < len(TYPING_TONES[key]) else 'other'
                      for i, value in enumerate(ranked)}
    rows, coverage = [], {key: 0 for key, _ in TYPING_COLUMNS}
    for sample in samples:
        record = sample.get('typing')
        flagged = {FLAG_COLUMN[flag['code']]: flag for flag in sample.get('flags') or [] if flag['code'] in FLAG_COLUMN}
        cells = []
        for key, label in TYPING_COLUMNS:
            if not record:
                cells.append({'key': key, 'state': 'none', 'value': 'No record', 'tone': None, 'review': None})
                continue
            field = (record.get('fields') or {}).get(key) or {}
            value = str(field.get('value') or '').strip()
            if not field.get('assessed') or not value:
                state, tone = 'na', None
                value = value or 'Not assessed'
            elif key in TYPING_PRESENCE:
                state, tone = _typing_presence(key, value), None
                coverage[key] += 1
            else:
                state, tone = 'cat', tones[key].get(value, 'other')
                coverage[key] += 1
            review = flagged.get(key)
            cells.append({'key': key, 'state': state, 'value': value, 'tone': tone,
                          'review': review['message'] if review else None})
        mlst = (sample.get('derived') or {}).get('mlst')
        mlst_entry = mlst_palette.get(mlst) if mlst and mlst != 'Not available' else None
        cells.append({'key': 'mlst', 'state': 'cat' if mlst_entry else ('none' if not sample.get('mlst') else 'na'),
                      'value': mlst if mlst_entry else ('No record' if not sample.get('mlst') else 'Not assigned'),
                      'tone': mlst_entry['token'] if mlst_entry else None, 'review': None})
        rows.append({'id': sample['id'], 'cells': cells, 'has_record': bool(record),
                     'flags': len(flagged)})
    columns = [{'key': key, 'label': label, 'recorded': coverage[key]} for key, label in TYPING_COLUMNS]
    columns.append({'key': 'mlst', 'label': 'MLST scheme:ST',
                    'recorded': sum(1 for row in rows if row['cells'][-1]['state'] == 'cat')})
    characterised = sum(1 for row in rows if row['has_record'])
    return {'rows': rows, 'columns': columns, 'total': len(rows), 'characterised': characterised,
            'review': sum(1 for row in rows if row['flags']),
            'legend': [{'field': label, 'entries': [{'label': value, 'token': token} for value, token in tones[key].items()]}
                       for key, label in TYPING_COLUMNS if key in tones and tones[key]]}
