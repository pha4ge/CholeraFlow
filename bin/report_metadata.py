"""Recorded cohort composition and temporal figures; never infer locations or incidence."""
from collections import Counter
from datetime import date
import textwrap
from report_charts import category_figure, timeline_figure


COUNTRY_YEAR_MAX_ROWS = 20
COUNTRY_YEAR_MAX_COLUMNS = 12
MISSING_METADATA = 'Not available'


def country_year_matrix(samples, max_rows=COUNTRY_YEAR_MAX_ROWS, max_columns=COUNTRY_YEAR_MAX_COLUMNS):
    """Display supplied country/year counts without creating geographic or temporal data.

    All report identifiers contribute once, including identifiers without metadata.
    Only the display is bounded: the complete non-zero combination table is retained.
    Missing category rows/columns remain distinct, labelled and visible when present.
    """
    counts = Counter((sample['derived']['country'], sample['derived']['collection_year']) for sample in samples)
    total = len(samples)
    if not total:
        return {'status': 'empty', 'total': 0, 'rows': [], 'columns': [], 'source_rows': [],
                'country_count': 0, 'year_count': 0, 'shown_records': 0, 'bounded': False}
    country_counts = Counter()
    year_counts = Counter()
    for (country, year), count in counts.items():
        country_counts[country] += count
        year_counts[year] += count
    country_order = sorted((c for c in country_counts if c != MISSING_METADATA),
                           key=lambda c: (-country_counts[c], c.casefold(), c))
    year_order = sorted((y for y in year_counts if y != MISSING_METADATA),
                        key=lambda y: (int(y) if y.isdigit() else -1, y), reverse=True)
    missing_country = MISSING_METADATA in country_counts
    missing_year = MISSING_METADATA in year_counts
    # Reserve a slot for a missing category rather than dropping missingness at scale.
    selected_countries = country_order[:max(0, max_rows - int(missing_country))]
    selected_years = sorted(year_order[:max(0, max_columns - int(missing_year))],
                            key=lambda y: (int(y) if y.isdigit() else -1, y))
    if missing_country:
        selected_countries.append(MISSING_METADATA)
    if missing_year:
        selected_years.append(MISSING_METADATA)
    country_label = lambda country: 'Country not recorded' if country == MISSING_METADATA else country
    year_label = lambda year: 'Year not recorded' if year == MISSING_METADATA else year
    label_width = max(180, min(264, max(len(country_label(c)) for c in selected_countries) * 6.2 + 34))
    cell_width = 88 if len(selected_years) <= 5 else 64
    row_height, top = 48, 100
    width = label_width + cell_width * len(selected_years) + 88
    maximum = max(counts.values())
    rows, shown_records = [], 0
    for i, country in enumerate(selected_countries):
        label = country_label(country)
        lines = textwrap.wrap(label, width=max(18, int((label_width - 24) / 6.1)), break_long_words=True) or ['']
        if len(lines) > 2:
            lines = [lines[0], lines[1][:-1] + '…']
        row = {'country': country, 'label': label, 'label_lines': lines, 'missing': country == MISSING_METADATA,
               'count': country_counts[country], 'y': top + i * row_height, 'cells': []}
        for j, year in enumerate(selected_years):
            count = counts.get((country, year), 0)
            shown_records += count
            # Zero remains a real zero count; missingness describes metadata, not count validity.
            step = 0 if not count else max(1, round(8 * count / maximum))
            row['cells'].append({'country': country, 'year': year, 'count': count,
                                  'x': label_width + j * cell_width, 'step': step,
                                  'missing_metadata': country == MISSING_METADATA or year == MISSING_METADATA,
                                  'label': '{} · {}: {} of {} sample records'.format(label, year_label(year), count, total)})
        rows.append(row)
    columns = [{'year': year, 'label': year_label(year), 'missing': year == MISSING_METADATA,
                'count': year_counts[year], 'x': label_width + j * cell_width + (cell_width - 8) / 2}
               for j, year in enumerate(selected_years)]
    source_rows = [{'country': c, 'year': y, 'country_label': country_label(c), 'year_label': year_label(y), 'count': n}
                   for (c, y), n in sorted(counts.items())]
    bounded = len(selected_countries) < len(country_counts) or len(selected_years) < len(year_counts)
    rule = ('Countries: highest sample counts, ties by exact label. Years: most recent recorded years, displayed '
            'chronologically. Missing categories are retained when present. All combinations remain in the source table.')
    return {'status': 'ok', 'total': total, 'rows': rows, 'columns': columns, 'source_rows': source_rows,
            'country_count': len(country_counts), 'year_count': len(year_counts), 'shown_records': shown_records,
            'shown_countries': len(rows), 'shown_years': len(columns), 'bounded': bounded, 'rule': rule,
            'width': round(width, 1), 'height': top + len(rows) * row_height + (132 if width < 560 else 92),
            'label_width': label_width, 'cell_width': cell_width, 'row_height': row_height, 'maximum': maximum,
            'legend_y': top + len(rows) * row_height + 24,
            'missing_legend_x': 12 if width < 560 else width - 205,
            'missing_legend_y': top + len(rows) * row_height + (72 if width < 560 else 24),
            'missing_records': sum(n for (c, y), n in counts.items() if c == MISSING_METADATA or y == MISSING_METADATA)}


def build_metadata_view(ctx, model, raw):
    samples = model['samples']
    fields = [('country', 'Country'), ('collection_date', 'Collection date'), ('specimen_type', 'Specimen')]
    completeness = [{'label': label, 'count': sum(s['derived'][key] != 'Not available' for s in samples),
                     'total': len(samples)} for key, label in fields]
    counts = Counter((s['derived']['country'], s['derived']['collection_year']) for s in samples)
    composition = []
    for field, label in [('country', 'Recorded country'), ('specimen_type', 'Recorded specimen')]:
        entries = [{'id': s['id'], 'category': s['derived'][field], 'token': s['annotations'][field]['token']}
                   for s in samples]
        chart = category_figure('metadata-' + field, entries, len(samples), field=field, width=480)
        composition.append({'title': label, 'chart': chart})
    dates = []
    for s in samples:
        try:
            day = date.fromisoformat(s['derived']['collection_date'])
            # Avoid date-axis padding crossing the supported calendar range.
            if day.year in (1, 9999):
                continue
        except (ValueError, TypeError):
            continue
        dates.append({'id': s['id'], 'date': day, 'category': s['derived']['country'],
                      'token': s['annotations']['country']['token']})
    return {'completeness': completeness, 'composition': composition,
            'timeline': timeline_figure('metadata-timeline', dates, width=1000), 'dated': len(dates),
            'undated': len(samples)-len(dates),
            'countries': len({s['derived']['country'] for s in samples if s['derived']['country'] != 'Not available'}),
            'country_year': [{'country': c, 'year': y, 'count': n} for (c, y), n in sorted(counts.items())],
            'country_year_matrix': country_year_matrix(samples)}
