"""Presentation only: stable full feature keys, readable labels and UV ID evidence."""
from __future__ import annotations
import re
import textwrap
import pandas as pd

UV_METRIC = 'Relative UV Area (%)'
LABEL_ANGLES = {'Wrapped (horizontal)': 0, '45°': 45, '90°': 90}


def _peak_parts(feature):
    m = re.fullmatch(r'UV peak (\d+)(?: · ([\d.]+) min)?(?: · (.*))?', str(feature))
    if not m:
        return None
    no, rt, ident = m.groups()
    return int(no), float(rt) if rt is not None else float('inf'), ident or ''


def order_features(statistics, metric, order='Mean area'):
    """Never modify the feature keys or observations to order the plot."""
    means = statistics.groupby('feature')['mean'].max().sort_values(ascending=False, kind='stable')
    features = means.index.tolist()
    if metric == UV_METRIC and order == 'Retention time':
        def key(f):
            parts = _peak_parts(f)
            return (parts[1], parts[0], str(f)) if parts else (float('inf'), float('inf'), str(f))
        return sorted(features, key=key)
    return features


def uv_id_review(result):
    """Selected, matched RAW-specific labels; missing IDs are explicit, not inferred."""
    fields = ['feature', 'run', 'entity', 'main_ms_label', 'reference_main_ms_label']
    o = result.observations
    if not set(fields).issubset(o.columns):
        return pd.DataFrame(columns=fields + ['id_differs_from_reference'])
    d = o[fields].copy().drop_duplicates()
    for c in ('main_ms_label', 'reference_main_ms_label'):
        d[c] = d[c].fillna('').astype(str).str.strip()
    d['id_differs_from_reference'] = d.main_ms_label.ne(d.reference_main_ms_label)
    return d


def differing_uv_features(result):
    review = uv_id_review(result)
    return set(review.loc[review.id_differs_from_reference, 'feature'])


def label_lines(feature, metric, differing=False, width=24):
    """Full label on a bounded number of columns; no shortening by dropping residues."""
    parts = _peak_parts(feature) if metric == UV_METRIC else None
    if parts:
        no, rt, ident = parts
        head = f'Peak {no}' + (f' · {rt:.3f} min' if rt != float('inf') else '')
        label = ident or 'No reference MS ID'
        if differing:
            head += ' *'
        # Prefer natural peptide boundaries before splitting a long token.
        # Retain slash and modification notation verbatim.
        chunks = re.split(r'(?<=/)|(?=\()', label) if len(label)>width else [label]
        lines = []
        for chunk in chunks:
            if not chunk:
                continue
            lines.extend(textwrap.wrap(chunk, width=width, break_long_words=True, break_on_hyphens=False))
        return [head, *lines]
    return textwrap.wrap(str(feature), width=width, break_long_words=True, break_on_hyphens=False) or ['']


def preparation_title(result, metric):
    prep = result.catalog.preparation.dropna().unique().tolist() if 'preparation' in result.catalog else []
    suffix = f' · {prep[0]}' if len(prep)==1 else ''
    return metric + ' · Mean ± SD' + suffix


def group_id_text(review, entity, feature):
    part = review.loc[review.entity.eq(entity) & review.feature.eq(feature)]
    if part.empty:
        return ''
    labels = part.main_ms_label.replace('', 'No MS ID').value_counts(sort=False)
    return '; '.join(f'{label} ({count} RAW)' for label, count in labels.items())
