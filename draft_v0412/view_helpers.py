"""Draft helpers for v0.4.12; integration with v0.4.11 is pending."""
from __future__ import annotations

import math
from html import escape
import pandas as pd

UNAVAILABLE = 'Unavailable (not decoded)'


def id_values(frame, column):
    """Keep unknown values distinct from NoID, including absent columns."""
    series = frame[column] if column in frame else pd.Series('', index=frame.index)
    clean = series.fillna('').astype(str).str.strip()
    return clean.where(clean.ne(''), UNAVAILABLE)


def filter_id_types(frame, per_raw=None, overall=None):
    """None means unrestricted; [] means none. Both filters use AND."""
    mask = pd.Series(True, index=frame.index, dtype=bool)
    for column, selected in [('id_type', per_raw), ('id_type_overall', overall)]:
        if selected is not None:
            mask &= id_values(frame, column).isin(selected)
    return frame.loc[mask].copy()


def axis_range(low, high):
    """Validate manual limits without changing analytical data."""
    low, high = float(low), float(high)
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ValueError('Axis minimum must be finite and below maximum.')
    return [low, high]


def label_lanes(peaks, x_range, plot_width=900, font_size=12):
    """Pack complete labels into non-overlapping horizontal intervals per lane.

    Peaks are dictionaries with rt, intensity, and optional label. Width is
    a conservative estimate; the renderer should honor the chosen plot width.
    No labels inside the RT range are discarded, including coincident RTs.
    """
    low, high = axis_range(*x_range)
    if plot_width <= 0 or font_size <= 0:
        raise ValueError('Positive width and font size required.')
    lanes, labels = [], []
    for peak in sorted(peaks, key=lambda p: float(p['rt'])):
        rt = float(peak['rt'])
        if not low <= rt <= high:
            continue
        lines = [f'{rt:.3f} min'] + str(peak.get('label') or '').splitlines()
        lines = [line for line in lines if line]
        width = max(len(line) for line in lines) * font_size + 20
        if width > plot_width:
            raise ValueError('Increase plot width or wrap long labels before layout.')
        center = (rt - low) / (high - low) * plot_width
        left = min(max(center - width / 2, 0), plot_width - width)
        right = left + width
        lane = next((i for i, intervals in enumerate(lanes)
                     if all(right + 8 <= a or left >= b + 8 for a, b in intervals)), len(lanes))
        if lane == len(lanes):
            lanes.append([])
        lanes[lane].append((left, right))
        labels.append(dict(peak, rt=rt, lines=lines, lane=lane, left=left, right=right,
                           label_x=low + (left + right) / 2 / plot_width * (high - low)))
    return labels


def annotate_chromatogram(fig, peaks, x_range, y_range=None, plot_width=900, font_size=12):
    """Add a reserved annotation strip above an existing Plotly figure.

    Call with original peak metadata combined into each label. Returns a new
    figure; no chromatographic integration or mapping is altered. Fixed width
    is intentional for the lane calculation; resize requires recalculation.
    """
    import plotly.graph_objects as go
    out = go.Figure(fig)
    limits = axis_range(*x_range)
    labels = label_lanes(peaks, limits, plot_width, font_size)
    lane_height = max((len(p['lines']) for p in labels), default=1) * (font_size + 5) + 10
    lane_count = max((p['lane'] for p in labels), default=-1) + 1
    body_height = 420
    strip = lane_count * lane_height + 12
    out.update_layout(width=plot_width + 120, height=body_height + strip + 100,
                      autosize=False, margin=dict(l=80, r=40, t=strip+40, b=60),
                      showlegend=out.layout.showlegend)
    out.update_xaxes(range=limits, autorange=False)
    if y_range is not None:
        out.update_yaxes(range=axis_range(*y_range), autorange=False)
    for p in labels:
        # Label boxes sit outside the plot; vertical separation is in pixels.
        out.add_annotation(x=p['label_x'], xref='x', y=1, yref='paper',
                           yshift=6+p['lane']*lane_height, yanchor='bottom',
                           text='<br>'.join(escape(s) for s in p['lines']),
                           showarrow=False, font=dict(size=font_size), align='center',
                           bgcolor='white', bordercolor='#cccccc', borderpad=3)
        out.add_shape(type='line', xref='x', yref='paper', x0=p['rt'], x1=p['rt'],
                      y0=0.98, y1=1, line=dict(color='#888888', width=1), layer='below')
    return out
