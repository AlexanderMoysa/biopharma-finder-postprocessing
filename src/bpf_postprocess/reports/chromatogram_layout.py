"""Display-only range validation and collision-free vertical annotation lanes.

Every integrated peak gets its own vertical lane. This intentionally trades
height for readability, even for coincident RTs. No peaks are silently dropped
except those outside the requested RT view or with invalid RT.
"""
from __future__ import annotations
import math
import textwrap
from html import escape
import numpy as np


def axis_range(low, high):
    low, high = float(low), float(high)
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ValueError('Axis minimum must be finite and below maximum.')
    return (low, high)


def data_range(values):
    vals = np.asarray(list(values), dtype=float)
    vals = vals[np.isfinite(vals)]
    if not len(vals): return (0., 1.)
    lo, hi = float(vals.min()), float(vals.max())
    if lo == hi:
        pad = max(abs(lo)*.05, .01)
        return (lo-pad, hi+pad)
    return lo, hi


def label_lanes(peaks, x_range, wrap_chars=34):
    """RT + full label, with no truncation; deterministic distinct vertical rows."""
    lo, hi = axis_range(*x_range)
    labels = []
    offset = 8
    for p in sorted(peaks, key=lambda p: float(p['rt'])):
        rt = float(p['rt'])
        if not math.isfinite(rt) or not lo <= rt <= hi: continue
        label = str(p.get('label') or '')
        lines = [f'{rt:.3f} min']
        for line in label.splitlines():
            lines.extend(textwrap.wrap(line, width=wrap_chars, break_long_words=True,
                                       break_on_hyphens=False, replace_whitespace=False) or [''])
        frac = (rt-lo)/(hi-lo)
        # Align near edges to keep the full text inside the chart at normal widths.
        anchor = 'left' if frac < .25 else 'right' if frac > .75 else 'center'
        height = 16*len(lines)+12
        labels.append(dict(p, rt=rt, lines=lines, anchor=anchor,
                           offset=offset, height=height))
        offset += height
    return labels, offset


def add_peak_labels(fig, peaks, x_range, y_range=None, *, body_height=420):
    """Place peak labels in dedicated space, above the signal and below title.

    Unique vertical lanes avoid label-label overlap during Plotly zoom as well.
    Manual RT controls recompute labels, anchors and margins for the selected range.
    """
    import plotly.graph_objects as go
    out = go.Figure(fig)
    labels, strip = label_lanes(peaks, x_range)
    if not labels: strip = 0
    out.update_layout(height=body_height+strip+185,
                      margin=dict(l=75,r=80,t=strip+55,b=130),
                      title=dict(y=1., yanchor='top'),
                      legend=dict(orientation='h',y=-.20,yanchor='top'))
    out.update_xaxes(range=list(axis_range(*x_range)), autorange=False)
    if y_range is not None:
        out.update_layout(yaxis=dict(range=list(axis_range(*y_range)),autorange=False))
    for p in labels:
        c=p.get('color','#555555')
        out.add_annotation(x=p['rt'], xref='x', y=1, yref='paper',
                           yshift=p['offset'], yanchor='bottom', xanchor=p['anchor'],
                           text='<br>'.join(escape(s) for s in p['lines']),
                           showarrow=False, font=dict(size=10,color=c), align='center',
                           bgcolor='white',bordercolor=c,borderpad=2)
        # A subtle vertical guide connects the RT marker to the upper boundary;
        # it stays behind the data and never crosses another annotation box.
        if p.get('y') is not None and math.isfinite(float(p['y'])):
            out.add_shape(type='line',xref='x',yref='paper',x0=p['rt'],x1=p['rt'],
                          y0=0,y1=1,line=dict(color=c,width=1,dash='dot'),opacity=.25,layer='below')
    return out
