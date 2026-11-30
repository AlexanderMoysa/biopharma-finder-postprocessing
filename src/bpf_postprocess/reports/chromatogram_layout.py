"""White chromatograms with RT labels anchored to actual UV peak heights."""
from __future__ import annotations
import math
from html import escape
import numpy as np


def axis_range(low, high):
    low, high = float(low), float(high)
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ValueError('Axis minimum must be finite and below maximum.')
    return low, high


def data_range(values):
    vals = np.asarray(list(values), dtype=float)
    vals = vals[np.isfinite(vals)]
    if not len(vals): return (0., 1.)
    lo, hi = float(vals.min()), float(vals.max())
    if lo == hi:
        pad = max(abs(lo)*.05, .01)
        return (lo-pad, hi+pad)
    return lo, hi


def visible_peaks(peaks, x_range, y_range=None):
    """Only annotate visible apexes; all markers and source records are retained."""
    lo, hi = axis_range(*x_range)
    for p in sorted(peaks, key=lambda p: float(p['rt'])):
        rt, y = float(p['rt']), float(p['y'])
        if not (math.isfinite(rt) and math.isfinite(y) and lo <= rt <= hi): continue
        if y_range is not None and not y_range[0] <= y <= y_range[1]: continue
        yield dict(p, rt=rt, y=y)


def peak_text(p):
    return [f"{p['rt']:.3f} min", *str(p.get('label') or '').splitlines()] if not p.get('rt_only') else [f"{p['rt']:.3f}"]


def add_peak_labels(fig, peaks, x_range, y_range=None, *, body_height=None, native_auto_x=False, native_auto_y=False):
    """Restore v0.4.11 apex-relative arrows, not a separate annotation strip.

    RT and peptide text are kept intact. Nearby labels are locally staggered;
    very dense overlays may still require RT zoom. Manual limits remain exact.
    """
    import plotly.graph_objects as go
    out = go.Figure(fig)
    xr = axis_range(*x_range)
    yr = axis_range(*y_range) if y_range is not None else None
    labels = list(visible_peaks(peaks, xr, yr))
    height = body_height or out.layout.height or 560
    # Keep the original trace styling and legend; do not modify secondary axis data.
    out.update_layout(template='plotly_white', height=height, paper_bgcolor='white',
                      plot_bgcolor='white', font=dict(color='#202020'),
                      hoverlabel=dict(bgcolor='white', font_color='#202020'))
    if not out.layout.margin.t:
        out.update_layout(margin=dict(l=65, r=75 if 'yaxis2' in out.layout else 30, t=48, b=65))
    out.update_xaxes(range=list(xr), autorange=False, gridcolor='#e5e5e5',
                     tickfont=dict(color='#202020'), title_font=dict(color='#202020'))
    out.update_yaxes(gridcolor='#e5e5e5', tickfont=dict(color='#202020'), title_font=dict(color='#202020'))
    # Modest display-only headroom for apex labels. Do not mix MS secondary axis values.
    values=[]
    for tr in out.data:
        if getattr(tr,'yaxis',None) not in (None,'y','y1') or tr.x is None or tr.y is None: continue
        x=np.asarray(tr.x,dtype=float); y=np.asarray(tr.y,dtype=float)
        values.extend(y[(x>=xr[0])&(x<=xr[1])&np.isfinite(y)])
    if yr is None:
        lo,hi=data_range(values)
        span=hi-lo
        yr=(lo-.04*span,hi+(.32 if labels else .06)*span)
    out.update_layout(yaxis=dict(range=list(yr),autorange=False))
    # Estimate text boxes at a conservative desktop width. Try compact local
    # offsets around each actual apex. No globally increasing vertical lanes.
    width = max(300, (out.layout.width or 900)-150)
    panel_height = max(180, height-(out.layout.margin.t or 80)-(out.layout.margin.b or 80))
    boxes=[]
    for p in labels:
        lines=peak_text(p)
        rt_only=p.get('rt_only',False)
        angle=-90 if rt_only else -30
        fs=11 if rt_only else 10
        w=max(len(line) for line in lines)*fs*.62+6
        h=len(lines)*fs*1.25+6
        rad=math.radians(abs(angle))
        bw=w*math.cos(rad)+h*math.sin(rad)
        bh=w*math.sin(rad)+h*math.cos(rad)
        px=(p['rt']-xr[0])/(xr[1]-xr[0])*width
        py=(p['y']-yr[0])/(yr[1]-yr[0])*panel_height
        # First use the nearest nonintersecting position; if the available
        # manual viewport is too small, keep the label near the peak and use
        # interactive zoom/hover rather than changing the requested limits.
        # Keep x aligned to the apex for predictable placement on resize.
        # Only shift horizontally at the axis boundaries.
        edge_dx=min(max(px,bw/2+3),width-bw/2-3)-px
        offsets=[(edge_dx,dy) for dy in range(0,141,10)]
        offsets += [(edge_dx+dx,dy) for dx in (24,48,72,-24,-48) for dy in range(0,141,10)]
        best=None
        for dx,extra in offsets:
            dy=bh/2+7+extra
            cx=px+dx; cy=py+dy
            box=(cx-bw/2-2,cy-bh/2-2,cx+bw/2+2,cy+bh/2+2)
            if box[0]<0 or box[2]>width or box[3]>panel_height: continue
            if any(box[0]<b[2] and box[2]>b[0] and box[1]<b[3] and box[3]>b[1] for b in boxes): continue
            best=(dx,dy,box); break
        if best is None:
            dx=edge_dx; dy=bh/2+7
            best=(dx,dy,(px+dx-bw/2,py+7,px+dx+bw/2,py+7+bh))
        dx,dy,box=best; boxes.append(box)
        out.add_annotation(x=p['rt'], y=p['y'], xref='x', yref='y',
                           text='<br>'.join(escape(s) for s in lines),
                           showarrow=True, arrowhead=0, ax=dx, ay=-dy,
                           textangle=angle, font=dict(size=fs,color='#202020'),
                           arrowcolor=p.get('color','#666666'), arrowwidth=.8,
                           bgcolor='rgba(255,255,255,0.85)', align='center')
    # RT alignment uses the original Plotly autoranges (v0.4.11) in Auto
    # mode. Do not change the relative UV/MS vertical scale with added headroom.
    if native_auto_x:
        out.update_xaxes(range=None, autorange=True)
    if native_auto_y:
        out.update_layout(yaxis=dict(range=None, autorange=True))
    return out

def add_ms_group_markers(fig, groups, delay):
    """v0.4.11 positions: original RT and RT minus delay, on MS area axis.

    Explicit colors and original marker shapes keep the two series distinct
    when the white Plotly template is used on a dark Streamlit page.
    """
    import plotly.graph_objects as go
    if groups.empty:
        return fig
    for label, offset, color, symbol in (
        ('Original MS groups', 0, '#1764c0', 'x'),
        ('Corrected MS groups', delay, '#d62728', 'circle'),
    ):
        if offset is None:
            continue
        fig.add_trace(go.Scatter(
            x=groups.ms_rt_min-offset, y=groups.ms_group_area,
            mode='markers', name=label, text=groups.identification,
            customdata=groups.ms_rt_min,
            hovertemplate='%{text}<br>Displayed RT %{x:.6f}<br>Original RT %{customdata:.6f}<br>MS group area %{y:.3g}<extra></extra>',
            marker=dict(symbol=symbol, size=8, color=color),
        ), secondary_y=True)
    return fig


