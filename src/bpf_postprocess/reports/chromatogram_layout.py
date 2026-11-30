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
    """Keep compact arrowless RT labels above measured UV apices.

    Peptide IDs belong to the separate figure key, not the signal panel.
    Very dense regions may require RT zoom. Manual limits remain exact.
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
        if native_auto_y:
            lo=min(0.,lo); hi=max(0.,hi)
        span=hi-lo
        yr=(lo-.04*span,hi+(.32 if labels else .06)*span)
    out.update_layout(yaxis=dict(range=list(yr),autorange=False))
    # RT labels stay directly above the measured apex, without leader lines.
    # Use vertical text to conserve horizontal space; stagger only nearby RTs.
    width=max(300,(out.layout.width or 900)-150)
    panel_height=max(180,height-(out.layout.margin.t or 80)-(out.layout.margin.b or 80))
    boxes=[]
    seen=set()
    for p in labels:
        rt=p['rt']; y=p['y']; text=f'{rt:.3f}'
        if (rt,y) in seen: continue
        seen.add((rt,y))
        px=(rt-xr[0])/(xr[1]-xr[0])*width
        py=(y-yr[0])/(yr[1]-yr[0])*panel_height
        # Place the entire vertical label above the apex. No horizontal shift.
        dy=6
        box=(px-8,py+dy,px+8,py+dy+45)
        for extra in range(0,181,9):
            candidate=6+extra
            trial=(px-8,py+candidate,px+8,py+candidate+45)
            if trial[3]>panel_height: break
            if not any(trial[0]<b[2] and trial[2]>b[0] and trial[1]<b[3] and trial[3]>b[1] for b in boxes):
                dy,box=candidate,trial
                break
        boxes.append(box)
        out.add_annotation(x=rt,y=y,xref='x',yref='y',text=text,
                           showarrow=False,yshift=dy+22,xanchor='center',yanchor='middle',
                           textangle=-90,font=dict(size=10,color='#202020'),align='center')
    # Align zero of the MS scale to UV zero, when both are visible. No data are
    # clipped or moved; only the secondary axis display changes.
    if 'yaxis2' in out.layout and yr[0]<=0<yr[1]:
        ms=[float(v) for tr in out.data if tr.yaxis=='y2' for v in tr.y if np.isfinite(v) and v>=0]
        if ms and max(ms)>0 and yr[1]>0:
            top=max(ms)*1.08
            bottom=min(0.,yr[0]/yr[1]*top)
            out.update_layout(yaxis2=dict(range=[bottom,top],autorange=False,
                tickmode='array',tickvals=np.linspace(0,top,5).tolist(),tickformat='.3s',showgrid=False))
    if native_auto_x:
        out.update_xaxes(range=None,autorange=True)
    return out

def add_ms_group_markers(fig, groups, delay, *, show_original=True, show_corrected=True):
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
        if offset is None or (label.startswith('Original') and not show_original) or (label.startswith('Corrected') and not show_corrected):
            continue
        fig.add_trace(go.Scatter(
            x=groups.ms_rt_min-offset, y=groups.ms_group_area,
            mode='markers', name=label, text=groups.identification,
            customdata=groups.ms_rt_min,
            hovertemplate='%{text}<br>Displayed RT %{x:.6f}<br>Original RT %{customdata:.6f}<br>MS group area %{y:.3g}<extra></extra>',
            marker=dict(symbol=symbol, size=8, color=color),
        ), secondary_y=True)
    return fig


