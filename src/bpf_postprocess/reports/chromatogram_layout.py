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


PEAK_LABEL_OFFSET_MAU = 10.0


def peak_text(p):
    """One vertical label: RT nearest the apex, optional complete peptide ID."""
    import textwrap
    text=f"{p['rt']:.3f}"
    if p.get('show_peptide') and p.get('label'):
        text+='  ·  '+str(p['label'])
    return textwrap.wrap(text,width=42,break_long_words=True,break_on_hyphens=False) or [text]


def label_positions(peaks, xr, yr, width, height):
    """Keep every label centered on its own UV RT; pack only vertically.

    Return (peak, lines, base_y, upward pixel offset). The estimated boxes
    are layout hints, not analytical coordinates. Never move a label in X.
    """
    seen=set(); candidates=[]
    for p in peaks:
        rt,y=p['rt'],p['y']; lines=peak_text(p)
        signature=(rt,y,tuple(lines))
        if signature in seen: continue
        seen.add(signature)
        label_y=y+PEAK_LABEL_OFFSET_MAU
        px=(rt-xr[0])/(xr[1]-xr[0])*width
        py=(label_y-yr[0])/(yr[1]-yr[0])*height
        half=7*len(lines)+3; length=max(len(line) for line in lines)*6.0+10
        candidates.append((p,lines,label_y,px,py,half,length))
    boxes=[]; placed={}
    # Lower apex first avoids pushing short low peaks over tall adjacent ones
    # unnecessarily. Preserve RT order in the returned annotations.
    for i in sorted(range(len(candidates)),key=lambda i:(candidates[i][4],candidates[i][0]['rt'])):
        p,lines,label_y,px,py,half,length=candidates[i]
        left,right=px-half,px+half
        bottom=py
        for l,b,r,t in sorted(boxes,key=lambda box:box[1]):
            if left<r and right>l and bottom<t+4 and bottom+length+4>b:
                bottom=t+4
        boxes.append((left,bottom,right,bottom+length))
        placed[i]=(p,lines,label_y,bottom-py)
    return [placed[i] for i in range(len(candidates))]


def label_extent(positions, yr, height):
    """Estimated upper edge of packed labels, in plot pixels."""
    return max(((y-yr[0])/(yr[1]-yr[0])*height+shift+
                max(map(len,lines))*6.0+10
                for _,lines,y,shift in positions),default=0.)


def fit_auto_labels(values, labels, xr, width, height, native_auto_y=False):
    """Reserve headroom in auto mode; grow the plot only for dense labels.

    Cap growth to avoid turning the whole chromatogram into a label strip.
    Extremely crowded views still require a narrower RT range.
    """
    values=list(values)
    original_height=height
    max_height=max(original_height, min(1600,original_height*2))
    for attempt in range(8):
        yr=auto_uv_range(values,labels,height,native_auto_y)
        positions=label_positions(labels,xr,yr,width,height)
        extent=label_extent(positions,yr,height)
        # Extra room for stacked labels; retain the data scale if already fit.
        for _ in range(6):
            if extent<=height-4: break
            yr=(yr[0],yr[0]+(yr[1]-yr[0])*1.15)
            positions=label_positions(labels,xr,yr,width,height)
            extent=label_extent(positions,yr,height)
        if extent<=height-4 or height>=max_height or attempt==7: break
        height=min(max_height,height+max(40,math.ceil(extent-height+12)))
    return yr,height,positions


def auto_uv_range(values, labels, panel_height, native_auto_y=False):
    lo,hi=data_range(values)
    if native_auto_y: lo=min(0.,lo); hi=max(0.,hi)
    span=hi-lo
    low=lo-.04*span
    top=hi+.06*span
    for p in labels:
        # Rotated text length is approximately 6 px per character (10 px font).
        length=max(map(len,peak_text(p)))*6.0+14
        fraction=min(.78,length/max(1,panel_height))
        top=max(top,low+(p['y']+PEAK_LABEL_OFFSET_MAU-low)/(1-fraction))
    return low,top


def add_peak_labels(fig, peaks, x_range, y_range=None, *, body_height=None, native_auto_x=False, native_auto_y=False):
    """Vertical RT and peptide IDs at measured UV apex + 10 mAU, arrowless."""
    import plotly.graph_objects as go
    out=go.Figure(fig); xr=axis_range(*x_range)
    yr=axis_range(*y_range) if y_range is not None else None
    labels=list(visible_peaks(peaks,xr,yr))
    height=body_height or out.layout.height or 560
    out.update_layout(template='plotly_white',height=height,paper_bgcolor='white',
                      plot_bgcolor='white',font=dict(color='#202020'),hoverlabel=dict(bgcolor='white',font_color='#202020'))
    if not out.layout.margin.t:
        out.update_layout(margin=dict(l=65,r=75 if 'yaxis2' in out.layout else 30,t=48,b=65))
    out.update_xaxes(range=list(xr),autorange=False,gridcolor='#e5e5e5',tickfont=dict(color='#202020'),title_font=dict(color='#202020'))
    out.update_yaxes(gridcolor='#e5e5e5',tickfont=dict(color='#202020'),title_font=dict(color='#202020'))
    values=[]
    for tr in out.data:
        if getattr(tr,'yaxis',None) not in (None,'y','y1') or tr.x is None or tr.y is None: continue
        x=np.asarray(tr.x,dtype=float); y=np.asarray(tr.y,dtype=float)
        values.extend(y[(x>=xr[0])&(x<=xr[1])&np.isfinite(y)])
    width=max(300,(out.layout.width or 900)-150)
    panel_height=max(180,height-(out.layout.margin.t or 80)-(out.layout.margin.b or 80))
    if yr is None:
        yr,fitted_height,positions=fit_auto_labels(values,labels,xr,width,panel_height,native_auto_y)
        out.update_layout(height=height+fitted_height-panel_height)
    else:
        positions=label_positions(labels,xr,yr,width,panel_height)
    out.update_layout(yaxis=dict(range=list(yr),autorange=False))
    for p,lines,label_y,shift in positions:
        out.add_annotation(x=p['rt'],y=label_y,xref='x',yref='y',text='<br>'.join(escape(line) for line in lines),
                           showarrow=False,xshift=0,yshift=shift,xanchor='center',yanchor='bottom',
                           textangle=-90,font=dict(size=10,color='#202020'),align='left',borderpad=0)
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


