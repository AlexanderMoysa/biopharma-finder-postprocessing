"""White chromatograms with RT labels anchored to actual UV peak heights."""
from __future__ import annotations
import math
import textwrap
from dataclasses import dataclass
from functools import lru_cache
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
    text=f"{p['rt']:.3f}"
    if p.get('show_peptide') and p.get('label'):
        text+='  ·  '+str(p['label'])
    return textwrap.wrap(text,width=42,break_long_words=True,break_on_hyphens=False) or [text]


# Screen-space search limits. No unbounded stacking or repeated Y expansion.
MAX_X_SHIFT = 20
MAX_Y_SHIFT = 15
FONT_SIZE = 10
GAP = 3


@dataclass(frozen=True)
class Placement:
    peak: dict
    lines: tuple
    x: float
    y: float
    dx: float
    dy: float
    box: tuple
    leader: tuple | None
    compact: bool


@lru_cache(maxsize=4096)
def text_size(lines):
    """Measure the actual rotated Matplotlib text at 96 dpi (CSS pixels).

    This is also the fixed-size fallback for non-adaptive Plotly figures;
    browser plots use their own actual SVG annotation bounds instead.
    """
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig = Figure(figsize=(1, 1), dpi=96)
    canvas = FigureCanvasAgg(fig)
    text = fig.text(.5, .5, '\n'.join(lines), rotation=90, ha='center',
                    va='bottom', fontsize=FONT_SIZE*.75, family='DejaVu Sans',
                    parse_math=False)
    bounds = text.get_window_extent(renderer=canvas.get_renderer())
    return bounds.width+2, bounds.height+2



def _overlap(a, b):
    return a[0]<b[2]+GAP and a[2]+GAP>b[0] and a[1]<b[3]+GAP and a[3]+GAP>b[1]


def segments_intersect(a, b):
    """Closed segments, including collinear touches and overlapping lines."""
    def cross(p,q,r):
        return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
    def on(p,q,r):
        return min(p[0],q[0])-1e-8<=r[0]<=max(p[0],q[0])+1e-8 and min(p[1],q[1])-1e-8<=r[1]<=max(p[1],q[1])+1e-8
    p,q=a; r,t=b
    c,d,e,f=cross(p,q,r),cross(p,q,t),cross(r,t,p),cross(r,t,q)
    if c*d<0 and e*f<0: return True
    return any(abs(v)<1e-8 and on(x,y,z) for v,x,y,z in [(c,p,q,r),(d,p,q,t),(e,r,t,p),(f,r,t,q)])


def _segment_box(segment, box):
    l,b,r,t=box; pts=((l,b),(r,b),(r,t),(l,t))
    return any(l<=x<=r and b<=y<=t for x,y in segment) or any(segments_intersect(segment,(p,q)) for p,q in zip(pts,pts[1:]+pts[:1]))


# Repel only as far as necessary, with attraction to the original position:
# a finite nearest-candidate search rather than a force simulation.
_CANDIDATES=sorted(((dx,dy) for dx in range(-MAX_X_SHIFT,MAX_X_SHIFT+1)
                    for dy in range(0,MAX_Y_SHIFT+1)),
                   key=lambda a:(a[0]**2+a[1]**2,abs(a[0]),a[1],a[0]))


def label_positions(peaks, xr, yr, width, height, *, signal=()):
    """Greedy priority by descending UV apex intensity; short, clear leaders.

    Search the nearest available local position. Reject overlaps, intersections
    of leader lines, and lines through other label boxes. Use RT-only fallback
    and omit labels only when no safe space exists. All source peaks remain.
    """
    sx=width/(xr[1]-xr[0]); sy=height/(yr[1]-yr[0])
    def px(x): return (x-xr[0])*sx
    def py(y): return (y-yr[0])*sy
    unique={}
    for p in peaks:
        lines=tuple(peak_text(p))
        unique.setdefault((p['rt'],p['y'],lines),p)
    points=[(px(p['rt']),py(p['y'])) for p in unique.values()]
    # Sorted UV signal segments for local trace clearance. Check linearly
    # interpolated edges as well as interior vertices; ignore nonfinite gaps.
    traces=[]
    for x,y in signal:
        x,y=np.asarray(x,float),np.asarray(y,float)
        ok=np.isfinite(x)&np.isfinite(y)
        x,y=x[ok],y[ok]
        if len(x):
            order=np.argsort(x,kind='stable'); x,y=x[order],y[order]
            traces.append(((x-xr[0])*sx,(y-yr[0])*sy))
    def clear_trace(box):
        l,b,r,t=box
        for x,y in traces:
            if r<x[0] or l>x[-1]: continue
            lo,hi=np.searchsorted(x,[l,r]); vals=y[lo:hi]
            edge=np.interp([max(l,x[0]),min(r,x[-1])],x,y)
            if max(float(np.max(edge)),float(np.max(vals)) if len(vals) else -math.inf)+1>b:
                return False
        return True
    placed=[]
    for p in sorted(unique.values(),key=lambda p:(-p['y'],p['rt'],tuple(peak_text(p)))):
        apex=(px(p['rt']),py(p['y'])); base=py(p['y']+PEAK_LABEL_OFFSET_MAU)
        full=tuple(peak_text(p)); rt=(f"{p['rt']:.3f}",)
        wrapped=tuple(textwrap.wrap(" ".join(full),width=25,break_long_words=True,break_on_hyphens=False))
        variants=tuple(dict.fromkeys((full,wrapped,rt))) if full!=rt else (rt,)
        for lines in variants:
            w,h=text_size(lines)
            found=False
            for dx,dy in _CANDIDATES:
                center=apex[0]+dx; bottom=base+dy
                box=(center-w/2,bottom,center+w/2,bottom+h)
                if box[0]<0 or box[2]>width or box[1]<0 or box[3]>height: continue
                if any(_overlap(box,q.box) for q in placed) or not clear_trace(box): continue
                if any(q.leader and _segment_box(q.leader,box) for q in placed): continue
                if any(box[0]<=x<=box[2] and box[1]<=y<=box[3] for x,y in points): continue
                leader=(apex,(center,bottom)) if dx or dy else None
                if leader:
                    if any(_segment_box(leader,q.box) or (q.leader and segments_intersect(leader,q.leader)) for q in placed): continue
                    # Never draw a leader through a different UV apex.
                    if any(pt!=apex and segments_intersect(leader,(pt,pt)) for pt in points): continue
                placed.append(Placement(p,lines,p['rt'] if dx==0 else xr[0]+center/sx,
                                        p['y']+PEAK_LABEL_OFFSET_MAU if dy==0 else yr[0]+bottom/sy,
                                        dx,dy,box,leader,lines==rt and full!=rt))
                found=True; break
            if found: break
    return sorted(placed,key=lambda q:(q.peak['rt'],q.peak['y']))


def label_extent(positions, yr, height):
    return max((q.box[3] for q in positions),default=0.)


def auto_uv_range(values, labels, panel_height, native_auto_y=False):
    lo,hi=data_range(values)
    if native_auto_y: lo=min(0.,lo); hi=max(0.,hi)
    span=hi-lo; low=lo-.04*span; top=hi+.08*span
    # Reserve enough room for at least an RT label at the highest apex,
    # even for low-intensity traces where 10 mAU exceeds the signal span.
    if labels:
        max_base=max(p['y']+PEAK_LABEL_OFFSET_MAU for p in labels)
        rt_length=max(text_size((f"{p['rt']:.3f}",))[1] for p in labels)
        rt_frac=min(.4,(rt_length+6)/max(1,panel_height))
        rt_top=low+(max_base-low)/(1-rt_frac)
        cap=max(hi+.65*span,rt_top)
        for p in labels:
            length=text_size(tuple(peak_text(p)))[1]
            frac=min(.40,(length+6)/max(1,panel_height))
            base=p['y']+PEAK_LABEL_OFFSET_MAU
            top=max(top,min(low+(base-low)/(1-frac),cap))
        top=max(top,rt_top)
    return low,top


def fit_auto_labels(values, labels, xr, width, height, native_auto_y=False, *, signal=()):
    yr=auto_uv_range(values,labels,height,native_auto_y)
    return yr,height,label_positions(labels,xr,yr,width,height,signal=signal)


def add_peak_labels(fig, peaks, x_range, y_range=None, *, body_height=None, native_auto_x=False, native_auto_y=False):
    """Peak-priority local placement with leaders only for shifted labels."""
    import plotly.graph_objects as go
    out=go.Figure(fig); xr=axis_range(*x_range)
    yr=axis_range(*y_range) if y_range is not None else None
    peaks=list(peaks)
    labels=list(visible_peaks(peaks,xr,yr))
    height=body_height or out.layout.height or 560
    out.update_layout(template='plotly_white',height=height,paper_bgcolor='white',
                      plot_bgcolor='white',font=dict(color='#202020'),hoverlabel=dict(bgcolor='white',font_color='#202020'))
    if not out.layout.margin.t:
        out.update_layout(margin=dict(l=65,r=75 if 'yaxis2' in out.layout else 30,t=48,b=65))
    out.update_xaxes(range=list(xr),autorange=False,gridcolor='#e5e5e5',tickfont=dict(color='#202020'),title_font=dict(color='#202020'))
    out.update_yaxes(gridcolor='#e5e5e5',tickfont=dict(color='#202020'),title_font=dict(color='#202020'))
    values=[]; signal=[]
    for tr in out.data:
        if getattr(tr,'yaxis',None) not in (None,'y','y1') or tr.x is None or tr.y is None: continue
        x=np.asarray(tr.x,dtype=float); y=np.asarray(tr.y,dtype=float)
        values.extend(y[(x>=xr[0])&(x<=xr[1])&np.isfinite(y)])
        if "lines" in (getattr(tr,"mode",None) or "lines"): signal.append((x,y))
    width=max(300,(out.layout.width or 900)-150)
    panel_height=max(180,height-(out.layout.margin.t or 80)-(out.layout.margin.b or 80))
    if yr is None:
        yr,fitted_height,positions=fit_auto_labels(values,labels,xr,width,panel_height,native_auto_y,signal=signal)
        out.update_layout(height=height+fitted_height-panel_height)
    else:
        positions=label_positions(labels,xr,yr,width,panel_height,signal=signal)
    out.update_layout(yaxis=dict(range=list(yr),autorange=False))
    base_shape_count=len(out.layout.shapes)
    base_annotation_count=len(out.layout.annotations)
    for q in positions:
        p=q.peak
        # Fixed-size fallback only. Adaptive HTML replaces these generated
        # annotations and leaders using actual browser dimensions.
        if q.leader:
            out.add_shape(type='line',xref='x',yref='y',x0=p['rt'],y0=p['y'],x1=q.x,y1=q.y,
                          line=dict(color='#777777',width=.8),layer='above')
        out.add_annotation(x=q.x,y=q.y,xref='x',yref='y',text='<br>'.join(escape(line) for line in q.lines),
                           showarrow=False,xshift=0,yshift=0,xanchor='center',yanchor='bottom',
                           textangle=-90,font=dict(size=FONT_SIZE,color='#202020',family='DejaVu Sans, Arial, sans-serif'),align='left',borderpad=0,
                           hovertext=p.get('hovertext','<br>'.join(escape(line) for line in peak_text(p))))
    meta=dict(out.layout.meta) if isinstance(out.layout.meta,dict) else {}
    meta['peak_labels']={'visible':len(positions),'compact':sum(q.compact for q in positions),
                         'omitted':len({(p['rt'],p['y'],tuple(peak_text(p))) for p in labels})-len(positions)}
    candidates=[]; seen=set()
    for p in peaks:
        rt,y=float(p['rt']),float(p['y'])
        if not (math.isfinite(rt) and math.isfinite(y)): continue
        full=tuple(peak_text(p)); compact=(f"{rt:.3f}",)
        signature=(rt,y,full)
        if signature in seen: continue
        seen.add(signature)
        wrapped=tuple(textwrap.wrap(" ".join(full),width=25,break_long_words=True,break_on_hyphens=False))
        variants=list(dict.fromkeys((full,wrapped,compact))) if full!=compact else [compact]
        # Escaped, so peptide annotations are literal text, never HTML markup.
        candidates.append(dict(rt=rt,y=y,variants=["<br>".join(escape(line) for line in v) for v in variants],
                               compact_text=escape(compact[0]),tooltip_key=p.get("tooltip_key")))
    meta['adaptive_peak_labels']=dict(peaks=candidates,base_shape_count=base_shape_count,
        base_annotation_count=base_annotation_count,offset_mau=PEAK_LABEL_OFFSET_MAU,
        font_size=FONT_SIZE,max_dx=MAX_X_SHIFT,max_dy=MAX_Y_SHIFT,gap=GAP)
    out.update_layout(meta=meta)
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


