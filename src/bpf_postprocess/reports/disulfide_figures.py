"""Cysteine-only structure and original, unscaled UV traces for SS review."""
from __future__ import annotations
import io
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from .chromatogram_layout import add_peak_labels,data_range,label_positions,auto_uv_range

NR_COLOR='#28669b'; R_COLOR='#d97706'

def cysteine_map(chains,bonds):
    fig=go.Figure(); coords={}; ticks=[]; names=[]
    for i,c in enumerate(chains):
        y=-i*2.0; ticks.append(y); names.append(f'{c.number}: {c.name}')
        fig.add_shape(type='line',x0=0,x1=1,y0=y,y1=y,line=dict(color='#99aabb',width=2))
        sites=[j for j,a in enumerate(c.sequence,1) if a=='C']
        for k,pos in enumerate(sites): coords[(c.number,pos)]=((k+1)/(len(sites)+1),y)
    for a,b in bonds:
        x,y=coords[tuple(a)]; u,v=coords[tuple(b)]
        if y==v:
            h=.65 if x!=u else .2
            fig.add_shape(type='path',path=f'M {x},{y} Q {(x+u)/2},{y+h*2} {u},{v}',line=dict(color='#d97706',width=2))
        else: fig.add_shape(type='line',x0=x,x1=u,y0=y,y1=v,line=dict(color='#d97706',width=2))
    used={tuple(s) for bond in bonds for s in bond}
    for s,(x,y) in coords.items():
        fig.add_trace(go.Scatter(x=[x],y=[y],mode='markers+text',text=[f'C{s[1]}'],textposition='bottom center',marker=dict(size=17,color='#fcd34d' if s in used else '#cbd5e1',line=dict(color='#876e40',width=1)),hovertext=f'Chain {s[0]} · C{s[1]}',hoverinfo='text',showlegend=False))
    fig.update_layout(template='plotly_white',paper_bgcolor='white',plot_bgcolor='white',font=dict(color='#222'),height=max(220,125*len(chains)+80),margin=dict(l=120,r=35,t=30,b=30),xaxis=dict(visible=False,range=[-.05,1.05]),yaxis=dict(tickvals=ticks,ticktext=names,range=[min(ticks,default=0)-.7,1.05],showgrid=False,zeroline=False),showlegend=False)
    return fig


def _marks(trace,mapping,rows,peak_column,label_column):
    if trace is None or mapping is None or rows.empty:return []
    labels={}
    for r in rows.to_dict('records'):
        for s in str(r.get(peak_column,'')).split(','):
            if s.strip().isdigit():labels.setdefault(int(s),set()).add(str(r.get(label_column,'')))
    out=[]
    for p in mapping.peaks.itertuples(index=False):
        if p.peak_no not in labels:continue
        rt=float(p.rt_min); t=trace.data
        if not t.time_min.min()<=rt<=t.time_min.max():continue
        out.append(dict(rt=rt,y=float(np.interp(rt,t.time_min,t.signal_mau)),label='; '.join(sorted(labels[p.peak_no]))+(' [excluded]' if not p.included else ''),show_peptide=True,start=p.rt_start_min,stop=p.rt_stop_min,valid=p.uv_window_valid))
    return out


def overlay_data(nr_trace,r_trace,nr_uv,r_uv,complexes,constituents,residual=None):
    from ..processing.uv_ms_mapping import short_label
    nr=complexes.copy(); red=constituents.copy()
    if not nr.empty:
        nr['short_id']=nr.identification.map(short_label)
        if 'non_native_required' in nr:
            nr.loc[nr.non_native_required,'short_id']+=' [non-native]'
    if not red.empty:red['short_id']=red.apply(lambda x:f"{x.chain}:{x.sequence[0]}{x.start}-{x.sequence[-1]}{x.end}",axis=1)
    a=_marks(nr_trace,nr_uv,nr,'nr_uv_peak_numbers','short_id')
    b=_marks(r_trace,r_uv,red,'reduced_uv_peak_numbers','short_id')
    if residual is not None and not residual.empty and r_uv is not None:
        assigned=r_uv.components.loc[r_uv.components.component_no.isin(residual.component_no)]
        extra=assigned.assign(short_id=assigned.identification.map(short_label)+' [residual SS]',peak_no=assigned.uv_peak_no.map(lambda x:str(int(x)) if not np.isnan(float(x)) else '')) if len(assigned) else pd.DataFrame()
        for p in _marks(r_trace,r_uv,extra,'peak_no','short_id'):
            existing=next((x for x in b if x['rt']==p['rt']),None)
            if existing:existing['label']+='; '+p['label']
            else:b.append(p)
    return [(nr_trace,a,'Non-reduced',NR_COLOR),(r_trace,b,'Reduced',R_COLOR)]


def overlay_plot(series,x_range=None,y_range=None):
    fig=go.Figure(); labels=[]; xs=[]
    for trace,marks,name,color in series:
        if trace is None:continue
        d=trace.data; xs.extend(d.time_min)
        fig.add_trace(go.Scattergl(x=d.time_min,y=d.signal_mau,mode='lines',name=name,line=dict(color=color,width=1.3)))
        for p in marks:
            if p['valid']:fig.add_vrect(x0=p['start'],x1=p['stop'],fillcolor=color,opacity=.10,line_width=0)
            fig.add_trace(go.Scatter(x=[p['rt']],y=[p['y']],mode='markers',marker=dict(color=color,size=6),text=[p['label']],name=name,showlegend=False,hovertemplate='%{text}<br>RT %{x:.4f}<extra></extra>'))
            labels.append(dict(p,label=('NR: ' if name=='Non-reduced' else 'R: ')+p['label']))
    fig.update_layout(title='Disulfide-associated UV peaks · Reduced / Non-reduced',height=590,xaxis_title='Retention time (min)',yaxis_title='UV absorbance (mAU)',margin=dict(t=90),hovermode='closest')
    return add_peak_labels(fig,labels,x_range or data_range(xs),y_range)


def overlay_bytes(series,ext='png',x_range=None,y_range=None):
    from . import exports
    from matplotlib import pyplot as plt
    fig,ax=plt.subplots(figsize=(14,6),dpi=96,facecolor='white'); xs=[]; ys=[]; labels=[]; traces=[]
    for trace,marks,name,color in series:
        if trace is None:continue
        d=trace.data; xs.extend(d.time_min);ys.extend(d.signal_mau);traces.append((d.time_min,d.signal_mau))
        ax.plot(d.time_min,d.signal_mau,color=color,lw=1,label=name)
        for p in marks:
            if p['valid']:ax.axvspan(p['start'],p['stop'],color=color,alpha=.1,lw=0)
            ax.plot(p['rt'],p['y'],'.',color=color)
            labels.append(dict(p,label=('NR: ' if name=='Non-reduced' else 'R: ')+p['label']))
    xr=x_range or data_range(xs); yr=y_range or auto_uv_range(ys,labels,460)
    ax.set(xlim=xr,ylim=yr,xlabel='Retention time (min)',ylabel='UV absorbance (mAU)',title='Disulfide-associated UV peaks');ax.legend();fig.tight_layout();fig.canvas.draw()
    bbox=ax.get_window_extent(); visible=[p for p in labels if xr[0]<=p['rt']<=xr[1] and yr[0]<=p['y']<=yr[1]]
    for q in label_positions(visible,xr,yr,bbox.width,bbox.height,signal=traces):
        p=q.peak
        if q.leader:ax.plot([p['rt'],q.x],[p['y'],q.y],color='#777',lw=.6)
        ax.annotate('\n'.join(q.lines),(q.x,q.y),rotation=90,ha='center',va='bottom',fontsize=7.5,family='DejaVu Sans',parse_math=False,clip_on=True)
    b=io.BytesIO();fig.savefig(b,format=ext,dpi=180);plt.close(fig);return b.getvalue()
