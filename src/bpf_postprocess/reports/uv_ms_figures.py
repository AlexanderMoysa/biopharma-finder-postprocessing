"""Interactive and static UV mapping plots (original signal, never smoothed)."""
from __future__ import annotations
import io
import textwrap
from html import escape
import numpy as np
import plotly.graph_objects as go
from . import exports  # selects Agg backend
from matplotlib import pyplot as plt
from .chromatogram_layout import data_range, axis_range, add_peak_labels

from bpf_postprocess.processing.ms_association import INCLUDED, EXCLUDED, UNASSIGNED, AMBIGUOUS, MISSING, MIXED

COLORS={'Identified association':'#269678','Minor identified association':'#8c72bc','Only selected unidentified MS':'#d99b48','No selected MS signal':'#a0a5ae','Invalid UV window':'#a94442','Excluded UV peak':'#777777', INCLUDED:'#269678', EXCLUDED:'#d99b48', UNASSIGNED:'#a0a5ae', AMBIGUOUS:'#a94442', MISSING:'#667589', MIXED:'#8c72bc'}


def label_rows(peaks, mode='Main peptide'):
    from bpf_postprocess.processing.uv_ms_mapping import short_label
    for p in peaks.itertuples(index=False):
        if mode=='All identified peptides':
            label=p.all_peptide_labels
        else: label=p.main_ms_label
        yield p, f'{p.peak_no}: '+(label or 'No selected ID')+(' [excluded]' if not p.included else '')


def chromatogram_plot(trace, peaks, mode='Main peptide', *, x_range=None, y_range=None):
    d=trace.data
    fig=go.Figure(go.Scattergl(x=d.time_min,y=d.signal_mau,mode='lines',name='UV signal',line={'width':1,'color':'#28669b'}))
    labels=[]
    for i,(p,label) in enumerate(label_rows(peaks,mode)):
        y=float(np.interp(p.rt_min,d.time_min,d.signal_mau))
        c=COLORS['Excluded UV peak' if not p.included else p.association_status]
        if p.uv_window_valid: fig.add_vrect(x0=p.rt_start_min,x1=p.rt_stop_min,fillcolor=c,opacity=.10,line_width=0)
        fig.add_trace(go.Scatter(x=[p.rt_min],y=[y],mode='markers',marker={'color':c,'size':6},name=f'Peak {p.peak_no}',showlegend=False,
             text=[f'{label}<br>All selected IDs: {p.all_identified_peptides}<br>Original UV area: {p.relative_area_pct:.3f}%'],hovertemplate='%{text}<br>RT %{x:.4f} min<extra></extra>'))
        if mode!='No labels':
            labels.append(dict(rt=p.rt_min,y=y,label=label,color=c,rt_only=True))
    fig.update_layout(title=f'{trace.sample_name} · {trace.wavelength_nm or "?"} nm',xaxis_title='Retention time (min)',yaxis_title='Absorbance (mAU)',height=560,margin={'t':100},hovermode='closest')
    fig=add_peak_labels(fig,labels,x_range or data_range(d.time_min),y_range)
    if mode!='No labels':
        rows=_key_rows(peaks,mode,x_range)
        if rows:
            # Keep full peptide information in a separate key within the figure.
            # A table trace cannot obscure the UV signal or its RT labels.
            plot_height=fig.layout.height
            key_height=24*len(rows)+40
            gap=70
            inner=plot_height+key_height+gap-180
            fig.update_layout(height=plot_height+key_height+gap,margin=dict(l=75,r=35,t=100,b=80),
                              yaxis=dict(domain=[(key_height+gap)/inner,1]),showlegend=False)
            fig.add_trace(go.Table(domain=dict(x=[0,1],y=[0,key_height/inner]),
                columnwidth=[.12,.15,.73],header=dict(values=['Peak','RT (min)','MS peptide identification'],fill_color='#e9eef2',font=dict(color='#202020'),align='left',height=26),
                cells=dict(values=list(zip(*rows)),fill_color='white',font=dict(color='#202020',size=11),align='left',height=24)))
    return fig


def _key_rows(peaks,mode,x_range=None):
    rows=[]
    for p,label in label_rows(peaks,mode):
        if x_range is not None and not x_range[0]<=p.rt_min<=x_range[1]: continue
        for i,line in enumerate(textwrap.wrap(label,width=65,break_long_words=True,break_on_hyphens=False) or ['']):
            rows.append((str(p.peak_no) if i==0 else '',f'{p.rt_min:.3f}' if i==0 else '',escape(line)))
    return rows


def chromatogram_bytes(trace, peaks, mode='Main peptide', ext='png', *, x_range=None, y_range=None):
    if ext not in ('png','svg','pdf'): raise ValueError('Unsupported image format')
    rows=_key_rows(peaks,mode,x_range) if mode!='No labels' else []
    key_h=max(1,len(rows)*.22+.5) if rows else 0
    fig=plt.figure(figsize=(14,6+key_h),facecolor='white')
    if rows:
        gs=fig.add_gridspec(2,1,height_ratios=[6,key_h]); ax=fig.add_subplot(gs[0]); key_ax=fig.add_subplot(gs[1]); key_ax.axis('off')
        from html import unescape
        table=key_ax.table(cellText=[[unescape(v) for v in row] for row in rows],colLabels=['Peak','RT (min)','MS peptide identification'],colWidths=[.09,.12,.79],cellLoc='left',loc='center',bbox=[0,0,1,1]); table.auto_set_font_size(False); table.set_fontsize(8)
    else: ax=fig.add_subplot(111)
    ax.set_facecolor('white')
    d=trace.data; ax.plot(d.time_min,d.signal_mau,lw=.8,color='#28669b')
    for i,(p,label) in enumerate(label_rows(peaks,mode)):
        c=COLORS['Excluded UV peak' if not p.included else p.association_status]; y=float(np.interp(p.rt_min,d.time_min,d.signal_mau))
        if p.uv_window_valid: ax.axvspan(p.rt_start_min,p.rt_stop_min,color=c,alpha=.12,lw=0)
        ax.plot(p.rt_min,y,'.',color=c,ms=4)
        if mode!='No labels' and (x_range is None or x_range[0]<=p.rt_min<=x_range[1]) and (y_range is None or y_range[0]<=y<=y_range[1]): ax.annotate(f'{p.rt_min:.3f}',(p.rt_min,y),xytext=(0,5+(i%3)*10),textcoords='offset points',rotation=90,ha='center',va='bottom',fontsize=8,color='#202020',clip_on=True)
    ax.set(title=f'{trace.sample_name} · UV–MS peptide associations',xlabel='Retention time (min)',ylabel='Absorbance (mAU)'); ax.margins(y=.35)
    if x_range is not None: ax.set_xlim(axis_range(*x_range))
    if y_range is not None: ax.set_ylim(axis_range(*y_range))
    fig.tight_layout()
    b=io.BytesIO(); fig.savefig(b,format=ext,dpi=200,bbox_inches='tight'); plt.close(fig); return b.getvalue()


def statistics_plot(stats, field, title):
    d=stats.loc[stats[field].notna()&stats[field].gt(0)]
    fig=go.Figure(go.Pie(labels=d.category,values=d[field],hole=.62,sort=False,marker={'colors':[COLORS.get(x,'#999') for x in d.category]},textinfo='percent',hovertemplate='%{label}<br>%{value:.3g}<extra></extra>'))
    fig.update_layout(title=title,height=310,legend={'orientation':'h'},margin={'l':12,'r':12,'t':50,'b':15}); return fig


def statistics_bytes(stats, ext='png', *, fields=('peak_count','included_uv_area_pct'), titles=('All integrated UV peaks (count)','Included UV area (%)')):
    if ext not in ('png','svg','pdf'): raise ValueError('Unsupported image format')
    fig,axs=plt.subplots(1,2,figsize=(11,4.7))
    for ax,field,title in zip(axs,fields,titles):
        d=stats.loc[stats[field].notna()&stats[field].gt(0)]
        if len(d):
            ax.pie(d[field],labels=d.category,autopct='%1.1f%%',colors=[COLORS.get(x,'#999') for x in d.category],wedgeprops={'width':.37},textprops={'fontsize':8})
        else: ax.text(.5,.5,'No included data',ha='center',va='center',transform=ax.transAxes)
        ax.set_title(title,fontsize=11)
    fig.tight_layout(); b=io.BytesIO(); fig.savefig(b,format=ext,dpi=200,bbox_inches='tight'); plt.close(fig); return b.getvalue()
