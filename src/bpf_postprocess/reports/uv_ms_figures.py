"""Interactive and static UV mapping plots (original signal, never smoothed)."""
from __future__ import annotations
import io
import numpy as np
import plotly.graph_objects as go
from . import exports  # selects Agg backend
from matplotlib import pyplot as plt
from .chromatogram_layout import data_range, axis_range, add_peak_labels, visible_peaks, fit_auto_labels, label_positions, FONT_SIZE, peak_text

from bpf_postprocess.processing.ms_association import INCLUDED, EXCLUDED, UNASSIGNED, AMBIGUOUS, MISSING, MIXED

COLORS={'Identified association':'#269678','Minor identified association':'#8c72bc','Only selected unidentified MS':'#d99b48','No selected MS signal':'#a0a5ae','Invalid UV window':'#a94442','Excluded UV peak':'#777777', INCLUDED:'#269678', EXCLUDED:'#d99b48', UNASSIGNED:'#a0a5ae', AMBIGUOUS:'#a94442', MISSING:'#667589', MIXED:'#8c72bc'}


def category_color(category):
    if category in COLORS:return COLORS[category]
    if category=='Not flagged nonspecific':return '#269678'
    if category=='BF flagged nonspecific':return '#d97706'
    if category=='0 MC':return '#269678'
    if category=='1 MC':return '#eab308'
    if category=='2 MC':return '#ea580c'
    if str(category).endswith(' MC') and str(category).split()[0].isdigit():return '#b91c1c'
    if category=='Mixed / uncertain':return '#8c72bc'
    return '#a0a5ae'


def peak_color(p,mode):
    if not p.included:return COLORS['Excluded UV peak']
    return category_color(getattr(p,'mc_category','Unknown MC')) if mode=='Missed cleavage' else COLORS[p.association_status]


def label_rows(peaks, mode='Main peptide'):
    from bpf_postprocess.processing.uv_ms_mapping import short_label
    for p in peaks.itertuples(index=False):
        if mode=='Missed cleavage':
            label=getattr(p,'mc_category','Unknown MC')
        elif mode=='All identified peptides':
            label=p.all_peptide_labels
        else: label=p.main_ms_label
        yield p, f'{p.peak_no}: '+(label or 'No selected ID')+(' [excluded]' if not p.included else '')


def chromatogram_plot(trace, peaks, mode='Main peptide', *, x_range=None, y_range=None, components=None):
    d=trace.data
    fig=go.Figure(go.Scattergl(x=d.time_min,y=d.signal_mau,mode='lines',name='UV signal',line={'width':1,'color':'#28669b'}))
    from .peptide_tooltips import peak_tooltips
    tooltips=peak_tooltips(peaks,components)
    labels=[]
    for i,(p,label) in enumerate(label_rows(peaks,mode)):
        y=float(np.interp(p.rt_min,d.time_min,d.signal_mau))
        c=peak_color(p,mode)
        if p.uv_window_valid: fig.add_vrect(x0=p.rt_start_min,x1=p.rt_stop_min,fillcolor=c,opacity=.10,line_width=0)
        fig.add_trace(go.Scatter(x=[p.rt_min],y=[y],mode='markers',marker={'color':c,'size':6},name=f'Peak {p.peak_no}',showlegend=False,
             customdata=[str(p.peak_no)],text=[tooltips[str(p.peak_no)][1]],hovertemplate='%{text}<br>RT %{x:.3f} min<extra></extra>'))
        if mode!='No labels':
            labels.append(dict(rt=p.rt_min,y=y,label=label,color=c,tooltip_key=str(p.peak_no),hovertext=tooltips[str(p.peak_no)][1],show_peptide=bool(mode=='Missed cleavage' or p.main_ms_label or (mode=='All identified peptides' and p.all_peptide_labels))))
    if mode=='Missed cleavage':
        for category in sorted(set(getattr(peaks,'mc_category',[]))):
            fig.add_trace(go.Scatter(x=[None],y=[None],mode='markers',name=category,marker=dict(color=category_color(category),size=7)))
    fig.update_layout(title=f'{trace.sample_name} · {trace.wavelength_nm or "?"} nm',xaxis_title='Retention time (min)',yaxis_title='Absorbance (mAU)',height=560,margin={'t':100},hovermode='closest')
    fig.update_layout(meta={"peptide_tooltips":{k:v[0] for k,v in tooltips.items()}})
    return add_peak_labels(fig,labels,x_range or data_range(d.time_min),y_range)


def chromatogram_bytes(trace, peaks, mode='Main peptide', ext='png', *, x_range=None, y_range=None):
    if ext not in ('png','svg','pdf'): raise ValueError('Unsupported image format')
    fig,ax=plt.subplots(figsize=(14,6),facecolor='white')
    ax.set_facecolor('white')
    d=trace.data; ax.plot(d.time_min,d.signal_mau,lw=.8,color='#28669b')
    labels=[]
    for p,label in label_rows(peaks,mode):
        c=peak_color(p,mode); y=float(np.interp(p.rt_min,d.time_min,d.signal_mau))
        if p.uv_window_valid: ax.axvspan(p.rt_start_min,p.rt_stop_min,color=c,alpha=.12,lw=0)
        ax.plot(p.rt_min,y,'.',color=c,ms=4)
        if mode!='No labels': labels.append(dict(rt=p.rt_min,y=y,label=label,show_peptide=bool(mode=='Missed cleavage' or p.main_ms_label or (mode=='All identified peptides' and p.all_peptide_labels))))
    xr=axis_range(*(x_range or data_range(d.time_min)))
    yr=axis_range(*y_range) if y_range is not None else None
    labels=list(visible_peaks(labels,xr,yr))
    # Match the layout calculation to the actual static axes size (CSS pixels).
    fig.subplots_adjust(left=.085,right=.97,bottom=.12,top=.90)
    width=14*96*(.97-.085); height=6*96*(.90-.12)
    signal=[(d.time_min,d.signal_mau)]
    if yr is None:
        yr, _, positions=fit_auto_labels(d.loc[d.time_min.between(*xr),'signal_mau'],labels,xr,width,height,signal=signal)
    else:
        positions=label_positions(labels,xr,yr,width,height,signal=signal)
    ax.set(title=f'{trace.sample_name} · UV–MS peptide associations',xlabel='Retention time (min)',ylabel='Absorbance (mAU)',xlim=xr,ylim=yr)
    for q in positions:
        if q.leader:
            ax.plot([q.peak['rt'],q.x],[q.peak['y'],q.y],color='#777777',lw=.6,zorder=3)
        ax.annotate('\n'.join(q.lines),(q.x,q.y),rotation=90,
                    ha='center',va='bottom',fontsize=FONT_SIZE*.75,family='DejaVu Sans',parse_math=False,color='#202020',clip_on=True)
    if mode=='Missed cleavage' and len(peaks):
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(facecolor=category_color(c),label=c) for c in sorted(set(getattr(peaks,'mc_category',[])))],loc='upper right',fontsize=8)
    compact=sum(q.compact for q in positions); omitted=len({(p['rt'],p['y'],tuple(peak_text(p))) for p in labels})-len(positions)
    if compact or omitted:
        fig.text(.085,.025,f'Label layout: {compact} RT-only, {omitted} omitted; see peak table for full IDs.',fontsize=8)
    b=io.BytesIO(); fig.savefig(b,format=ext,dpi=200,bbox_inches='tight'); plt.close(fig); return b.getvalue()


def statistics_plot(stats, field, title):
    d=stats.loc[stats[field].notna()&stats[field].gt(0)]
    fig=go.Figure(go.Pie(labels=d.category,values=d[field],hole=.62,sort=False,marker={'colors':[category_color(x) for x in d.category]},textinfo='percent',hovertemplate='%{label}<br>%{value:.3g}<extra></extra>'))
    fig.update_layout(title=title,height=310,legend={'orientation':'h'},margin={'l':12,'r':12,'t':50,'b':15}); return fig


def statistics_bytes(stats, ext='png', *, fields=('peak_count','included_uv_area_pct'), titles=('All integrated UV peaks (count)','Included UV area (%)')):
    if ext not in ('png','svg','pdf'): raise ValueError('Unsupported image format')
    fig,axs=plt.subplots(1,2,figsize=(11,4.7))
    for ax,field,title in zip(axs,fields,titles):
        d=stats.loc[stats[field].notna()&stats[field].gt(0)]
        if len(d):
            ax.pie(d[field],labels=d.category,autopct='%1.1f%%',colors=[category_color(x) for x in d.category],wedgeprops={'width':.37},textprops={'fontsize':8})
        else: ax.text(.5,.5,'No included data',ha='center',va='center',transform=ax.transAxes)
        ax.set_title(title,fontsize=11)
    fig.tight_layout(); b=io.BytesIO(); fig.savefig(b,format=ext,dpi=200,bbox_inches='tight'); plt.close(fig); return b.getvalue()
