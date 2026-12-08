"""Additional sample/group comparison, rendered only when selected."""
from html import escape
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from ..processing.replicate_comparison import summarize_replicates, reference_matrix
from ..reports.exports import excel_bytes,csv_bytes
from .performance import cached,lazy_download,plotly_html_bytes
from .table_columns import show_table
from .project_panel import widget_options
from .methodology import chart
from ..reports.replicate_labels import (UV_METRIC, LABEL_ANGLES, order_features, label_lines,
    preparation_title, uv_id_review, differing_uv_features, group_id_text)


def replicate_figure(result,features,metric,angle=0):
    fig=go.Figure();entities=list(result.catalog.entity.unique());width=.8/max(1,len(entities))
    palette=['#269678','#5598d3','#e69f00','#a78bfa','#cc6677','#66c2a5','#aa4499','#999933']
    review=uv_id_review(result) if metric==UV_METRIC else pd.DataFrame()
    differing=differing_uv_features(result) if metric==UV_METRIC else set()
    lines=[label_lines(f,metric,f in differing,width=18 if (metric==UV_METRIC and len(features)>5) or len(features)>10 else 24) for f in features]
    ticks=['<br>'.join(escape(line) for line in group) for group in lines]
    for i,entity in enumerate(entities):
        offset=(i-(len(entities)-1)/2)*width
        s=result.statistics.loc[result.statistics.entity.eq(entity)].set_index('feature').reindex(features)
        x=np.arange(len(features))+offset; color=palette[i%len(palette)]
        extras=[escape(group_id_text(review,entity,f)) if not review.empty else '' for f in features]
        custom=list(zip(s.n,s.n_expected,s.rsd_pct,[escape(str(f)) for f in features],extras))
        text=[f'n={int(n)}/{int(total)}' if n<total and pd.notna(value) else '' for n,total,value in zip(s.n,s.n_expected,s['mean'])]
        fig.add_trace(go.Bar(x=x,y=s['mean'],width=width*.84,error_y=dict(type='data',array=s.sd,visible=True,thickness=1.8,width=4,color='#9ca3af'),name=entity,marker_color=color,opacity=.78,customdata=custom,text=text,textposition='outside',cliponaxis=False,hovertemplate='%{customdata[3]}<br>%{y:.5g}<br>n=%{customdata[0]}/%{customdata[1]}<br>RSD %{customdata[2]:.3g}%<br>%{customdata[4]}<extra>%{fullData.name}</extra>'))
        u=result.units.loc[result.units.entity.eq(entity)]
        xx=[];yy=[];tt=[];ff=[]
        for j,f in enumerate(features):
            p=u.loc[u.feature.eq(f)].sort_values('unit'); jitter=np.linspace(-width*.22,width*.22,len(p)) if len(p)>1 else [0]*len(p)
            xx.extend(j+offset+np.asarray(jitter));yy.extend(p.value);tt.extend(p.unit);ff.extend([escape(str(f))]*len(p))
        fig.add_trace(go.Scatter(x=xx,y=yy,text=tt,customdata=ff,mode='markers',name=entity+' units',legendgroup=entity,showlegend=False,marker=dict(color=color,size=8,line=dict(color='white',width=1)),hovertemplate='%{customdata}<br>%{text}<br>%{y:.5g}<extra></extra>'))
    # Explicit tick positions plus automargin and symmetric padding prevent the
    # first/last tick labels from being dropped by Plotly's overflow handling.
    max_lines=max(map(len,lines),default=1); longest=max((len(v) for group in lines for v in group),default=1)
    angle=int(angle)
    bottom=max(85, 26+max_lines*15+int(longest*6*np.sin(np.radians(angle))))+(28 if metric==UV_METRIC else 0)
    side=max(65,30+int(longest*3.2*np.cos(np.radians(angle))) if angle else 65)
    fig.update_layout(title=preparation_title(result,metric),barmode='overlay',
        xaxis=dict(tickmode='array',tickvals=list(range(len(features))),ticktext=ticks,tickangle=-angle,
                   ticklabeloverflow='allow',automargin=True,range=[-.65,len(features)-.35],tickfont=dict(size=10),
                   title=dict(text='Reference RAW main MS ID · * differing or missing ID in matched RAWs',font=dict(size=11),standoff=12) if metric==UV_METRIC else None),
        yaxis=dict(title=metric,automargin=True,rangemode='tozero'),
        legend=dict(orientation='h',yanchor='bottom',y=1.02,x=0),height=max(480,350+bottom),
        margin=dict(l=side,r=side,b=bottom,t=92),hoverlabel=dict(namelength=-1))
    return fig


def render_replicate_panel(observations,catalog,level,metric,scope,preferred_reference_run=None):
    import streamlit as st
    try:result=cached(summarize_replicates,observations,catalog,level)
    except ValueError as exc:st.warning(str(exc));return
    if level=='Group means' and len(result.catalog)<len(catalog):st.warning('RAWs without Group labels are excluded from Group means. Assign Group in RAW run labels.')
    if result.statistics.empty:st.info('No quantitative observations for this selection.');return
    entities=list(result.catalog.entity.unique());
    if len(entities)<2:st.info("One sample/group selected. Replicate statistics are available; between-group differences require another sample/group.")
    refkey='rep_cmp_ref_'+scope+'_'+level
    widget_options(st.session_state,refkey,entities)
    preferred=result.catalog.loc[result.catalog.run.eq(preferred_reference_run),'entity']
    default=entities.index(preferred.iloc[0]) if len(preferred) else 0
    reference=st.selectbox('Reference '+('group' if level=='Group means' else 'sample'),entities,index=default,key=refkey)
    st.caption('Group means: equal weight per Sample ID; Sample means: equal weight per RAW. SD uses n−1. Missing values are excluded, not set to zero. n = contributing independent units; n_expected = selected units. n_runs counts finite values; positive-run counts are not a validated detection limit.')
    with st.expander("Selected replicate units and RAW labels",expanded=False):
        show_table(result.catalog,table_id='rep_cmp_catalog_'+scope,hide_index=True,width='stretch')
    wide=cached(reference_matrix,result,reference)
    show_table(wide,table_id='rep_cmp_wide_'+scope,hide_index=True,width='stretch',height=350)
    st.caption('Delta mean = target − reference (percentage points for relative area). Fold and change are unavailable for missing or zero reference means.')
    from .cleavage_panel import reveal
    if reveal('Replicate statistics · detailed table','rep_cmp_stats_'+scope):
        show_table(result.statistics,table_id='rep_cmp_stats_'+scope,hide_index=True,width='stretch')
    if metric==UV_METRIC:
        st.caption('UV labels are reference RAW main MS IDs, not assignments to all replicates. * = at least one matched RAW has a different or missing main MS ID. No reference MS ID is shown explicitly.')
        review=uv_id_review(result)
        if review.id_differs_from_reference.any() and reveal('UV peak identification differences · matched RAWs','rep_cmp_uv_ids_'+scope):
            show_table(review.loc[review.feature.isin(differing_uv_features(result))],table_id='rep_cmp_uv_ids_'+scope,hide_index=True,width='stretch')
        ordering=st.radio('Peak order',['Retention time','Mean area'],horizontal=True,key='rep_cmp_order_'+scope)
    else:
        ordering='Mean area'
    ordered=order_features(result.statistics,metric,ordering)
    key='rep_cmp_features_'+scope+'_'+level;widget_options(st.session_state,key,ordered,multiple=True,select_new_if_all=True)
    a,b=st.columns(2)
    a.button('Select all peaks' if metric==UV_METRIC else 'Select all peptides / metrics',key='rep_cmp_'+scope+'_'+level+'_all',on_click=lambda:st.session_state.update({key:list(ordered)}))
    b.button('Clear plot selection',key='rep_cmp_'+scope+'_'+level+'_clear',on_click=lambda:st.session_state.update({key:[]}))
    picked=st.multiselect('Peptides / metrics for replicate plot',ordered,default=ordered if metric==UV_METRIC else ordered[:3],key=key)
    chosen=[f for f in ordered if f in picked]
    style=st.radio('Peak label orientation',list(LABEL_ANGLES),horizontal=True,key='rep_cmp_angle_'+scope)
    angle=LABEL_ANGLES[style]
    if chosen:
        fig=cached(replicate_figure,result,chosen,metric,angle)
        chart(st,fig,'replicate_means',parameters=f'{level}; {metric}; reference: {reference}; {preparation_title(result,metric)}',width='stretch',key='rep_cmp_plot_'+scope)
        lazy_download(st,'Download replicate plot HTML',lambda:cached(plotly_html_bytes,fig),'replicate_comparison.html','text/html',key='rep_cmp_html_'+scope)
        from ..reports.replicate_figures import replicate_figure_bytes
        a,b=st.columns(2)
        for col,ext in [(a,'png'),(b,'svg')]:
            lazy_download(col,'Download replicate plot '+ext.upper(),lambda ext=ext:cached(replicate_figure_bytes,result,chosen,metric,ext,angle),'replicate_comparison.'+ext,'image/png' if ext=='png' else 'image/svg+xml',key='rep_cmp_'+ext+'_'+scope)
    def workbook():
        tables={'Comparison':wide,'Statistics':result.statistics,'Independent_units':result.units,'RAW_observations':result.observations,'Selected_RAWs':result.catalog,'Settings':pd.DataFrame([{'comparison_level':level,'metric':metric,'reference':reference,'plot_order':ordering,'label_orientation':style}])}
        if metric==UV_METRIC:tables['UV_ID_review']=uv_id_review(result)
        return cached(excel_bytes,tables)
    a,b=st.columns(2)
    lazy_download(a,'Download replicate comparison CSV',lambda:cached(csv_bytes,wide),'replicate_comparison.csv','text/csv',key='rep_cmp_csv_'+scope)
    lazy_download(b,'Download replicate comparison Excel',workbook,'replicate_comparison.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='rep_cmp_xlsx_'+scope)
