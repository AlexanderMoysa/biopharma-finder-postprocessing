"""Additional sample/group comparison, rendered only when selected."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from ..processing.replicate_comparison import summarize_replicates, reference_matrix
from ..reports.exports import excel_bytes,csv_bytes
from .performance import cached,lazy_download,plotly_html_bytes
from .table_columns import show_table
from .project_panel import widget_options
from .methodology import chart


def replicate_figure(result,features,metric):
    fig=go.Figure();entities=list(result.catalog.entity.unique());width=.8/max(1,len(entities))
    palette=['#269678','#5598d3','#e69f00','#a78bfa','#cc6677','#66c2a5','#aa4499','#999933']
    for i,entity in enumerate(entities):
        offset=(i-(len(entities)-1)/2)*width
        s=result.statistics.loc[result.statistics.entity.eq(entity)].set_index('feature').reindex(features)
        x=np.arange(len(features))+offset; color=palette[i%len(palette)]
        fig.add_trace(go.Bar(x=x,y=s['mean'],width=width*.84,error_y=dict(type='data',array=s.sd,visible=True),name=entity,marker_color=color,opacity=.70,customdata=s[['n','n_expected','rsd_pct']],hovertemplate='%{y:.5g}<br>n=%{customdata[0]}/%{customdata[1]}<br>RSD %{customdata[2]:.3g}%<extra>%{fullData.name}</extra>'))
        u=result.units.loc[result.units.entity.eq(entity)]
        xx=[];yy=[];tt=[]
        for j,f in enumerate(features):
            p=u.loc[u.feature.eq(f)].sort_values('unit'); jitter=np.linspace(-width*.22,width*.22,len(p)) if len(p)>1 else [0]*len(p)
            xx.extend(j+offset+np.asarray(jitter));yy.extend(p.value);tt.extend(p.unit)
        fig.add_trace(go.Scatter(x=xx,y=yy,text=tt,mode='markers',name=entity+' units',legendgroup=entity,showlegend=False,marker=dict(color=color,size=8,line=dict(color='white',width=1)),hovertemplate='%{text}<br>%{y:.5g}<extra></extra>'))
    fig.update_layout(title=metric+' · Mean ± SD',barmode='overlay',xaxis=dict(tickmode='array',tickvals=list(range(len(features))),ticktext=features,tickangle=-35),yaxis_title=metric,height=480,margin=dict(b=140))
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
    ordered=result.statistics.groupby('feature')['mean'].max().sort_values(ascending=False).index.tolist()
    key='rep_cmp_features_'+scope+'_'+level;widget_options(st.session_state,key,ordered,multiple=True)
    chosen=st.multiselect('Peptides / metrics for replicate plot',ordered,default=ordered[:3],key=key)
    if chosen:
        fig=cached(replicate_figure,result,chosen,metric)
        chart(st,fig,'replicate_means',parameters=f'{level}; {metric}; reference: {reference}',width='stretch',key='rep_cmp_plot_'+scope)
        lazy_download(st,'Download replicate plot HTML',lambda:cached(plotly_html_bytes,fig),'replicate_comparison.html','text/html',key='rep_cmp_html_'+scope)
        from ..reports.replicate_figures import replicate_figure_bytes
        a,b=st.columns(2)
        for col,ext in [(a,'png'),(b,'svg')]:
            lazy_download(col,'Download replicate plot '+ext.upper(),lambda ext=ext:cached(replicate_figure_bytes,result,chosen,metric,ext),'replicate_comparison.'+ext,'image/png' if ext=='png' else 'image/svg+xml',key='rep_cmp_'+ext+'_'+scope)
    def workbook():
        return cached(excel_bytes,{'Comparison':wide,'Statistics':result.statistics,'Independent_units':result.units,'RAW_observations':result.observations,'Selected_RAWs':result.catalog,'Settings':pd.DataFrame([{'comparison_level':level,'metric':metric,'reference':reference}])})
    a,b=st.columns(2)
    lazy_download(a,'Download replicate comparison CSV',lambda:cached(csv_bytes,wide),'replicate_comparison.csv','text/csv',key='rep_cmp_csv_'+scope)
    lazy_download(b,'Download replicate comparison Excel',workbook,'replicate_comparison.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='rep_cmp_xlsx_'+scope)
