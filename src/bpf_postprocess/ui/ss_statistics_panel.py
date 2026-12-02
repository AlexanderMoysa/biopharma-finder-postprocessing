"""Disulfide diagnostic plots; no new RAW search and no eager exports."""
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from .methodology import chart
from .project_panel import widget_options
from ..processing.ss_statistics import COLORS, REQUIRED, compare_bonds


def donut(d,field,title):
    p=d.loc[d[field].notna() & d[field].gt(0)]
    fig=go.Figure(go.Pie(labels=p.category,values=p[field],hole=.62,sort=False,
        marker=dict(colors=[COLORS.get(x,'#a0a5ae') for x in p.category]),textinfo='percent',hovertemplate='%{label}<br>%{value:.4g}<extra></extra>'))
    if p.empty:fig.add_annotation(text='No quantitative data',x=.5,y=.5,xref='paper',yref='paper',showarrow=False)
    fig.update_layout(title=title,height=320,legend=dict(orientation='h'),margin=dict(l=12,r=12,t=50,b=15))
    return fig


def render_statistics(combined,results,default_exp,threshold,table):
    st.subheader('6 · Non-native Disulfide Statistics')
    options=list(results);key='ss_stats_run'
    widget_options(st.session_state,key,options)
    exp=st.selectbox('Statistics experiment',options,index=options.index(default_exp),key=key)
    result=results[exp][0];ms=result.connectivity_summary;uv=result.uv_connectivity_summary
    metrics=result.statistics.set_index('metric').value
    def display(key,fmt):
        v=metrics[key];return format(v,fmt) if pd.notna(v) else 'Unavailable'
    a,b,c=st.columns(3)
    a.metric('Required non-native SS groups',display('Non-native required SS complexes','.0f'))
    b.metric('Non-native / SS MS Area',display('Non-native required fraction of SS MS Area (%)','.2f')+('%' if pd.notna(metrics['Non-native required fraction of SS MS Area (%)']) else ''))
    c.metric('Non-native / identified MS Area',display('Non-native required fraction of identified MS Area (%)','.2f')+('%' if pd.notna(metrics['Non-native required fraction of identified MS Area (%)']) else ''))
    a,b=st.columns(2)
    chart(a,donut(ms,'complex_count','SS complexes · count'),'ss_nonnative_ms',width='stretch',key='ss_nn_count')
    chart(b,donut(ms,'ss_ms_area_pct','SS complexes · relative MS Area'),'ss_nonnative_ms',width='stretch',key='ss_nn_ms')
    with st.expander('MS connectivity distribution · detailed table',expanded=False):table(ms,'NN_MS_distribution')
    if not result.uv_connectivity.empty:
        st.metric('Non-native dominant included UV Area',display('Non-native dominant included UV Area (%)','.2f')+('%' if pd.notna(metrics['Non-native dominant included UV Area (%)']) else ''))
        a,b=st.columns(2)
        chart(a,donut(uv,'peak_count','UV peaks · dominant connectivity'),'ss_nonnative_uv',parameters=f'Dominance threshold: {threshold:g}%',width='stretch',key='ss_nn_uv_count')
        chart(b,donut(uv,'uv_area_pct','Included UV Area · dominant connectivity'),'ss_nonnative_uv',parameters=f'Dominance threshold: {threshold:g}%',width='stretch',key='ss_nn_uv_area')
        with st.expander('UV connectivity distribution · detailed table',expanded=False):table(uv,'NN_UV_distribution');table(result.uv_connectivity,'NN_UV_peaks')
    else:st.caption('No confirmed UV mapping for this RAW. UV statistics unavailable.')
    bonds=compare_bonds(combined['Non_native_bond_evidence']);combined['Non_native_bond_comparison']=bonds
    if len(bonds):
        st.markdown('**Non-native bond evidence · comparison between experiments**')
        st.caption('Required specific bond = present in every enumerated pairing; candidate only = not localized. One complex can support several bonds, so bond-level areas are not additive. Missing evidence is not measured zero.')
        table(bonds,'NN_bond_comparison')
        with st.expander('Supporting complexes and candidate bond evidence',expanded=False):table(combined['Non_native_bond_evidence'],'NN_bond_evidence')
    else:st.info('No specific non-native bond candidates observed in the selected data.')
    summary=combined['Statistics'];summary=summary.loc[summary.metric.isin(['Non-native required SS complexes','Non-native required fraction of SS MS Area (%)','Non-native required fraction of identified MS Area (%)','Non-native dominant included UV Area (%)'])]
    combined['Non_native_run_comparison']=summary
    if len(results)>1:
        st.markdown('**Multi-experiment non-native SS comparison**')
        d=summary.loc[summary.metric.str.endswith('(%)')]
        chart(st,px.bar(d,x='pair_experiment',y='value',color='metric',barmode='group',labels={'value':'Relative area (%)','pair_experiment':'Experiment'},title='Non-native SS signal and dominant UV area'),'ss_nonnative_compare',width='stretch',key='ss_nn_compare')
        table(summary,'NN_run_comparison')
