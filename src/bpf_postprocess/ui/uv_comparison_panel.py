"""UI for UV-first matching, audit, and descriptive comparison statistics."""
from __future__ import annotations
from bpf_postprocess.ui.methodology import chart
from bpf_postprocess.ui.performance import plotly_html_bytes
from bpf_postprocess.ui.performance import cached
from bpf_postprocess.ui.performance import lazy_download
import io
import numpy as np
import pandas as pd
from bpf_postprocess.processing.uv_comparison import MATCHED, REF_ONLY, TARGET_ONLY, match_uv_ordered
from bpf_postprocess.reports.exports import csv_bytes,excel_bytes
from bpf_postprocess.ui.table_columns import show_table
from bpf_postprocess.ui.cleavage_panel import details


def manual_controls(reference, targets, scope, tol, ambiguity, rerun_scope, target_keys=None):
    import streamlit as st
    saved=st.session_state.setdefault('uv_comparison_manual',{})
    target_keys=target_keys or {n:n for n in targets}
    def storage_key(n):return scope+'|'+target_keys[n]
    with st.expander('Manual UV peak correspondence · optional'):
        name=st.selectbox('Target RAW for manual review',list(targets),key='uv_cmp_manual_target_'+scope)
        key=storage_key(name)
        overrides=dict(saved.get(key,{}))
        def eligible(p):return p.loc[p.included&p.uv_window_valid&p.uv_area_valid&np.isfinite(p.rt_min)]
        r,t=eligible(reference.peaks),eligible(targets[name].peaks)
        if r.empty or t.empty:
            st.info('No eligible pair of UV peak lists.');return {n:saved.get(storage_key(n),{}) for n in targets}
        rts=r.set_index('peak_no').rt_min.to_dict();tts=t.set_index('peak_no').rt_min.to_dict()
        rn=st.selectbox('Reference UV peak',list(rts),format_func=lambda n:f'{n} · {rts[n]:.4f} min',key='uv_cmp_manual_ref_'+scope+name)
        choices=['Automatic','Force unmatched']+list(tts)
        tn=st.selectbox('Target UV peak / decision',choices,format_func=lambda n:str(n) if isinstance(n,str) else f'{n} · {tts[n]:.4f} min',key='uv_cmp_manual_choice_'+scope+name+str(rn))
        if rn in overrides:st.caption(f'Applied decision for peak {rn}: {overrides[rn] if overrides[rn] is not None else "Force unmatched"}')
        a,b=st.columns(2)
        if a.button('Apply manual match',key='uv_cmp_manual_apply_'+scope):
            if tn=='Automatic':overrides.pop(rn,None)
            else:overrides[rn]=None if tn=='Force unmatched' else int(tn)
            try:match_uv_ordered(reference.peaks,targets[name].peaks,tol,overrides,ambiguity)
            except ValueError as exc:st.error(str(exc))
            else:saved[key]=overrides;st.rerun(scope=rerun_scope)
        if b.button('Reset manual matches for this target',key='uv_cmp_manual_reset_'+scope):
            saved.pop(key,None);st.rerun(scope=rerun_scope)
        if overrides:show_table(pd.DataFrame([{'reference_peak':k,'target_peak':v if v is not None else 'Force unmatched'} for k,v in overrides.items()]),table_id='uv_cmp_manual_audit',hide_index=True,width='stretch')
        st.caption('Manual pairs can exceed RT tolerance, but cannot reuse a target or reverse elution order. Apply or reset decisions before saving the project.')
    return {n:saved.get(storage_key(n),{}) for n in targets}


def _download(frame,name,key):
    import streamlit as st
    lazy_download(st, 'Download '+name+' CSV',lambda: cached(csv_bytes, frame),name+'.csv','text/csv',key=key)


def _static_chart(data, kind, ext):
    from matplotlib import pyplot as plt
    fig,ax=plt.subplots(figsize=(11,4.5))
    if kind=='delta':
        ax.bar(data.reference_uv_peak_no.astype(int).astype(str),data.delta_uv_area_pct_points)
        ax.axhline(0,color='black',lw=.8);ax.set(xlabel='Reference UV peak',ylabel='Test − Reference (pp)');ax.tick_params(axis='x',labelrotation=90)
    else:
        x=data.reference_recalculated_uv_area_pct;y=data.target_recalculated_uv_area_pct
        lim=max(x.max(),y.max(),1);ax.scatter(x,y);ax.plot([0,lim],[0,lim],'--',color='gray');ax.set(xlabel='Reference UV Area (%)',ylabel='Test UV Area (%)')
    fig.tight_layout();b=io.BytesIO();fig.savefig(b,format=ext,dpi=180);plt.close(fig);return b.getvalue()


def _chart_downloads(fig,data,kind,scope):
    import streamlit as st
    a,b,c=st.columns(3)
    for col,ext in [(a,'png'),(b,'svg')]:lazy_download(col, ext.upper(),lambda: cached(_static_chart, data,kind,ext),f'uv_comparison_{kind}.{ext}', 'image/svg+xml' if ext=='svg' else 'image/png',key='uv_cmp_chart_'+kind+ext+scope)
    lazy_download(c, 'HTML',lambda: cached(plotly_html_bytes, fig),f'uv_comparison_{kind}.html','text/html',key='uv_cmp_chart_'+kind+'html'+scope)


def statistics_panel(long,summary,ms_stats,sample_stats,group_stats,scope):
    import streamlit as st
    import plotly.graph_objects as go
    key='uv_cmp_statistics_visible_'+scope
    if st.button('Statistical comparison with reference' if not st.session_state.get(key,False) else 'Hide statistical comparison',key='uv_cmp_statistics_button_'+scope):
        st.session_state[key]=not st.session_state.get(key,False)
    if not st.session_state.get(key,False):return
    st.subheader('Statistical comparison with reference')
    st.caption('Descriptive comparisons, not validated acceptance criteria. Relative UV Area uses each run’s full included valid UV-area denominator. Missing integrated peaks are not reported as measured zero. TVD uses unmatched profile bins and is unavailable for unresolved assignments.')
    show_table(summary,table_id='uv_cmp_summary',hide_index=True,width='stretch')
    _download(summary,'UV_Profile_Statistics','uv_cmp_stats_csv_'+scope)
    choice=st.selectbox('Statistical review target',summary.target_run.tolist(),key='uv_cmp_statistics_target_'+scope)
    r=summary.loc[summary.target_run.eq(choice)].iloc[0];a,b,c=st.columns(3)
    a.metric('Matched UV peaks',f'{r.matched_peak_count}/{r.reference_peak_count}')
    b.metric('Matched reference UV Area',f'{r.matched_reference_uv_area_pct:.2f}%' if pd.notna(r.matched_reference_uv_area_pct) else 'N/A')
    c.metric('Potential missed integration',int(r.potential_missed_uv_count))
    d=long.loc[long.target_run.eq(choice)&long.status.eq(MATCHED)&long.delta_uv_area_pct_points.notna()]
    if not d.empty:
        fig=go.Figure(go.Bar(x=d.reference_uv_peak_no.astype(int).astype(str),y=d.delta_uv_area_pct_points))
        fig.update_layout(title='Relative UV Area difference · test minus reference',xaxis_title='Reference UV peak',yaxis_title='Difference (pp)',template='plotly_white')
        chart(st,fig,'uv_delta',width='stretch',key='uv_cmp_delta_plot_'+scope);_chart_downloads(fig,d,'delta',scope)
        x=d.reference_recalculated_uv_area_pct;y=d.target_recalculated_uv_area_pct;lim=max(x.max(),y.max(),1)
        fig=go.Figure(go.Scatter(x=x,y=y,mode='markers',text=d.reference_main_ms_label,customdata=d.reference_uv_peak_no,hovertemplate='Peak %{customdata}<br>%{text}<br>Reference %{x:.4f}%<br>Test %{y:.4f}%<extra></extra>'))
        fig.add_trace(go.Scatter(x=[0,lim],y=[0,lim],mode='lines',line=dict(dash='dash',color='gray'),name='y = x'))
        fig.update_layout(title='Matched UV peak areas',xaxis_title='Reference UV Area (%)',yaxis_title='Test UV Area (%)',template='plotly_white')
        chart(st,fig,'uv_correlation',width='stretch',key='uv_cmp_correlation_plot_'+scope);_chart_downloads(fig,d,'correlation',scope)
    if not ms_stats.empty:
        st.markdown('**MS identification consistency · matched UV peaks**')
        m=ms_stats.loc[ms_stats.target_run.eq(choice)]
        a,b=st.columns(2)
        for col,field,title in [(a,'peak_count','By matched peak count'),(b,'reference_uv_area_pct','By matched reference UV Area')]:
            if m[field].sum()>0:chart(col,go.Figure(go.Pie(labels=m.ms_comparison_status,values=m[field],hole=.6)).update_layout(title=title),'ms_consistency_count' if field=='peak_count' else 'ms_consistency_area',width='stretch',key='uv_cmp_ms_pie_'+field+scope)
        details(m,'MS identification consistency · detailed table','uv_cmp_ms_stats')
        _download(ms_stats,'MS_Consistency_Statistics','uv_cmp_ms_stats_csv_'+scope)
    st.markdown('**Replicates and sample groups**')
    st.caption('Sample ID identifies an experimental unit (use the same ID for technical injections); group summaries give equal weight to sample means. A Sample ID is not automatically a batch. SD/RSD undefined at n=1. Missing peaks excluded from means, n reported.')
    details(sample_stats,'Sample replicates · detailed table','uv_cmp_sample_stats');details(group_stats,'Sample groups · detailed table','uv_cmp_group_stats')
    lazy_download(st, 'Download statistical workbook',lambda: cached(excel_bytes, {'UV_Profile_Statistics':summary,'MS_Consistency_Statistics':ms_stats,'Sample_Replicates':sample_stats,'Group_Sample_Means':group_stats}),'uv_comparison_statistics.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='uv_cmp_stats_xlsx_'+scope)


def integration_review(long, ref_name, traces, scope):
    import streamlit as st
    import plotly.graph_objects as go
    key='uv_cmp_review_visible_'+scope
    if st.button('Review UV integration' if not st.session_state.get(key,False) else 'Hide UV integration review',key='uv_cmp_review_button_'+scope):st.session_state[key]=not st.session_state.get(key,False)
    if not st.session_state.get(key,False):return
    review=long.loc[long.status.isin([REF_ONLY,TARGET_ONLY])].copy().reset_index(drop=True)
    st.subheader('UV Integration Review')
    st.caption('Existing BF IDs only; no new identification, raw MS processing or automatic UV reintegration. Evidence outside integrated UV windows suggests reviewing the Chromeleon integration; evidence inside another peak may indicate coelution or a merged peak.')
    if review.empty:st.info('No unmatched included UV peaks.');return
    front=['target_run','status','reference_uv_peak_no','reference_uv_rt_min','target_uv_peak_no','target_uv_rt_min','cross_sample_ms_status','cross_sample_ms_id','cross_sample_ms_rt_min','cross_sample_ms_rt_delta_min','cross_sample_ms_area','cross_sample_ms_uv_location','uv_integration_review']
    show_table(review[front+[c for c in review if c not in front]],table_id='uv_cmp_integration_review',hide_index=True,width='stretch');_download(review,'UV_Integration_Review','uv_cmp_review_csv_'+scope)
    def label(i):
        r=review.iloc[i];rt=r.reference_uv_rt_min if pd.notna(r.reference_uv_rt_min) else r.target_uv_rt_min
        return f'{r.target_run} | {r.status} | {rt:.4f} min'
    row=review.iloc[st.selectbox('Review peak',list(review.index),format_func=label,key='uv_cmp_review_peak_'+scope)]
    center=float(row.reference_uv_rt_min if pd.notna(row.reference_uv_rt_min) else row.target_uv_rt_min)
    half=st.number_input('RT review half-width (min)',min_value=.01,max_value=5.,value=.3,step=.05,key='uv_cmp_review_width')
    fig=go.Figure()
    for name,color in [(ref_name,'#28669b'),(row.target_run,'#d97706')]:
        trace=traces.get(name)
        if trace is not None:
            d=trace.data;d=d.loc[d.time_min.between(center-half,center+half)]
            fig.add_trace(go.Scatter(x=d.time_min,y=d.signal_mau,mode='lines',name=name,line=dict(color=color)))
    if not fig.data:st.info('Raw UV traces were not imported. Use the RT and MS evidence above for review in Chromeleon.');return
    if pd.notna(row.cross_sample_ms_rt_min):fig.add_vline(x=float(row.cross_sample_ms_rt_min),line_dash='dot',line_color='#777',annotation_text='Existing BF ID')
    fig.update_layout(template='plotly_white',xaxis=dict(title='Retention time (min)',range=[center-half,center+half]),yaxis_title='UV (mAU)',title='UV integration review · original signals')
    chart(st,fig,'uv_review',width='stretch',key='uv_cmp_review_plot_'+scope)
    lazy_download(st, 'Review plot HTML',lambda: cached(plotly_html_bytes, fig),'uv_integration_review.html','text/html',key='uv_cmp_review_html_'+scope)
