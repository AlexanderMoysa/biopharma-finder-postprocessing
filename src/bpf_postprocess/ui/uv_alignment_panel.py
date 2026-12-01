"""Per-injection review, manual override and audit export."""
from __future__ import annotations
from bpf_postprocess.ui.performance import cached
from bpf_postprocess.ui.performance import lazy_download
import hashlib
import math
import pandas as pd
import numpy as np
import streamlit as st
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from bpf_postprocess.processing.rt_alignment import AlignmentSettings, estimate_delay, review_landmarks, corrected_ms
from bpf_postprocess.ui.table_columns import show_table, edit_table
from bpf_postprocess.reports.chromatogram_layout import add_ms_group_markers


def _csv(d,key,name):
    lazy_download(st, 'Download '+name,lambda: d.to_csv(index=False).encode('utf-8-sig'),name,'text/csv',key=key)


def _id(*args):
    return hashlib.sha256(repr(args).encode()).hexdigest()[:20]


def alignment_panel(dataset, matched, integration, traces):
    if dataset is None or matched.empty: return
    st.markdown('**UV–MS Data Association and RT alignment**')
    st.caption('Delay = MS RT − UV RT. Positive values shift MS markers earlier. Automatic results are suggestions; confirm each injection after reviewing the overlay. Use Merging UV and MS data in the peptide comparison panel after confirming alignment.')
    with st.expander('Automatic alignment settings'):
        a,b,c=st.columns(3)
        bound=a.number_input('Search ± (min)',.01,2.,.5,.05,key='uv_al_bound')
        tol=b.number_input('RT tolerance (min)',.001,.1,.015,.001,format='%.3f',key='uv_al_tol')
        gap=c.number_input('MS grouping gap (min)',.001,.2,.035,.005,format='%.3f',key='uv_al_gap')
        a,b,c=st.columns(3)
        fraction=a.number_input('Minimum MS group area (% of largest)',0.,100.,.5,.1,key='uv_al_fraction')
        prom=b.number_input('Minimum UV prominence (mAU)',0.,10000.,3.,.5,key='uv_al_prom')
        conf=c.number_input('Minimum MS confidence (%)',0.,100.,90.,1.,key='uv_al_conf')
        n=st.number_input('Minimum independent landmarks',2,20,3,key='uv_al_n')
        st.caption('UV prominence also uses a robust noise floor. These settings are provisional, not validated acceptance criteria.')
    cfg=AlignmentSettings(min_delay=-bound,max_delay=bound,tolerance=tol,group_gap=gap,min_group_fraction=fraction/100,min_prominence=prom,min_landmarks=n,min_confidence=conf)
    im={x.source_id:x for x in integration}; tm={x.source_id:x for x in traces}
    epoch=st.session_state.get('comparison_session_epoch',0)
    scope=_id(epoch,repr(cfg),matched[['experiment','raw_file','integration_id','trace_id','alignment_status']].to_dict('records'))
    if st.session_state.get('uv_alignment_scope')!=scope:
        st.session_state['uv_alignment_scope']=scope
        st.session_state['uv_alignment_results']={}
        st.session_state['uv_alignment_applied']={}
        st.session_state['uv_alignment_revision']=0
    results=st.session_state['uv_alignment_results']; saved=st.session_state['uv_alignment_applied']
    eligible={}; rows=[]
    for r in matched.itertuples(index=False):
        k=_id(r.experiment,r.raw_file,r.integration_id,r.trace_id)
        if r.raw_file and (r.integration_id or r.trace_id) and r.alignment_status=='Not calculated': eligible[k]=r
    if st.button('Calculate automatic delays',disabled=not eligible,key='uv_al_calculate'):
        with st.spinner('Finding independent UV/MS landmarks...'):
            for k,r in eligible.items():
                ms=dataset.data.loc[dataset.data.experiment.eq(r.experiment)&dataset.data.raw_file.eq(r.raw_file)]
                try:
                    result=estimate_delay(ms,tm.get(r.trace_id),im.get(r.integration_id),cfg)
                    results[k]=result
                    # Preserve a manually chosen applied value, never confirmation after recalculation.
                    if k not in saved or saved[k]['mode']=='Automatic': saved[k]={'delay':result.delay_min,'confirmed':False,'mode':'Automatic'}
                    else: saved[k]['confirmed']=False
                except Exception as exc: st.error(f'{r.raw_file}: {exc}')
            st.session_state['uv_alignment_revision']+=1
    for k,r in eligible.items():
        res=results.get(k); v=saved.get(k,{'delay':None,'confirmed':False,'mode':'Not calculated'})
        rows.append({'key':k,'MS RAW':r.raw_file,'Experiment':r.experiment,'UV Integration':r.integration_file or 'Missing','Raw UV':r.trace_file or 'Missing',
            'Auto delay (min)':res.delay_min if res else None,'Applied delay (min)':v['delay'],'Delay (sec)':60*v['delay'] if v['delay'] is not None else None,
            'Reference peaks':len(res.landmarks) if res else 0,'Mode':v['mode'],'Confirmed':v['confirmed'],
            'Status':'Confirmed' if v['confirmed'] else (res.status if res else ('Needs verification' if v['delay'] is not None else 'Not calculated')),
            'Warnings':'; '.join(res.warnings) if res else ''})
    if not rows:
        st.info('No eligible matched MS/UV injections. Check missing or conflicting data in the matching table.'); return
    frame=pd.DataFrame(rows).set_index('key')
    for col in ['Auto delay (min)','Applied delay (min)','Delay (sec)']:
        frame[col]=pd.to_numeric(frame[col],errors='coerce').astype(float)
    rev=st.session_state['uv_alignment_revision']; sig=f'{scope}_{rev}'
    editor=edit_table(frame,table_id='uv_alignment_edit',required=('MS RAW','Applied delay (min)','Confirmed'),hide_index=True,width='stretch',key='uv_alignment_edit_'+sig,
        disabled=[c for c in frame if c not in ('Applied delay (min)','Confirmed')],column_config={'Applied delay (min)':st.column_config.NumberColumn(format='%.6f',step=.001),'Confirmed':st.column_config.CheckboxColumn(help='Confirm the applied delay after checking the plot.')})
    a,b=st.columns(2)
    if a.button('Save applied delays / confirmation',key='uv_al_save'):
        for k,r in editor.iterrows():
            old=saved.get(k,{'delay':None,'mode':'Not calculated','confirmed':False}); delay=None if pd.isna(r['Applied delay (min)']) else float(r['Applied delay (min)'])
            if delay is not None and not math.isfinite(delay): st.error('Delay must be finite'); continue
            changed=delay!=old['delay']
            saved[k]={'delay':delay,'mode':'Manual' if changed else old['mode'],'confirmed':bool(r['Confirmed']) and delay is not None and not changed}
        st.session_state['uv_alignment_revision']+=1; st.rerun()
    if b.button('Reset all to automatic',key='uv_al_reset'):
        for k in eligible:
            res=results.get(k); saved[k]={'delay':res.delay_min if res else None,'mode':'Automatic' if res else 'Not calculated','confirmed':False}
        st.session_state['uv_alignment_revision']+=1; st.rerun()
    st.caption('After changing a delay, save it first; then confirm it on a second save. Confirmation is cleared when input files or alignment settings change.')
    with st.expander('Apply one delay to selected injections'):
        selection=st.multiselect('Select MS RAWs',list(eligible),format_func=lambda k:eligible[k].raw_file+' / '+eligible[k].experiment,key='uv_al_batch_'+scope)
        value=st.number_input('Shared delay (min)',value=0.,step=.001,format='%.6f',key='uv_al_batch_value')
        if st.button('Apply shared delay',disabled=not selection,key='uv_al_batch_apply'):
            for k in selection: saved[k]={'delay':float(value),'mode':'Manual (shared)','confirmed':False}
            st.session_state['uv_alignment_revision']+=1; st.rerun()
    export=frame.reset_index(drop=True).copy()
    export['Integration source ID']=[eligible[k].integration_id for k in frame.index]
    export['Raw UV source ID']=[eligible[k].trace_id for k in frame.index]
    for name,value in vars(cfg).items(): export['setting_'+name]=value
    _csv(export,'uv_al_export','uv_ms_alignment.csv')
    choice=st.selectbox('Review injection',list(eligible),format_func=lambda k:eligible[k].raw_file+' / '+eligible[k].experiment,key='uv_al_review_'+scope)
    r=eligible[choice]; trace=tm.get(r.trace_id); integ=im.get(r.integration_id); res=results.get(choice)
    v=saved.get(choice,{'delay':None,'confirmed':False,'mode':'Not calculated'}); delay=v['delay']
    ms=dataset.data.loc[dataset.data.experiment.eq(r.experiment)&dataset.data.raw_file.eq(r.raw_file)].copy()
    # Manual review works before any automatic calculation.
    if res is None:
        from bpf_postprocess.processing.rt_alignment import ms_groups, uv_peaks, AlignmentResult
        res=AlignmentResult(None,pd.DataFrame(),cached(ms_groups, ms,cfg),cached(uv_peaks, trace,cfg,integ),(), 'Not calculated')
    fig=make_subplots(specs=[[{'secondary_y':True}]])
    if trace is not None: fig.add_trace(go.Scattergl(x=trace.data.time_min,y=trace.data.signal_mau,mode='lines',name='UV (mAU)',line={'color':'#28669b'}),secondary_y=False)
    if integ is not None:
        for p in integ.data.itertuples(): fig.add_vrect(x0=p.rt_start_min,x1=p.rt_stop_min,opacity=.10,line_width=0,fillcolor='gray')
        apex_y=np.interp(integ.data.rt_min,trace.data.time_min,trace.data.signal_mau) if trace is not None else integ.data.height_mau
        fig.add_trace(go.Scatter(x=integ.data.rt_min,y=apex_y,customdata=integ.data.height_mau,mode='markers',name='UV integration apex',marker={'symbol':'diamond','color':'#777777'},hovertemplate='RT %{x:.4f} min<br>UV signal %{y:.4g} mAU<br>Integrated height %{customdata:.4g} mAU<extra></extra>'),secondary_y=False)
    g=res.ms_groups
    a,b=st.columns(2)
    original=a.checkbox('Show original MS groups',value=True,key='uv_al_original_'+choice)
    corrected=b.checkbox('Show corrected MS groups',value=True,key='uv_al_corrected_'+choice)
    add_ms_group_markers(fig,g,delay,show_original=original,show_corrected=corrected)
    st.caption('MS group RT = apex of highest-area component; MS group area = sum of component MS Areas. Markers use the right axis, not UV absorbance.')
    fig.update_xaxes(title='Retention time (min)'); fig.update_yaxes(title='UV signal / peak height (mAU)',secondary_y=False); fig.update_yaxes(title='MS group area (not TIC)',secondary_y=True)
    fig.update_layout(height=510,hovermode='closest',title=r.raw_file,legend={'orientation':'h'},uirevision=choice)
    from bpf_postprocess.ui.chromatogram_view import chromatogram_view
    from bpf_postprocess.reports.chromatogram_layout import data_range,add_peak_labels
    xs=[v for tr in fig.data for v in tr.x]; ys=[v for tr in fig.data if tr.yaxis!='y2' for v in tr.y]
    ms_ys=[v for tr in fig.data if tr.yaxis=='y2' for v in tr.y]
    xd,yd=data_range(xs),data_range(ys)
    labels=[{'rt':rt,'y':y,'rt_only':True} for rt,y in zip(integ.data.rt_min,apex_y)] if integ is not None else []
    chromatogram_view('uv_al_overlay_'+scope+choice,xd,yd,lambda x,y:cached(add_peak_labels, fig,labels,x or xd,y,native_auto_x=x is None,native_auto_y=y is None),
                      secondary_defaults=data_range(ms_ys) if ms_ys else None)
    if delay is None: st.info('Enter or calculate a delay to review corrected MS times.'); return
    review=cached(review_landmarks, res,delay,tol)
    if not review.empty:
        st.markdown('**Reference peak review — accepted and rejected candidates**')
        show_table(review,table_id='uv_al_landmarks',hide_index=True,width='stretch')
        _csv(review,'uv_al_landmarks_csv','uv_ms_reference_peaks.csv')
        accepted=review.loc[review.in_tolerance_one_to_one]
        if not accepted.empty: st.caption(f'{len(accepted)} one-to-one candidates within tolerance; max absolute residual {accepted.residual_sec.abs().max():.3f} s. These are RT associations, not chemical identification proof.')
        # Explicit reference selection to derive a new manual median.
        selected=st.multiselect('Choose reference pairs for manual median',list(review.index),default=[],format_func=lambda i:f"UV {review.at[i,'uv_rt_min']:.5f} / MS {review.at[i,'ms_rt_min']:.5f} · {review.at[i,'identification']}",key='uv_al_refs_'+sig+choice)
        if st.button('Use selected reference median',disabled=not selected,key='uv_al_refs_apply'):
            refs=review.loc[selected]
            if refs.ms_rt_min.duplicated().any() or refs.uv_rt_min.duplicated().any(): st.error('Select independent one-to-one reference pairs.')
            else:
                saved[choice]={'delay':float(refs.delay_min.median()),'mode':'Manual (reference median)','confirmed':False}
                st.session_state['uv_alignment_revision']+=1; st.rerun()
    corrected=cached(corrected_ms, ms,delay)
    with st.expander('Original and corrected MS component times'):
        front=['component_no','identification','rt_min','corrected_rt_min','rt_start_min','corrected_rt_start_min','rt_stop_min','corrected_rt_stop_min','ms_area']
        cols=[c for c in front if c in corrected]+[c for c in corrected if c not in front]
        show_table(corrected[cols],table_id='uv_al_corrected',hide_index=True,width='stretch',height=350)
        _csv(corrected,'uv_al_corrected_csv','uv_ms_corrected_components.csv')
