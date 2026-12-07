"""Scrollable UV–MS workspace and native compact dialog; shared analytical content."""
from __future__ import annotations
from bpf_postprocess.ui.methodology import chart
from bpf_postprocess.processing.missed_cleavage import missed_cleavage,compare_cleavage
from bpf_postprocess.ui.cleavage_panel import cleavage_panel,details,reveal,mc_tables,extended_panel,comparison_panel,modification_comparison_panel
from bpf_postprocess.ui.performance import cached
from bpf_postprocess.ui.performance import lazy_download
import hashlib
import io
import re
import zipfile
import pandas as pd
import streamlit as st
from bpf_postprocess.processing.sample_matching import match_uv,run_key
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms,association_statistics,compare_uv_peaks
from bpf_postprocess.ui.uv_alignment_panel import _id
from bpf_postprocess.processing.ms_association import ms_association, INCLUDED, MIXED
from bpf_postprocess.ui.table_columns import show_table,edit_table
from bpf_postprocess.ui.section_styles import section_title
from bpf_postprocess.ui.project_panel import remember_on_exit
from bpf_postprocess.processing.uv_comparison import comparison_statistics,replicate_statistics
from bpf_postprocess.ui.uv_comparison_panel import manual_controls,statistics_panel,integration_review
from bpf_postprocess.reports.exports import csv_bytes,excel_bytes
from bpf_postprocess.ui.chromatogram_view import chromatogram_view
from bpf_postprocess.reports.chromatogram_layout import data_range
from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html
from bpf_postprocess.reports.uv_ms_figures import chromatogram_plot,chromatogram_bytes,statistics_plot,statistics_bytes


def _downloads(frame,name,key):
    a,b=st.columns(2)
    lazy_download(a, 'Download CSV',lambda: cached(csv_bytes, frame),name+'.csv','text/csv',key=key+'_csv')
    lazy_download(b, 'Download Excel',lambda: cached(excel_bytes, {name:frame}),name+'.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key=key+'_xlsx')


def _slug(s): return re.sub(r'[^A-Za-z0-9._-]+','_',s)[:110]


def _tables(mapping, gap=.035, threshold=50.):
    components, groups, cs, gs = cached(ms_association, mapping,gap)
    return {'UV_Peak_Summary':mapping.peaks,'MS_Peptides_by_Peak':mapping.peptides,
            'UV_MS_Components':mapping.components,'Unassigned_MS':mapping.unassigned,'Association_Statistics':cached(association_statistics, mapping.peaks),
            'MS_Association_Components':components,'MS_Association_Groups':groups,'MS_Component_Statistics':cs,'MS_Group_Statistics':gs,
            **mc_tables(cached(missed_cleavage,mapping,threshold,gap))}


def _ordered(frame,first):
    return frame[[c for c in first if c in frame]+[c for c in frame if c not in first]]


MAPPING_TITLE = 'Merging UV and MS data · selected peptides'
MAPPING_VIEW_KEY = 'uv_mapping_presentation'


def set_mapping_view(view):
    if view not in ('main', 'page', 'dialog'):
        raise ValueError(f'Unknown mapping view: {view}')
    st.session_state[MAPPING_VIEW_KEY] = view


def _switch_view(view):
    set_mapping_view(view)
    st.rerun()  # full app rerun: switch between native dialog and normal page


@st.dialog(MAPPING_TITLE, width='large')
def open_uv_mapping_dialog(selected, catalog, dataset):
    # Let Streamlit own the modal geometry and focus. A native scroll container
    # keeps the navigation buttons accessible even above long tables and charts.
    a, b = st.columns(2)
    if a.button('Open full page', key='uv_map_expand_page', type='primary'):
        _switch_view('page')
    if b.button('Close mapping', key='uv_map_close_dialog'):
        _switch_view('main')
    with st.container(height=480, border=False):
        render_uv_mapping(selected, catalog, dataset, rerun_scope='fragment')


def open_uv_mapping_page(selected, catalog, dataset):
    st.header(MAPPING_TITLE)
    a, b = st.columns(2)
    if a.button('Compact window', key='uv_map_compact_window'):
        _switch_view('dialog')
    if b.button('Back to analysis', key='uv_map_back_to_analysis', type='primary'):
        _switch_view('main')
    st.caption('Full-page view. Scroll the browser page to see all tables, statistics, chromatograms and exports. Native table and plot fullscreen controls remain available.')
    render_uv_mapping(selected, catalog, dataset, rerun_scope='app')


@remember_on_exit
def render_uv_mapping(selected, catalog, dataset, *, rerun_scope):
    st.caption('Only applied Component Explorer / peptide selections and current filters contribute. UV integration retains every peak, even if no selected MS peptide matches. Save and confirm RT alignment in the import panel first.')
    integration=st.session_state.get('uv_integration',[]); traces=st.session_state.get('uv_traces',[])
    if not integration:
        st.info('Import UV Integration XLS/XLSX data in the import panel.'); return
    im={x.source_id:x for x in integration}; tm={x.source_id:x for x in traces}
    runs=[run_key(*r) for r in dataset.runs[['experiment','raw_file']].drop_duplicates().itertuples(index=False,name=None)]
    matched=cached(match_uv, runs,integration,traces,st.session_state.get('uv_match_overrides',{}))
    saved=st.session_state.get('uv_alignment_applied',{})
    allowed={(r.experiment,r.raw_file):r for r in catalog.itertuples(index=False)}
    preview=st.checkbox('Allow unconfirmed alignment (preview only)',value=False,key='uv_map_preview')
    options={}; inventory=[]
    for r in matched.itertuples(index=False):
        pair=(r.experiment,r.raw_file)
        if pair not in allowed: continue
        k=_id(*pair,r.integration_id,r.trace_id); v=saved.get(k,{})
        delay=v.get('delay'); confirmed=bool(v.get('confirmed',False))
        status='Ready' if confirmed else 'Needs confirmation'
        if r.alignment_status!='Not calculated': status=r.alignment_status
        elif not r.integration_id: status='Missing UV integration'
        elif delay is None: status='Missing applied delay'
        elif confirmed or preview: options[k]=(r,v,allowed[pair]); status='Ready' if confirmed else 'Provisional preview'
        inventory.append({'experiment':pair[0],'raw_file':pair[1],'UV integration':r.integration_file or 'Missing','Raw UV':r.trace_file or 'Missing','delay_min':delay,'status':status})
    with st.expander('Availability of UV–MS data',expanded=not options):
        show_table(pd.DataFrame(inventory),table_id='uv_map_availability',hide_index=True,width='stretch')
    if not options:
        st.info('No eligible injections. Match UV integration to MS, save a delay and confirm alignment, or enable provisional preview.'); return
    def label(k): return options[k][0].raw_file+' / '+options[k][0].experiment
    sig=_id(list(options),st.session_state.get('comparison_session_epoch',0))
    chosen=st.selectbox('Review sample / RAW',list(options),format_func=label,key='uv_map_raw_'+sig)
    exclusions=st.session_state.setdefault('uv_peak_exclusions',{})
    mappings={}
    def build(k):
        if k not in mappings:
            r,v,_=options[k]; rows=selected.loc[selected.experiment.eq(r.experiment)&selected.raw_file.eq(r.raw_file)]
            mappings[k]=cached(map_uv_ms, rows,im[r.integration_id],v['delay'],experiment=r.experiment,raw_file=r.raw_file,confirmed=v['confirmed'],trace=tm.get(r.trace_id),exclusions=exclusions.get(k,{}))
        return mappings[k]
    r,v,cat=options[chosen]; result=build(chosen)
    if not v['confirmed']: st.warning('Provisional MS alignment. MS associations are for inspection only; UV-only ratios remain available, but integration-review evidence requires confirmed delays.')
    p=result.peaks
    gap=st.number_input('MS association grouping gap (min)',min_value=.001,max_value=.2,value=float(st.session_state.get('uv_al_gap',.035)),step=.005,format='%.3f',key='uv_map_group_gap')
    st.caption(f'{r.raw_file} · {cat.preparation} · Applied delay {v["delay"]:.6f} min ({v["delay"]*60:.3f} s) · {"Confirmed" if v["confirmed"] else "Unconfirmed"}')
    st.markdown('**UV Peak Summary**')
    rev=st.session_state.get('uv_map_revision',0)
    cols=['included','exclusion_reason','peak_no','peak_name','rt_min','rt_start_min','rt_stop_min','area_mau_min','height_mau','relative_area_pct','recalculated_uv_area_pct','association_status','main_ms_label','main_ms_peptide','all_identified_peptides','main_peptide_ms_area_pct']
    grid=_ordered(p,cols)
    edit=edit_table(grid,table_id='uv_map_peaks',required=('included','peak_no','exclusion_reason'),hide_index=True,width='stretch',height=400,
          key=f'uv_map_edit_{chosen}_{rev}',disabled=[c for c in grid if c not in ('included','exclusion_reason')],
          column_config={'included':st.column_config.CheckboxColumn('Include UV peak',required=True),'exclusion_reason':st.column_config.TextColumn('Exclusion reason'),'rt_min':st.column_config.NumberColumn('UV RT (min)',format='%.4f')})
    a,b=st.columns(2)
    if a.button('Apply UV peak exclusions',key='uv_map_apply_'+chosen):
        exclusions[chosen]={int(x.peak_no):str(x.exclusion_reason).strip() or 'Manual exclusion' for x in edit.itertuples() if not x.included}
        st.session_state['uv_map_revision']=rev+1; st.rerun(scope=rerun_scope)
    if b.button('Include all UV peaks',key='uv_map_reset_'+chosen):
        exclusions.pop(chosen,None); st.session_state['uv_map_revision']=rev+1; st.rerun(scope=rerun_scope)
    st.caption('Exclusion changes only UV-area denominators and comparison eligibility, not MS selection or BF coverage. No selected ID does not prove a peak is non-peptidic. MS Area fractions are not UV purity or molar abundance. Minor identified association means selected identified MS Area is ≤50% of all selected MS Area in the peak. With unidentified components filtered out, this is a selected-only statistic.')
    _downloads(grid,'uv_peak_summary','uv_map_summary')
    if not p.uv_area_valid.all(): st.warning('Invalid/negative UV areas retained in the audit but omitted from recalculated area percentages.')
    stats=cached(association_statistics, p)
    n=int((p.included&p.main_ms_peptide.ne('')).sum()); total=int(p.included.sum()); area=p.loc[p.included&p.main_ms_peptide.ne(''),'recalculated_uv_area_pct'].sum(min_count=1)
    a,b,c=st.columns(3); a.metric('Included UV peaks',total); b.metric('With selected MS IDs',f'{n}/{total}'); c.metric('Associated included UV area',f'{area:.2f}%' if pd.notna(area) else ('0.00%' if total else 'N/A'))
    a,b=st.columns(2)
    chart(a,statistics_plot(stats,'peak_count','Integrated UV peaks · count'),'uv_counts',width='stretch',key='uv_map_counts')
    chart(b,statistics_plot(stats,'included_uv_area_pct','Included UV peak area'),'uv_area',width='stretch',key='uv_map_area')
    details(stats,'UV association summary · detailed table','uv_map_stats')
    a,b=st.columns(2)
    for col,ext in [(a,'png'),(b,'svg')]: lazy_download(col, 'Statistics '+ext.upper(),lambda: cached(statistics_bytes, stats,ext),f'uv_ms_statistics.{ext}',f'image/{"svg+xml" if ext=="svg" else ext}',key='uv_stat_'+ext)
    st.markdown('**MS association summary · selected MS data**')
    ms_components, ms_groups, component_stats, group_stats=cached(ms_association, result,gap)
    level=st.radio('Count MS peaks by',['RT groups','Individual components'],horizontal=True,key='uv_map_ms_count_level')
    ms_stats,count_field=(group_stats,'group_count') if level=='RT groups' else (component_stats,'component_count')
    selected_stats=ms_stats.loc[ms_stats.category.eq(INCLUDED)].iloc[0]
    actual=component_stats.loc[component_stats.category.eq(INCLUDED)].iloc[0]
    a,b,c=st.columns(3)
    a.metric('Selected '+level.lower(),int(ms_stats[count_field].sum()))
    b.metric('Fully associated with included UV',f'{int(selected_stats[count_field])}/{int(ms_stats[count_field].sum())}')
    c.metric('Associated selected MS Area',f'{actual.ms_area_pct:.2f}%' if pd.notna(actual.ms_area_pct) else 'N/A')
    a,b=st.columns(2)
    chart(a,statistics_plot(ms_stats,count_field,'Selected MS '+level.lower()+' · count'),'ms_counts',width='stretch',key='uv_map_ms_counts')
    chart(b,statistics_plot(component_stats,'ms_area_pct','Selected MS Area · fractional abundance'),'ms_area',width='stretch',key='uv_map_ms_area')
    st.caption('MS Area denominator: every selected component with finite positive area, including missing RT and ambiguous assignments. Count groups use adjacent RT gaps, with no extra alignment landmark threshold; mixed groups are separate. Missing RT records cannot form RT groups. Area chart always uses actual component assignments, not the whole area of a partially matched group. Relative MS Area is not molar abundance.')
    details(ms_stats,'MS association summary · count table','uv_map_ms_stats',downloads=True,download_name='ms_association_counts')
    if level=='RT groups':
        details(component_stats,'MS association summary · component area table','uv_map_ms_area_stats_table',downloads=True,download_name='ms_component_area_statistics')
    if reveal('MS association audit · groups and individual components','ms_association_audit'):
        show_table(ms_groups,table_id='uv_map_ms_groups',hide_index=True,width='stretch')
        _downloads(ms_groups,'ms_association_groups','uv_map_ms_groups')
        show_table(ms_components,table_id='uv_map_ms_components_audit',hide_index=True,width='stretch')
        _downloads(ms_components,'ms_association_components','uv_map_ms_components_audit')
    a,b=st.columns(2)
    for col,ext in [(a,'png'),(b,'svg')]:
        chart_stats=ms_stats[['category',count_field]].merge(component_stats[['category','ms_area_pct']],on='category')
        lazy_download(col, 'MS statistics '+ext.upper(),lambda: cached(statistics_bytes, chart_stats,ext,fields=(count_field,'ms_area_pct'),titles=('Selected MS count','Selected MS Area (%)')),f'ms_association_statistics.{ext}',f'image/{"svg+xml" if ext=="svg" else ext}',key='uv_map_ms_stat_'+ext)
    threshold=st.number_input('Minimum dominant peptide MS Area % for MC classification',min_value=0.,max_value=100.,value=50.,step=5.,key='uv_mc_dominance_threshold')
    mc=cached(missed_cleavage,result,threshold,gap)
    cleavage_panel(mc)
    st.markdown('**Annotated UV chromatogram**')
    trace=tm.get(r.trace_id)
    st.caption('RT and peptide labels above UV apices; shifted labels have leader lines. Hover over a label or apex for the main peptide sequence and modification/SS evidence. Click to keep the tooltip open; click again, click outside a peak, or press Escape to close. Full identifications remain in the table. Use manual RT limits for dense regions.')
    mode=st.radio('Peak annotation',['Main peptide','All identified peptides','No labels','Missed cleavage'],horizontal=True,key='uv_map_label_mode')
    plot_peaks=mc.peaks if mode=='Missed cleavage' else p
    if trace is None: st.info('Raw UV trace missing; integration mapping is available but no chromatogram can be drawn.')
    else:
        fig,xr,yr=chromatogram_view('uv_map_chrom_'+chosen,data_range(trace.data.time_min),data_range(trace.data.signal_mau),
            lambda x,y: cached(chromatogram_plot, trace,plot_peaks,mode,x_range=x,y_range=y,components=result.components))
        a,b,c=st.columns(3)
        for col,ext in [(a,'png'),(b,'svg')]: lazy_download(col, 'Chromatogram '+ext.upper(),lambda: cached(chromatogram_bytes, trace,plot_peaks,mode,ext,x_range=xr,y_range=yr),f'{_slug(r.raw_file)}_uv_ms.{ext}',f'image/{"svg+xml" if ext=="svg" else ext}',key='uv_chrom_'+ext)
        lazy_download(c, 'Interactive HTML',lambda: cached(adaptive_chromatogram_html, fig).encode(),f'{_slug(r.raw_file)}_uv_ms.html','text/html',key='uv_chrom_html')
    extended_panel(mc,dataset,r.experiment)
    st.markdown('**UV–MS detailed mapping**')
    peak=st.selectbox('Show components of UV peak',['All peaks']+p.peak_no.tolist(),format_func=lambda x:str(x) if isinstance(x,str) else f'{x} · {p.loc[p.peak_no.eq(x),"rt_min"].iloc[0]:.4f} min',key='uv_map_detail_peak_'+chosen)
    comp=result.components; peptides=result.peptides
    if peak!='All peaks': comp=comp.loc[comp.uv_peak_no.eq(peak)]; peptides=peptides.loc[peptides.uv_peak_no.eq(peak)]
    details(peptides,'Associated MS peptides · detailed table','uv_map_peptide_detail',downloads=True,download_name='uv_ms_peptides',height=270)
    comp=_ordered(comp,['uv_peak_no','uv_rt_min','identification','peptide_sequence','modification','site','component_no','confidence_pct','id_type','rt_min','corrected_rt_min','ms_area','relative_ms_area_within_uv_pct'])
    details(comp,'Associated MS components · detailed table','uv_map_components',downloads=True,download_name='uv_ms_components',height=350)
    if reveal(f'Unassigned MS components · {len(result.unassigned)}','unassigned_ms'):
        show_table(_ordered(result.unassigned,['component_no','identification','assignment_status','candidate_uv_peaks','overlapping_uv_peaks','rt_min','corrected_rt_min','ms_area']),table_id='uv_map_unassigned',hide_index=True,width='stretch',height=350)
        _downloads(result.unassigned,'unassigned_ms','uv_map_unassigned')
    def sample_workbook():
        sample_tables=_tables(result,gap,threshold)
        if trace is not None:
            sample_tables['Raw_UV_Trace']=trace.data.assign(experiment=r.experiment,raw_file=r.raw_file)
        return cached(excel_bytes, sample_tables)
    lazy_download(st, 'Download full sample Excel workbook',sample_workbook,f'{_slug(r.raw_file)}_uv_ms.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='uv_map_full_excel')
    with st.container(key='section_uv_comparison'):
        section_title('Multi-sample UV comparison', 'comparison')
        st.caption('UV-first: match included UV peaks by RT and elution order, then compare relative UV areas and existing BF identifications independently. UV matching does not require MS identification. Ambiguous UV pairs need manual confirmation; unconfirmed MS alignment cannot support missed-integration evidence.')
        ref=st.selectbox('Reference RAW',list(options),index=list(options).index(chosen),format_func=label,key='uv_map_reference_'+sig)
        rr,rv,rc=options[ref]; ri=im[rr.integration_id]
        compatible=[k for k,(s,vv,c) in options.items() if k!=ref and c.preparation==rc.preparation and c.preparation not in ('','Unspecified') and im[s.integration_id].channel.casefold()==ri.channel.casefold() and im[s.integration_id].wavelength_nm==ri.wavelength_nm and ri.wavelength_nm is not None]
        targets=st.multiselect('Comparison RAW files',compatible,default=compatible,format_func=label,key='uv_map_targets_'+sig+ref)
        tolerance=st.number_input('Maximum UV RT difference (min)',min_value=0.,max_value=10.,value=.06,step=.01,format='%.3f',key='uv_map_compare_tol')
        ms_tol=st.number_input('Maximum corrected MS RT difference for integration review (min)',min_value=0.,max_value=10.,value=.06,step=.01,format='%.3f',key='uv_map_compare_ms_tol')
        ambiguity=st.number_input('Ambiguous assignment RT cost margin (min)',min_value=0.,max_value=.1,value=.005,step=.001,format='%.3f',key='uv_map_compare_ambiguity')
        if rc.preparation in ('','Unspecified'): st.info('Assign preparation in section 1 before comparing samples.')
        if targets:
            ref_result=build(ref); target_results={label(k):build(k) for k in targets}
            scope=_id(ref,tuple(targets),st.session_state.get('comparison_session_epoch',0))
            manual_scope=_id(ref,st.session_state.get('comparison_session_epoch',0))
            overrides=manual_controls(ref_result,target_results,manual_scope,tolerance,ambiguity,rerun_scope,target_keys={label(k):k for k in targets})
            try:
                wide,long,unmatched=cached(compare_uv_peaks, ref_result,target_results,tolerance,ms_rt_tolerance=ms_tol,full_ms=dataset.data,manual=overrides,ambiguity_min=ambiguity)
            except ValueError as exc:
                st.error(f'UV comparison: {exc}. Reset invalid manual matches after changing inputs or exclusions.');return
            front=['reference_uv_peak_no','reference_uv_rt_min','reference_recalculated_uv_area_pct','reference_main_ms_label']
            per_target=['status','target_uv_peak_no','target_uv_rt_min','target_recalculated_uv_area_pct','delta_uv_area_pct_points','relative_uv_area_change_pct','target_main_ms_label','ms_comparison_status','cross_sample_ms_status','uv_integration_review']
            for k in targets:front.extend(f'{c} | {label(k)}' for c in per_target)
            wide=_ordered(wide,front)
            show_table(wide,table_id='uv_map_wide',hide_index=True,width='stretch',height=360); _downloads(wide,'uv_ms_comparison','uv_map_wide')
            if not unmatched.empty:
                st.markdown('**Unpaired target UV peaks · including MS integration-review evidence**')
                extra_front=['target_run','status','target_uv_peak_no','target_uv_rt_min','target_recalculated_uv_area_pct','target_main_ms_label','cross_sample_ms_status','cross_sample_ms_rt_min','uv_integration_review']
                show_table(_ordered(unmatched,extra_front),table_id='uv_cmp_unpaired_targets',hide_index=True,width='stretch',height=280)
                _downloads(unmatched,'unpaired_target_peaks','uv_map_unmatched')
            summary,ms_stats=cached(comparison_statistics, long)
            metadata=pd.DataFrame([{'target_run':label(k),'sample':options[k][2].sample,'sample_group':options[k][2].sample_group} for k in targets])
            sample_stats,group_stats=cached(replicate_statistics, long,metadata,{'target_run':label(ref),'sample':rc.sample,'sample_group':rc.sample_group})
            statistics_panel(long,summary,ms_stats,sample_stats,group_stats,scope)
            def mc_runs():
                return {label(ref):cached(missed_cleavage,ref_result,threshold,gap),**{name:cached(missed_cleavage,m,threshold,gap) for name,m in target_results.items()}}
            def mc_comparison():
                results=mc_runs()
                meta=[]
                for k in [ref,*targets]:
                    run,_,row=options[k]
                    info=dataset.experiments.loc[dataset.experiments.experiment.eq(run.experiment)]
                    method='unavailable'
                    if len(info):
                        vals=[str(info.iloc[0].get(col,'') or '') for col in ('enzyme','digest_specificity_cterm','digest_specificity_nterm')]
                        if any(v not in ('','nan','None') for v in vals):method=' / '.join(vals)
                    meta.append(dict(run=label(k),sample=row.sample,sample_group=row.sample_group,digest_method=method))
                return cached(compare_cleavage,results,pd.DataFrame(meta))
            if st.session_state.get('uv_cmp_statistics_visible_'+scope,False):
                st.markdown('**Replicate-level UV comparison**')
                level=st.radio('Comparison level',['Individual RAW files','Sample means','Group means'],horizontal=True,key='rep_cmp_level_uv')
                if level!='Individual RAW files':
                    from bpf_postprocess.processing.replicate_comparison import uv_observations
                    from bpf_postprocess.ui.replicate_panel import render_replicate_panel
                    uv_meta=pd.DataFrame([dict(run=label(k),sample=options[k][2].sample,sample_group=options[k][2].sample_group,preparation=options[k][2].preparation) for k in [ref,*targets]])
                    render_replicate_panel(cached(uv_observations,long,label(ref)),uv_meta,level,'Relative UV Area (%)','uv_'+scope,label(ref))
                comparison_panel(*mc_comparison(),scope)
                if reveal('Extended Analysis · modification comparison','ptm_comparison_'+scope):
                    modification_comparison_panel(mc_runs(),scope)

            comparison_traces={label(k):tm.get(options[k][0].trace_id) for k in [ref,*targets]}
            integration_review(long,label(ref),comparison_traces,scope)
            if reveal('Complete comparison audit','comparison_audit'):
                show_table(long,table_id='uv_map_long',hide_index=True,width='stretch')
                _downloads(long,'uv_ms_comparison_audit','uv_map_long')
            def comparison_workbook():
                tables={'UV_Comparison':wide,'Comparison_Audit':long,'Unpaired_Targets':unmatched,'UV_Profile_Statistics':summary,'MS_Consistency_Statistics':ms_stats,'Sample_Replicates':sample_stats,'Group_Sample_Means':group_stats,'UV_Integration_Review':long.loc[long.status.isin(['Reference only','Target only'])]}
                mc_summary,mc_dist,mc_sample,mc_group=mc_comparison()
                tables.update(MC_Comparison=mc_summary,MC_Distribution=mc_dist,MC_Sample_Stats=mc_sample,MC_Group_Stats=mc_group)
                all_results=[ref_result,*target_results.values()]
                bundles=[{name:table.assign(experiment=m.peaks.experiment.iloc[0],raw_file=m.peaks.raw_file.iloc[0]) for name,table in _tables(m,gap,threshold).items()} for m in all_results]
                for name in bundles[0]: tables[name]=pd.concat([bundle[name] for bundle in bundles],ignore_index=True)
                return cached(excel_bytes, tables)
            lazy_download(st, 'Download merged comparison Excel workbook',comparison_workbook,'uv_ms_multi_sample.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='uv_map_multi_xlsx')
        else: st.info('Select eligible comparator RAWs to create a reference-based merged table. Reduced and non-reduced are kept separate.')
    st.markdown('**Batch download**')
    batch=st.multiselect('RAWs to export',list(options),default=[chosen],format_func=label,key='uv_map_batch_'+sig)
    if batch and st.button('Prepare batch ZIP',key='uv_map_prepare_batch'):
        out=io.BytesIO()
        with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
            for k in batch:
                s,vv,_=options[k]; m=build(k); folder=_slug(s.raw_file)+'_'+k[:8]
                bundle=_tables(m,gap,threshold)
                z.writestr(folder+'/uv_ms.xlsx',cached(excel_bytes, bundle))
                for name,table in bundle.items(): z.writestr(folder+'/'+name+'.csv',cached(csv_bytes, table))
                z.writestr(folder+'/statistics.png',cached(statistics_bytes, cached(association_statistics, m.peaks)))
                _,_,cs,gs=cached(ms_association, m,gap)
                z.writestr(folder+'/ms_statistics.png',cached(statistics_bytes, gs[['category','group_count']].merge(cs[['category','ms_area_pct']],on='category'),fields=('group_count','ms_area_pct'),titles=('Selected MS groups','Selected MS Area (%)')))
                mcp=bundle['MC_UV_Peaks']
                z.writestr(folder+'/mc_uv_statistics.png',cached(statistics_bytes,bundle['MC_UV_Statistics'],fields=('peak_count','uv_area_pct'),titles=('MC UV count','MC UV Area (%)')))
                z.writestr(folder+'/mc_ms_statistics.png',cached(statistics_bytes,bundle['MC_MS_Statistics'],fields=('peptide_count','ms_area_pct'),titles=('MC MS count','MC eligible MS Area (%)')))
                t=tm.get(s.trace_id)
                if t is not None:
                    z.writestr(folder+'/Raw_UV_Trace.csv',cached(csv_bytes, t.data))
                    z.writestr(folder+'/chromatogram.png',cached(chromatogram_bytes, t,mcp,mode)); z.writestr(folder+'/chromatogram.svg',cached(chromatogram_bytes, t,mcp,mode,'svg'))
                    z.writestr(folder+'/chromatogram.html',cached(adaptive_chromatogram_html, cached(chromatogram_plot, t,mcp,mode,components=m.components)).encode())
        st.download_button('Download batch ZIP',out.getvalue(),'uv_ms_batch.zip','application/zip',key='uv_map_batch_download', on_click='ignore')
