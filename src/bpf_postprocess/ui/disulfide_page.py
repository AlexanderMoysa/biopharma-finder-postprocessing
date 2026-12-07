"""Full-page workspace: manual expected bonds, then explicit paired RAW analysis."""
from __future__ import annotations
from bpf_postprocess.ui.methodology import chart
from bpf_postprocess.ui.performance import cached, cached_batch
from bpf_postprocess.ui.performance import lazy_download
import hashlib
from dataclasses import replace
import pandas as pd
import streamlit as st
from bpf_postprocess.processing.coverage import reference_chains,default_mapping_proteins,check_sequences
from bpf_postprocess.processing.disulfide import cysteines,validate_expected,analyze_pair,bond_key
from bpf_postprocess.processing.ss_statistics import REQUIRED, COLORS, compare_bonds
from bpf_postprocess.processing.selection import selected_rows
from bpf_postprocess.processing.peptide_selection import apply_peptide_exclusions
from bpf_postprocess.processing.sample_matching import match_uv,run_key
from bpf_postprocess.processing.uv_ms_mapping import map_uv_ms
from bpf_postprocess.ui.uv_alignment_panel import _id
from bpf_postprocess.ui.project_panel import remember_on_exit,widget_options
from bpf_postprocess.ui.table_columns import show_table
from bpf_postprocess.ui.section_styles import section_title
from bpf_postprocess.reports.disulfide_figures import cysteine_map,overlay_data,overlay_plot,overlay_bytes
from bpf_postprocess.reports.adaptive_chromatogram import adaptive_chromatogram_html
from bpf_postprocess.reports.chromatogram_layout import data_range
from bpf_postprocess.reports.exports import excel_bytes,csv_bytes
from bpf_postprocess.ui.chromatogram_view import chromatogram_view


def _hash(*args):return hashlib.sha256(repr(args).encode()).hexdigest()[:16]


def open_disulfide():
    st.session_state['ss_workspace_open']=True


def close_disulfide():
    st.session_state['ss_workspace_open']=False


def _compatible(reference, other):
    cmap={c.number:c.sequence for c in other}
    return all(cmap.get(c.number)==c.sequence for c in reference)


def _choose_cysteines(a, b, state, free, fp, name):
    """The second dropdown contains only unpaired sites other than the first."""
    k1='ss_cys1_'+fp; k2='ss_cys2_'+fp
    widget_options(state,k1,free)
    first=a.selectbox('Cysteine 1',free,format_func=name,key=k1)
    second_options=[site for site in free if site!=first]
    widget_options(state,k2,second_options)
    second=b.selectbox('Cysteine 2',second_options,format_func=name,key=k2)
    return first,second


def _table(frame,name):
    if frame.empty:st.caption('No records.');return
    show_table(frame,table_id='ss_'+name,hide_index=True,width='stretch',height=min(440,50+35*len(frame)))
    lazy_download(st, 'Download CSV',lambda: cached(csv_bytes, frame),f'ss_{name}.csv','text/csv',key='ss_download_'+name)


def _uv_data(dataset):
    integ=st.session_state.get('uv_integration',[]); traces=st.session_state.get('uv_traces',[])
    im={x.source_id:x for x in integ}; tm={x.source_id:x for x in traces}
    runs=[run_key(*r) for r in dataset.runs[['experiment','raw_file']].drop_duplicates().itertuples(index=False,name=None)]
    matched=cached(match_uv, runs,integ,traces,st.session_state.get('uv_match_overrides',{}))
    lookup={(r.experiment,r.raw_file):r for r in matched.itertuples(index=False) if r.experiment and r.raw_file}
    saved=st.session_state.get('uv_alignment_applied',{}); exclusions=st.session_state.get('uv_peak_exclusions',{})
    def build(exp,raw,rows):
        item=lookup.get((exp,raw))
        if item is None:return None,None,'No matched UV source'
        trace=tm.get(item.trace_id); integration=im.get(item.integration_id)
        k=_id(exp,raw,item.integration_id,item.trace_id); v=saved.get(k,{})
        if integration is None:return None,trace,'No UV integration'
        if item.alignment_status!='Not calculated':return None,trace,item.alignment_status
        if not v.get('confirmed') or v.get('delay') is None:return None,trace,'UV alignment not confirmed'
        mapping=cached(map_uv_ms, rows,integration,v['delay'],experiment=exp,raw_file=raw,confirmed=True,trace=trace,exclusions=exclusions.get(k,{}))
        return mapping,trace,'Confirmed UV alignment'
    return build


@remember_on_exit
def disulfide_page(dataset):
    with st.container(key='section_ss'):
        section_title('Disulfide Mapping','ss')
        st.button('Back to analysis',key='ss_back',on_click=close_disulfide)
        st.caption('Existing BF peptide IDs only. No RAW MS/MS processing. Expected bonds are a user-defined reference, not a localization result.')
        source=dataset.data; exp_names=sorted(source.experiment.astype(str).unique())
        if not exp_names:st.info('Import a BF experiment first.');return
        st.subheader('1 · Expected Disulfide Bonds')
        widget_options(st.session_state,'ss_reference_source',exp_names)
        ref_exp=st.selectbox('Protein sequence source (not analysis RAW selection)',exp_names,key='ss_reference_source')
        refs=cached(reference_chains, ref_exp,source,dataset.experiments)
        if not refs:st.info('No protein reference sequence found. Import BF results with chain positions and sequences.');return
        signature=_hash(ref_exp,[(c.number,c.sequence) for c in refs]); numbers=[c.number for c in refs]
        included=st.multiselect('Protein chains to map',numbers,default=default_mapping_proteins(refs),format_func=lambda n:next(f'{c.number}: {c.name}' for c in refs if c.number==n),key='ss_chains_'+signature)
        chains=[]
        with st.expander('Verify protein reference sequences',expanded=any(not c.verified for c in refs if c.number in included)):
            for c in refs:
                if c.number not in included:continue
                seq=st.text_input(f'{c.number}: {c.name}',c.sequence,key=f'ss_seq_{signature}_{c.number}').replace(' ','').upper()
                verified=st.checkbox(f'Complete sequence verified · {c.number}',value=c.verified,key=f'ss_verify_{signature}_{c.number}')
                chains.append(replace(c,sequence=seq,verified=verified))
        try:chains=check_sequences(chains)
        except ValueError as exc:st.error(str(exc));return
        if not chains or not all(c.verified for c in chains):st.info('Verify all selected complete protein sequences before defining SS bonds.');return
        sites=cysteines(chains)
        if len(sites)<2:st.info('At least two cysteines required.');return
        fp=_hash([(c.number,c.sequence) for c in chains]); store=st.session_state.setdefault('ss_expected_structures',{})
        structure=store.setdefault(fp,{'bonds':[],'confirmed':False,'source_note':''}); bonds=structure['bonds']; confirmed=structure['confirmed']
        def name(s):return f'{s[0]}:{next(c.name for c in chains if c.number==s[0])} · C{s[1]}'
        chart(st,cached(cysteine_map, chains,bonds),'ss_map',width='stretch',theme=None,key='ss_cysteine_'+fp)
        used={tuple(x) for b in bonds for x in b}; free=[s for s in sites if s not in used]
        if not confirmed and len(free)>=2:
            a,b=st.columns(2)
            first,second=_choose_cysteines(a,b,st.session_state,free,fp,name)
            if st.button('Add SS bond',disabled=first==second,key='ss_add_'+fp):
                bonds.append(bond_key(first,second));st.session_state.pop('ss_analysis_signature',None);st.rerun()
        st.caption(f'{len(bonds)} expected bonds · {len(free)} unpaired cysteines')
        if bonds:
            st.dataframe(pd.DataFrame([{'Bond No.':i+1,'Cysteine 1':name(a),'Cysteine 2':name(b)} for i,(a,b) in enumerate(bonds)]),hide_index=True,width='stretch')
        if not confirmed:
            if bonds:
                remove=st.selectbox('Remove bond',range(len(bonds)),format_func=lambda i:f'{name(bonds[i][0])} — {name(bonds[i][1])}',key='ss_remove_index_'+fp)
                if st.button('Remove selected bond',key='ss_remove_'+fp):
                    bonds.pop(remove);st.session_state.pop('ss_analysis_signature',None);st.rerun()
            note=st.text_input('Reference source / verification note (optional)',value=structure.get('source_note',''),key='ss_note_'+fp,help='Manually checked UniProt accession, BF output, literature or internal reference.')
            if st.button('Confirm expected disulfide bonds',disabled=not bonds,type='primary',key='ss_confirm_'+fp):
                try:
                    structure.update(bonds=validate_expected(chains,bonds),confirmed=True,source_note=note)
                    st.session_state.pop('ss_analysis_signature',None);st.rerun()
                except ValueError as exc:st.error(str(exc))
            st.info('Structure editing only — no BF/UV mapping or export generation. Confirm the bond table to enable experiment selection.');return
        st.success('Expected disulfide structure confirmed. '+structure.get('source_note',''))
        if st.button('Edit expected bonds',key='ss_edit_'+fp):
            structure['confirmed']=False;st.session_state.pop('ss_analysis_signature',None);st.rerun()
        try:bonds=validate_expected(chains,bonds)
        except ValueError as exc:st.error(str(exc));return
        st.subheader('2 · Experiment and RAW selection')
        labels=st.session_state.get('run_labels',dataset.runs)
        eligible=[]
        for exp in exp_names:
            e=labels.loc[labels.experiment.eq(exp)]
            if not {'Reduced','Non-reduced'}<=set(e.preparation):continue
            if exp==ref_exp or _compatible(chains,cached(reference_chains, exp,source,dataset.experiments)):eligible.append(exp)
        if not eligible:st.info('No sequence-compatible experiment has both Reduced and Non-reduced RAW labels. Apply RAW run labels first.');return
        key='ss_experiments_'+fp;widget_options(st.session_state,key,eligible,multiple=True)
        exps=st.multiselect('BioPharma Finder experiments',eligible,default=eligible,key=key)
        pairs=[]
        for exp in exps:
            e=labels.loc[labels.experiment.eq(exp)]; nk='ss_nr_'+_hash(fp,exp);rk='ss_r_'+_hash(fp,exp)
            ns=e.loc[e.preparation.eq('Non-reduced'),'raw_file'].tolist();rs=e.loc[e.preparation.eq('Reduced'),'raw_file'].tolist()
            widget_options(st.session_state,nk,ns);widget_options(st.session_state,rk,rs)
            a,b=st.columns(2);n=a.selectbox(exp+' · Non-reduced RAW',ns,key=nk);r=b.selectbox(exp+' · Reduced RAW',rs,key=rk)
            pairs.append((exp,n,r))
        respect=st.checkbox('Respect applied component and peptide exclusions',value=True,key='ss_respect_exclusions')
        conf=st.number_input('Minimum BF confidence (%) — 0 keeps missing values',min_value=0.,max_value=100.,value=0.,key='ss_min_confidence')
        gap=st.number_input('Group same SS ID by NR RT gap (min)',min_value=.001,max_value=1.,value=.06,format='%.3f',key='ss_rt_gap')
        st.caption('Independent RAW scope: the main sidebar preparation / sample filters are not applied here. BF confidence and explicit exclusions can be applied to both RAWs. Different RTs after reduction are expected.')
        workers=st.radio('SS calculation workers', [1,2], horizontal=True, key='ss_analysis_workers',
                         help='Two processes only for independent uncached RAW pairs; one is usually faster for small datasets. Does not change analytical results.')
        threshold=st.number_input('Minimum dominant peptide MS Area for UV classification (%)',min_value=0.,max_value=100.,value=50.,key='ss_uv_dominance_threshold',help='Use the existing Main peptide; ties and low dominance are uncertain. A minor SS component does not classify the full UV area.')
        sig=_hash(fp,bonds,pairs,respect,conf,gap,threshold)
        if st.button('Run Disulfide Mapping',disabled=not pairs,key='ss_run',type='primary'):st.session_state['ss_analysis_signature']=sig
        if not pairs or st.session_state.get('ss_analysis_signature')!=sig:
            st.info('Select RAW pairs and click Run Disulfide Mapping. Results are not calculated while editing the expected bonds.');return
        data=source
        if respect:data=apply_peptide_exclusions(selected_rows(data,st.session_state.get('excluded_component_keys',set())),st.session_state.get('excluded_peptide_features',set()))
        if conf>0:data=data.loc[pd.to_numeric(data.confidence_pct,errors='coerce').ge(conf)]
        uv=_uv_data(dataset); results={}; tables={k:[] for k in ('Complexes','Constituents','Expected_bond_coverage','Statistics','Residual_SS','Connectivity_distribution','UV_connectivity','UV_connectivity_distribution','Non_native_bond_evidence')}
        with st.spinner('Checking imported BF disulfide identifications...'):
            tasks=[]; contexts=[]
            for exp,n,r in pairs:
                nr=data.loc[data.experiment.eq(exp)&data.raw_file.eq(n)].reset_index(drop=True);red=data.loc[data.experiment.eq(exp)&data.raw_file.eq(r)].reset_index(drop=True)
                try:
                    nm,nt,ns=uv(exp,n,nr);rm,rt,rs=uv(exp,r,red)
                    tasks.append(((nr,red,chains,bonds),dict(nr_uv=nm,reduced_uv=rm,rt_gap=gap,dominance_threshold=threshold)))
                    contexts.append((exp,n,r,nm,nt,rm,rt,ns,rs))
                except ValueError as exc:st.error(f'{exp}: {exc}');continue
            calculated,mode=cached_batch(analyze_pair,tasks,workers)
            st.caption('SS calculation: '+mode)
            for (exp,n,r,nm,nt,rm,rt,ns,rs),(res,error,hit) in zip(contexts,calculated):
                if error is not None:st.error(f'{exp}: {error}');continue
                results[exp]=(res,nm,nt,rm,rt,ns,rs)
                for key,frame in zip(tables,(res.complexes,res.constituents,res.coverage,res.statistics,res.residual,res.connectivity_summary,res.uv_connectivity,res.uv_connectivity_summary,res.nonnative_bonds)):
                    tables[key].append(frame.assign(pair_experiment=exp,non_reduced_raw=n,reduced_raw=r))
        if not results:return
        combined={k:pd.concat(v,ignore_index=True) if v else pd.DataFrame() for k,v in tables.items()}
        st.subheader('3 · Disulfide Mapping Results')
        status_options=sorted(combined['Complexes'].get('connectivity_status',pd.Series(dtype=str)).unique())
        filter_key='ss_connectivity_filter_'+fp
        widget_options(st.session_state,filter_key,status_options,multiple=True,select_new_if_all=True)
        status_filter=st.multiselect('Connectivity status (table display only)',status_options,default=status_options,key=filter_key) if status_options else []
        st.markdown('**Non-native SS evidence**')
        required=combined['Complexes'].loc[combined['Complexes'].get('non_native_required',pd.Series(False,index=combined['Complexes'].index)).fillna(False)]
        if len(required):
            st.warning(f'{len(required)} SS RT groups require at least one bond outside the confirmed expected map. This is sequence-level evidence, not proof of a preparation artifact.')
        else:st.info('No required non-native SS connectivity observed in the selected BF identifications. This does not establish absence.')
        with st.expander('Non-native SS complexes · detailed table',expanded=False):_table(required,'Non_native_complexes')
        combined['Non_native_complexes']=required
        for key in ('Expected_bond_coverage','Complexes','Constituents','Residual_SS'):
            frame=combined[key]
            if key=='Complexes' and not frame.empty:frame=frame.loc[frame.connectivity_status.isin(status_filter)]
            st.markdown('**'+key.replace('_',' ')+'**');_table(frame,key)
        st.caption('Complete Excel and statistical summaries retain every analyzed complex regardless of the display filter.')
        st.caption('For repeated peptide occurrences, the same Reduced ID is evidence of sequence presence, not independent copy-number evidence. Candidate-only connectivity is not site-localized MS/MS evidence. Mass balance uses measured mono masses of compatible unmodified parents only; modified/unsupported cases remain blank. Reduced constituent areas can repeat across complexes and must not be summed across rows.')
        st.subheader('4 · Reduced / Non-reduced UV overlay')
        key='ss_overlay_exp_'+fp;widget_options(st.session_state,key,list(results))
        exp=st.selectbox('Overlay experiment',list(results),key=key);res,nm,nt,rm,rt,ns,rs=results[exp]
        st.caption(f'Non-reduced: {ns} · Reduced: {rs}')
        if nt is not None or rt is not None:
            if nt is not None and rt is not None and (nt.wavelength_nm!=rt.wavelength_nm or nt.channel!=rt.channel):
                st.warning('UV channels/wavelengths differ: overlay disabled. Correct source matching first.')
            else:
                opts=[0,-1]+res.complexes.get('complex_no',pd.Series(dtype=int)).tolist(); key='ss_overlay_complex_'+_hash(fp,exp);widget_options(st.session_state,key,opts)
                choice=st.selectbox('Highlight disulfide-linked peptide',opts,format_func=lambda i:'All SS complexes' if not i else 'Non-native required SS complexes' if i==-1 else f'{i} · '+str(res.complexes.loc[res.complexes.complex_no.eq(i),'identification'].iloc[0]),key=key)
                show_nr=st.checkbox('Non-reduced',True,key='ss_show_nr');show_r=st.checkbox('Reduced',True,key='ss_show_r')
                c=res.complexes
                if choice and not c.empty:
                    c=c.loc[c.non_native_required] if choice==-1 else c.loc[c.complex_no.eq(choice)]
                d=res.constituents
                if choice and not d.empty:
                    d=d.loc[d.complex_no.isin(c.complex_no)] if not c.empty else d.iloc[:0]
                series=overlay_data(nt if show_nr else None,rt if show_r else None,nm,rm,c,d,res.residual if not choice else res.residual.loc[res.residual.identification.isin(c.get('identification',pd.Series(dtype=str)))])
                xs=[v for trace,*_ in series if trace is not None for v in trace.data.time_min]; ys=[v for trace,*_ in series if trace is not None for v in trace.data.signal_mau]
                if xs:
                    fig,xr,yr=chromatogram_view('ss_overlay_axes_'+_hash(fp,exp),data_range(xs),data_range(ys),lambda x,y:cached(overlay_plot, series,x,y))
                    lazy_download(st, 'Download overlay HTML',lambda: cached(adaptive_chromatogram_html, fig).encode('utf-8'),'disulfide_overlay.html','text/html',key='ss_overlay_html')
                    for ext in ('png','svg'):
                        lazy_download(st, 'Download overlay '+ext.upper(),lambda: cached(overlay_bytes, series,ext,xr,yr),'disulfide_overlay.'+ext,'image/png' if ext=='png' else 'image/svg+xml',key='ss_overlay_'+ext)
                else:st.info('Enable a UV trace to display the overlay.')
        else:st.info('No matched raw UV traces. MS-only analysis remains available.')
        st.subheader('5 · Disulfide Mapping Statistics')
        _table(combined['Statistics'],'Statistics')
        if not combined['Complexes'].empty:
            import plotly.express as px
            stat=combined['Complexes'].groupby(['pair_experiment','connectivity_status'],dropna=False).nr_ss_ms_area_pct.sum().reset_index()
            chart(st,px.bar(stat,x='pair_experiment',y='nr_ss_ms_area_pct',color='connectivity_status',labels={'nr_ss_ms_area_pct':'Relative selected SS MS Area (%)'},title='SS signal by connectivity status'),'ss_stats',width='stretch',key='ss_stats_chart')
            combined['Connectivity_MS_summary']=stat
            matrix=combined['Complexes'].groupby(['identification','modification','peptide_sequence','pair_experiment'],dropna=False).nr_ss_ms_area_pct.sum().unstack('pair_experiment').reset_index()
            st.markdown('**Multi-sample SS comparison · relative selected SS MS signal by full BF ID**')
            st.caption('RT-separated groups are summed in this table only. Missing IDs remain blank; separate RT groups are retained in Complexes.')
            _table(matrix,'Multi_sample_SS');combined['Multi_sample_SS']=matrix
        from bpf_postprocess.ui.ss_statistics_panel import render_statistics
        render_statistics(combined,results,exp,threshold,_table)
        st.markdown('**Replicate-level disulfide comparison**')
        level=st.radio('Comparison level',['Individual RAW files','Sample means','Group means'],horizontal=True,key='rep_cmp_level_ss')
        if level!='Individual RAW files':
            from bpf_postprocess.processing.replicate_comparison import ss_observations
            from bpf_postprocess.ui.replicate_panel import render_replicate_panel
            metric=st.radio('SS quantitation',['Non-native SS metrics (%)','SS peptide relative MS Area (%)'],horizontal=True,key='rep_cmp_quantity_ss')
            meta=[]
            for experiment,nr_raw,r_raw in pairs:
                if experiment not in results:continue
                row=labels.loc[labels.experiment.eq(experiment)&labels.raw_file.eq(nr_raw)].iloc[0]
                rlabel=labels.loc[labels.experiment.eq(experiment)&labels.raw_file.eq(r_raw)].iloc[0]
                if any(str(row.get(k,''))!=str(rlabel.get(k,'')) for k in ('sample','sample_group','replicate')):
                    st.warning(f'{experiment}: paired RAW labels differ. Check sample/group/replicate assignment; group comparison uses NR labels.')
                meta.append(dict(run=experiment,sample=row['sample'],sample_group=row['sample_group'],preparation='Non-reduced'))
            st.caption('Pair metadata use the Non-reduced RAW labels. Only successfully analyzed pairs are included; one pair per BF experiment. UV metrics need confirmed UV alignment.')
            render_replicate_panel(cached(ss_observations,combined['Statistics'],combined['Complexes'],metric),pd.DataFrame(meta),level,metric,'ss',exp)

        expected=pd.DataFrame([{'cysteine_1':name(a),'cysteine_2':name(b),'reference_source':structure.get('source_note',''),'sequence_source_experiment':ref_exp} for a,b in bonds]);combined['Expected_bonds']=expected
        combined['Reference_sequences']=pd.DataFrame([dict(chain=c.number,name=c.name,sequence=c.sequence) for c in chains])
        lazy_download(st, 'Download complete Disulfide Mapping Excel',lambda: cached(excel_bytes, combined),'disulfide_mapping.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='ss_export_all')
        st.caption('UV areas count each associated included peak once per RAW summary. MS fractions describe selected signal, not molar disulfide abundance or UV purity. A lack of identification does not prove absence of a bond.')
