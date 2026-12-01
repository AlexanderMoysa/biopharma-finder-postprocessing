"""Independent UV ingestion and inspection; peptide mapping is a separate dialog."""
from __future__ import annotations
from bpf_postprocess.ui.performance import cached
from bpf_postprocess.ui.performance import lazy_download
import hashlib
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
from bpf_postprocess.importers.uv_chromatogram_importer import read_uv_chromatogram
from bpf_postprocess.importers.uv_integration_importer import read_uv_integration
from bpf_postprocess.processing.sample_matching import match_uv, run_key
from bpf_postprocess.ui.table_columns import show_table
from bpf_postprocess.ui.chromatogram_view import chromatogram_view
from bpf_postprocess.reports.chromatogram_layout import data_range,add_peak_labels
import numpy as np
from bpf_postprocess.project import ProjectSource
from bpf_postprocess.ui.project_panel import SOURCE_KEY, local_paths, replace_sources, widget_options


def _upload(label, types, key, parser):
    files=st.file_uploader(label,type=types,accept_multiple_files=True,key=key+'_files_'+str(st.session_state.get('_project_import_generation',0)))
    paths=st.text_area('Or import '+label+' by local path (one per line)',key='_project_ui_'+key+'_paths')
    a,b=st.columns(2)
    if a.button('Import '+label,disabled=not files and not paths.strip(),key=key+'_import'):
        records={x.source_id:x for x in st.session_state.get(key,[])}
        sources={hashlib.sha256(s.payload).hexdigest():s for s in st.session_state.get(SOURCE_KEY,[]) if s.kind==key}
        try:
            inputs=[(f.name,f.getvalue(),None) for f in files]
            inputs.extend((p.name,p.read_bytes(),str(p)) for p in local_paths(paths,key))
            for name,content,origin in inputs:
                try:
                    item=parser(content,name)
                    records[item.source_id]=item
                    sources[hashlib.sha256(content).hexdigest()]=ProjectSource(key,name,content,origin)
                    st.success(f'{name}: {item.sample_name} · {len(item.data):,} records')
                except Exception as exc: st.error(f'{name}: {exc}')
            st.session_state[key]=list(records.values())
            replace_sources(st.session_state,key,sources.values())
        except Exception as exc: st.error(str(exc))
    if b.button('Clear '+label,key=key+'_clear',disabled=not st.session_state.get(key)):
        st.session_state[key]=[]
        replace_sources(st.session_state,key,[])
    return st.session_state.get(key,[])


def _export(frame, key, filename):
    lazy_download(st, 'Download CSV',lambda: frame.to_csv(index=False).encode('utf-8-sig'),filename,'text/csv',key=key)


def uv_import_panel(dataset):
    st.markdown('**2 · UV integration data**')
    integration=_upload('UV integration data',['xls','xlsx'],'uv_integration',read_uv_integration)
    st.markdown('**3 · Raw UV chromatogram data**')
    traces=_upload('Raw UV chromatograms',['txt'],'uv_traces',read_uv_chromatogram)
    st.caption('Sample names come from the internal Injection Name / Name fields, not the uploaded filenames.')
    if not integration and not traces:
        return
    runs=[] if dataset is None else list(dataset.runs[['experiment','raw_file']].drop_duplicates().itertuples(index=False,name=None))
    runs=[run_key(*r) for r in runs]
    all_items=integration+traces
    for item in all_items:
        for warning in item.warnings:
            st.warning(f'{item.source_file}: {warning}')
    inventory=pd.DataFrame([{'type':'Integration' if x.source_id.startswith('integration:') else 'Raw UV', 'source_file':x.source_file,
        'sample_name':x.sample_name,'channel':x.channel,'wavelength_nm':x.wavelength_nm,'records':len(x.data),
        'injection_number':x.metadata.get('injection information',{}).get('Number',''),
        'position':x.metadata.get('injection information',{}).get('Position',x.metadata.get('vial number',''))}
        for x in all_items])
    show_table(inventory,table_id='uv_inventory',hide_index=True,width='stretch')
    _export(inventory,'uv_inventory_csv','uv_inventory.csv')
    with st.expander('Sample matching · manual overrides',expanded=False):
        st.caption('One integration report and one trace per MS RAW. Ambiguous names and duplicate candidates remain unassigned. Manual overrides are not automatic identity checks.')
        saved=st.session_state.setdefault('uv_match_overrides',{})
        valid={x.source_id for x in all_items}
        saved={k:v for k,v in saved.items() if k in valid and (v is None or v in runs)}
        opts=['Automatic','Unassigned']+runs
        signature=hashlib.sha1(repr(runs).encode()).hexdigest()[:10]
        for item in all_items:
            current=saved.get(item.source_id,'Automatic') if item.source_id in saved else 'Automatic'
            if item.source_id in saved and saved[item.source_id] is None: current='Unassigned'
            chosen=st.selectbox(f'{item.source_file} · {item.sample_name}',opts,index=opts.index(current),
                format_func=lambda x:x if isinstance(x,str) else ' / '.join(x),key=f'uv_override_{item.source_id}_{signature}')
            if chosen=='Automatic': saved.pop(item.source_id,None)
            else: saved[item.source_id]=None if chosen=='Unassigned' else chosen
        st.session_state['uv_match_overrides']=saved
    matched=cached(match_uv, runs,integration,traces,st.session_state['uv_match_overrides'])
    st.markdown('**UV–MS data matching**')
    show_table(matched.drop(columns=['integration_id','trace_id']),table_id='uv_matching',hide_index=True,width='stretch')
    _export(matched.drop(columns=['integration_id','trace_id']),'uv_matching_csv','uv_ms_matching.csv')
    if integration:
        st.markdown('**Integrated UV peaks**')
        items=[]
        for x in integration:
            items.append(x.data.assign(sample_name=x.sample_name,source_file=x.source_file,channel=x.channel,wavelength_nm=x.wavelength_nm))
        peaks=pd.concat(items,ignore_index=True)
        show_table(peaks,table_id='uv_peaks',hide_index=True,width='stretch')
        _export(peaks,'uv_peaks_csv','uv_integrated_peaks.csv')
    if traces:
        st.markdown('**Raw UV chromatogram inspection**')
        lookup={x.source_id:x for x in traces}
        widget_options(st.session_state,'uv_preview_trace',list(lookup))
        choice=st.selectbox('UV trace',list(lookup),format_func=lambda k:f'{lookup[k].sample_name} · {lookup[k].source_file}',key='uv_preview_trace')
        t=lookup[choice]; d=t.data
        fig=go.Figure(go.Scattergl(x=d.time_min,y=d.signal_mau,mode='lines',name='UV',line={'width':1,'color':'#28669b'}))
        fig.update_layout(xaxis_title='Time (min)',yaxis_title='Absorbance (mAU)',title=f'{t.sample_name} · {t.wavelength_nm or "?"} nm',height=400)
        # Associate labels only using an unambiguous matched integration report.
        def peak_labels(item, name=''):
            linked=matched.loc[matched.trace_id.eq(item.source_id)&matched.alignment_status.eq('Not calculated'),'integration_id'].unique().tolist()
            reports=[v for v in integration if v.source_id in linked]
            if not reports and not runs:
                reports=[v for v in integration if (v.sample_name,v.channel,v.wavelength_nm)==(item.sample_name,item.channel,item.wavelength_nm)]
            if len(reports)!=1: return []
            result=[]
            for peak in reports[0].data.itertuples():
                y=float(np.interp(peak.rt_min,item.data.time_min,item.data.signal_mau))
                result.append({'rt':peak.rt_min,'y':y,'label':f'{name}Peak {peak.peak_no}'})
            return result
        labels=[dict(p,rt_only=True) for p in peak_labels(t)]
        if not labels: st.caption('RT labels require one unambiguously matched integration report.')
        xd,yd=data_range(d.time_min),data_range(d.signal_mau)
        chromatogram_view('uv_trace_plot_'+choice,xd,yd,lambda x,y:cached(add_peak_labels, fig,labels,x or xd,y))
        eligible=[k for k,v in lookup.items() if k!=choice and v.channel.casefold()==t.channel.casefold() and v.wavelength_nm==t.wavelength_nm]
        widget_options(st.session_state,'uv_overlay_'+choice,eligible,multiple=True)
        other=st.multiselect('Additional UV traces for common-axis overlay', eligible,
            format_func=lambda k:lookup[k].sample_name+' · '+lookup[k].source_file,key='uv_overlay_'+choice)
        if other:
            overlay=go.Figure(); all_x=[]; all_y=[]; overlay_labels=[]
            colors=['#28669b','#b55420','#269678','#865ab5','#9a7018','#527985']
            for i,k in enumerate([choice,*other]):
                item=lookup[k]; z=item.data; color=colors[i%len(colors)]
                overlay.add_trace(go.Scattergl(x=z.time_min,y=z.signal_mau,mode='lines',name=item.sample_name+' · '+item.source_file,line=dict(color=color)))
                for p in peak_labels(item,item.sample_name+' · '):
                    overlay_labels.append(dict(p,color=color))
                all_x.extend(z.time_min); all_y.extend(z.signal_mau)
            overlay.update_layout(title='UV trace comparison · common axes',xaxis_title='RT (min)',yaxis_title='Absorbance (mAU)')
            ox,oy=data_range(all_x),data_range(all_y)
            chromatogram_view('uv_compare_'+choice,ox,oy,lambda x,y:cached(add_peak_labels, overlay,overlay_labels,x or ox,y))
        with st.expander('Raw UV data points'):
            show_table(d,table_id='uv_trace_points',hide_index=True,width='stretch',height=300)
            _export(d,'uv_trace_csv','uv_trace.csv')
    from bpf_postprocess.ui.uv_alignment_panel import alignment_panel
    with st.container(key="section_alignment"):
        from bpf_postprocess.ui.section_styles import section_title
        section_title("RT Alignment", "alignment")
        alignment_panel(dataset, matched, integration, traces)
