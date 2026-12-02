"""Automatic MC summary, genuinely lazy auxiliary tables and extended charts."""
from __future__ import annotations
from bpf_postprocess.ui.methodology import chart,extended_method
import io
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from bpf_postprocess.ui.performance import cached,lazy_download,plotly_html_bytes
from bpf_postprocess.ui.table_columns import show_table
from bpf_postprocess.reports.exports import csv_bytes,excel_bytes
from bpf_postprocess.reports.uv_ms_figures import statistics_plot,statistics_bytes,category_color
from bpf_postprocess.processing.missed_cleavage import is_mc,category_key
from bpf_postprocess.processing.extended_analysis import digestion_quality,uv_quality,ms_quality,modification_quality
from bpf_postprocess.processing.coverage import reference_chains,calculate_coverage,default_mapping_proteins


def reveal(title,key):
    import streamlit as st
    key='uv_mc_visible_'+key
    visible=bool(st.session_state.get(key,False))
    if st.button(('▾ ' if visible else '▸ ')+title,key='toggle_'+key):
        visible=not visible;st.session_state[key]=visible
    return visible


def details(frame,title,key,*,downloads=False,download_name=None,**kwargs):
    """No dataframe, selector or export is constructed for a closed table."""
    import streamlit as st
    if not reveal(title,key):return
    show_table(frame,table_id=key,hide_index=True,width='stretch',**kwargs)
    if downloads:
        a,b=st.columns(2);name=download_name or key
        lazy_download(a,'Download CSV',lambda:cached(csv_bytes,frame),name+'.csv','text/csv',key=key+'_csv')
        lazy_download(b,'Download Excel',lambda:cached(excel_bytes,{name:frame}),name+'.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key=key+'_xlsx')


def mc_tables(m):
    return {'MC_UV_Peaks':m.peaks,'MC_MS_Components':m.components,'MC_MS_Peptides':m.peptides,'MC_UV_Statistics':m.uv_stats,'MC_MS_Statistics':m.ms_stats,'MC_Summary':pd.DataFrame([m.summary])}


def _fmt(v):return f'{v:.2f}%' if pd.notna(v) else 'N/A'


def cleavage_panel(mc):
    import streamlit as st
    s=mc.summary
    for level,d,count,area,title,metrics in [
        ('uv',mc.uv_stats,'peak_count','uv_area_pct','UV Missed Cleavage Statistics', [('Included UV peaks',s['included_uv_peaks']),('MC-dominant UV peaks',f"{s['mc_uv_peaks']}/{s['included_uv_peaks']}"),('Associated included UV Area',_fmt(s['mc_uv_area_pct']))]),
        ('ms',mc.ms_stats,'peptide_count','ms_area_pct','MS Missed Cleavage Statistics',[('Classified MS peptide features',s['classified_ms_peptides']),('MC peptide features',f"{s['mc_ms_peptides']}/{s['classified_ms_peptides']}"),('MC relative MS Area · classified',_fmt(s['mc_ms_area_pct']))])]:
        st.subheader(title)
        for col,(label,value) in zip(st.columns(3),metrics):col.metric(label,value)
        a,b=st.columns(2)
        chart(a,cached(statistics_plot,d,count,('Included UV peaks' if level=='uv' else 'Eligible MS peptide features')+' · count'),'mc_'+level+'_count',parameters=(f"Dominance threshold: {s['dominance_threshold_pct']}%" if level=='uv' else f"Peptide RT grouping gap: {s['peptide_group_gap_min']} min"),width='stretch',key='uv_mc_count_'+level)
        chart(b,cached(statistics_plot,d,area,('Included UV Area' if level=='uv' else 'Eligible MS Area (unknown MC included)')),'mc_'+level+'_area',parameters=(f"Dominance threshold: {s['dominance_threshold_pct']}%" if level=='uv' else f"Peptide RT grouping gap: {s['peptide_group_gap_min']} min"),width='stretch',key='uv_mc_area_'+level)
        details(d,title+' · detailed table','uv_mc_stats_'+level,downloads=True)
        a,b=st.columns(2)
        for col,ext in [(a,'png'),(b,'svg')]:
            lazy_download(col,title+' '+ext.upper(),lambda:cached(statistics_bytes,d,ext,fields=(count,area),titles=(title+' · count',title+' · area')),f'missed_cleavage_{level}.{ext}','image/'+('svg+xml' if ext=='svg' else ext),key='uv_mc_plot_'+level+ext)
    st.caption('UV: classify each included integrated peak once by existing Main peptide, subject to the dominance threshold; all included valid UV areas remain in the denominator. Unknown/Mixed/NoID are not zero MC. Invalid windows are unclassified. MS: all selected positive-area identified features, including unassigned MS, grouped by exact BF ID and adjacent RT gap; known gas-phase products, metal adducts and dimers/rearranged species are excluded from the MC quantitative pool. Donuts include eligible unknown MC; headline MS % uses classified area only. These are signal fractions, not molar abundance.')
    st.caption(f"Classified UV area: {_fmt(s['classified_uv_area_pct'])} · Classified MS / all selected MS Area: {_fmt(s['classified_ms_area_pct'])} · Artifact MS Area: {_fmt(s['artifact_ms_area_pct'])} · NoID MS Area: {_fmt(s['noid_ms_area_pct'])}")
    details(mc.peaks,'UV missed cleavage · per-peak audit','uv_mc_peak_audit',downloads=True,height=360)
    details(mc.peptides,'MS missed cleavage · peptide feature audit','uv_mc_peptide_audit',downloads=True,height=360)
    details(mc.components,'MS missed cleavage · component provenance and exclusions','uv_mc_component_audit',downloads=True,height=360)


def _figure(kind,title,xlabel,ylabel,series,*,stack=False):
    fig=go.Figure()
    for name,x,y,extra in series:
        if kind=='bar':fig.add_bar(name=name,x=x,y=y,**extra)
        elif kind=='histogram':fig.add_histogram(name=name,x=x,**extra)
        elif kind=='scatter':fig.add_scatter(name=name,x=x,y=y,mode='markers',**extra)
    fig.update_layout(title=title,xaxis_title=xlabel,yaxis_title=ylabel,barmode='stack' if stack else 'group',height=400)
    return fig


def _plot_bytes(fig,ext):
    """Static rendering for the bar/histogram/scatter diagnostics below."""
    from matplotlib import pyplot as plt
    f,ax=plt.subplots(figsize=(11,4.8));stack=fig.layout.barmode=='stack';bottom=None
    for t in fig.data:
        if t.type=='bar':
            x=list(t.x); y=np.asarray(t.y,dtype=float);label=t.name
            if stack:
                if bottom is None:bottom=np.zeros(len(y))
                ax.bar(x,y,bottom=bottom,label=label,color=t.marker.color if isinstance(t.marker.color,str) else None);bottom+=np.nan_to_num(y)
            elif len(fig.data)>1:
                i=len(ax.containers);n=len(fig.data);ix=np.arange(len(x));ax.bar(ix+(i-(n-1)/2)*.8/n,y,width=.8/n,label=label);ax.set_xticks(ix,x)
            else:ax.bar(x,y,label=label)
        elif t.type=='histogram':ax.hist(np.asarray(t.x,dtype=float),bins=20,alpha=.6,label=t.name)
        elif t.type=='scatter':
            if t.mode=='lines':ax.plot(t.x,t.y,'--',label=t.name)
            else:
                size=t.marker.size
                ax.scatter(t.x,t.y,s=np.asarray(size,dtype=float)**2 if size is not None else 20,alpha=.65,label=t.name)
        elif t.type=='heatmap':
            z=np.asarray(t.z,dtype=float);im=ax.imshow(np.ma.masked_invalid(z),aspect='auto',cmap='viridis');ax.set_xticks(range(len(t.x)),t.x);ax.set_yticks(range(len(t.y)),t.y);f.colorbar(im,ax=ax,label='%')
        elif t.type=='pie':
            if len(t.values):ax.pie(t.values,labels=t.labels,autopct='%1.1f%%',colors=t.marker.colors,wedgeprops={'width':.37})
            else:ax.text(.5,.5,'No included data',ha='center',transform=ax.transAxes)
    ax.set(title=fig.layout.title.text,xlabel=fig.layout.xaxis.title.text,ylabel=fig.layout.yaxis.title.text)
    if len(fig.data)>1 and any(t.type not in ('heatmap','pie') for t in fig.data):ax.legend(fontsize=8)
    ax.tick_params(axis='x',labelrotation=30);f.tight_layout();b=io.BytesIO();f.savefig(b,format=ext,dpi=180,bbox_inches='tight');plt.close(f);return b.getvalue()


def plot(fig,key):
    import streamlit as st
    chart(st,fig,extended_method(key),width='stretch',key=key)
    a,b,c=st.columns(3)
    for col,ext in [(a,'png'),(b,'svg')]:lazy_download(col,ext.upper(),lambda:cached(_plot_bytes,fig,ext),key+'.'+ext,'image/'+('svg+xml' if ext=='svg' else ext),key=key+ext)
    lazy_download(c,'HTML',lambda:cached(plotly_html_bytes,fig),key+'.html','text/html',key=key+'html')


def _numeric_hist(d,col,title,unit,key):
    x=pd.to_numeric(d[col],errors='coerce');x=x[np.isfinite(x)]
    if len(x):plot(_figure('histogram',title,unit,'Count',[(col,x,None,{})]),key)


def comparison_panel(summary,distribution,samples,groups,scope):
    import streamlit as st
    st.markdown('**Missed cleavage · comparison with reference**')
    st.caption('Run-level metrics use each run’s own included UV and classified MS denominators. Unknown/NoID are not zero. Check digestion methods and preparation before comparing. SD is unavailable at n=1; each Sample ID has equal weight in group statistics.')
    if 'digest_method' in summary and (summary.digest_method.nunique()>1 or summary.digest_method.str.contains('unavailable').any()):st.warning('Digestion method differs or is unavailable; verify comparability before interpreting changes.')
    for level,col in [('UV','uv_area_pct'),('MS','ms_area_pct')]:
        d=distribution.loc[distribution.level.eq(level)];runs=summary.run.tolist(); series=[]
        for cat in sorted(d.category.unique(),key=category_key):
            values=[]
            for run in runs:
                sub=d.loc[d.run.eq(run)]; val=sub.loc[sub.category.eq(cat),col]
                values.append(float(val.iloc[0]) if len(val) else (0. if sub[col].notna().any() else np.nan))
            series.append((cat,runs,values,{'marker_color':category_color(cat)}))
        plot(_figure('bar',level+' missed cleavage distribution','RAW','Area (%)',series,stack=True),'uv_mc_compare_'+level+scope)
    plot(_figure('bar','Total missed cleavage · independent UV/MS metrics','RAW','Area (%)',[(label,summary.run,summary[c],{}) for label,c in [('UV dominant MC','mc_uv_area_pct'),('MS classified MC','mc_ms_area_pct')]]),'uv_mc_total_compare_'+scope)
    details(summary,'Missed cleavage comparison · per RAW','uv_mc_compare_summary',downloads=True)
    details(distribution,'Missed cleavage distribution · all categories','uv_mc_compare_dist',downloads=True)
    details(samples,'Missed cleavage · Sample ID / replicate statistics','uv_mc_sample_stats',downloads=True)
    details(groups,'Missed cleavage · sample group statistics','uv_mc_group_stats',downloads=True)


def extended_panel(mc,dataset,experiment,*,comparison=None):
    import streamlit as st
    if not reveal('Extended Analysis','extended'):return
    st.subheader('Extended Peptide Mapping Analysis')
    section=st.radio('Extended analysis section',['Digestion Quality','UV–MS Quality','MS Quality','Modifications','Sequence Coverage','Sample Comparison'],horizontal=True,key='uv_mc_extended_section')
    tables={}
    if section=='Digestion Quality':
        chains=cached(reference_chains,experiment,dataset.data,dataset.experiments)
        meta=dataset.experiments.loc[dataset.experiments.experiment.eq(experiment)]
        spec=''
        if len(meta) and meta.iloc[0].get('digest_simple_cterm',False)==True:spec=meta.iloc[0].get('digest_specificity_cterm','')
        tables=cached(digestion_quality,mc,chains,spec)
        st.caption('Nonspecific cleavage is taken from explicit BF annotations; absence of the flag is not proof of specificity. Cleavage-site signal index uses observed species spanning or terminating at each site, not calibrated bond conversion.')
        for level,field in [('MS','ms_area_pct'),('UV','uv_area_pct')]:
            d=tables['Nonspecific_'+level].rename(columns={'specificity_category':'category'});plot(cached(statistics_plot,d,field,'BF nonspecific flag · '+level),'uv_mc_nonspecific_'+level)
        d=tables['Cleavage_Sites']
        if d.empty:st.info('Site analysis requires verified protein sequences and supported simple C-terminal specificity from BF metadata. It is not inferred from enzyme name alone.')
        else:plot(_figure('bar','Cleavage site missed signal index','Chain : site','MS signal index (%)',[('Missed',d.site,d.missed_signal_index_pct,{})]),'uv_mc_sites')
        d=tables['Peptide_Length_Mass'];_numeric_hist(d,'length','Peptide length · total residues in species','Residues','uv_mc_length');_numeric_hist(d,'mono_mass_da','Peptide mass','Monoisotopic mass (Da)','uv_mc_mass')
    elif section=='UV–MS Quality':
        tables=cached(uv_quality,mc);d=tables['UV_MS_Composition'];x=d.peak_no.astype(str)+' · '+d.rt_min.round(3).astype(str)
        plot(_figure('bar','Dominant peptide contribution (not UV purity)','UV peak · RT','Selected MS Area (%)',[(n,x,d[c],{}) for n,c in [('Main peptide','main_peptide_ms_area_pct'),('Other IDs','other_identified_pct'),('NoID','unidentified_pct')]],stack=True),'uv_mc_composition')
        q=d.dropna(subset=['recalculated_uv_area_pct','selected_ms_area_pct']);plot(_figure('scatter','Relative UV Area vs relative selected MS Area','Included UV Area (%)','All selected MS Area (%)',[('UV peak',q.recalculated_uv_area_pct,q.selected_ms_area_pct,{'text':q.main_ms_label})]),'uv_mc_uv_vs_ms')
        _numeric_hist(d,'rt_residual_sec','Dominant peptide RT residual · confirmed alignment','Corrected MS RT − UV RT (s)','uv_mc_rt_residual')
    elif section=='MS Quality':
        tables=cached(ms_quality,mc);d=tables['MS_Features'];q=d.loc[d.mc_eligible&d.delta_ppm.notna()];series=[(str(k),g.delta_ppm,None,{}) for k,g in q.groupby('delta_ppm_origin')]
        if series:plot(_figure('histogram','Mass error by provenance','Mass error (ppm)','Components',series),'uv_mc_mass_error')
        else:st.info('No eligible mass error values.')
        _numeric_hist(d.loc[d.mc_eligible],'confidence_pct','Identification confidence','Confidence (%)','uv_mc_confidence');_numeric_hist(d,'charge','Charge distribution','Charge','uv_mc_charge')
        color=st.radio('MS feature map color',['MC category','Modification','ID Type','Charge state'],horizontal=True,key='uv_mc_feature_color');field={'MC category':'mc_category','Modification':'modification','ID Type':'id_type','Charge state':'charge'}[color]
        q=d.dropna(subset=['corrected_rt_min','mono_mass_da']).copy();q['_color']=q[field].fillna('Unavailable').astype(str) if field in q else 'Unavailable';q['_size']=3+9*np.sqrt(q.ms_area/q.ms_area.max()) if len(q) else 3
        series=[(str(k),g.corrected_rt_min,g.mono_mass_da,{'marker':dict(size=g._size.tolist(),opacity=.65),'text':g.identification}) for k,g in q.groupby('_color')]
        if series:plot(_figure('scatter','BF MS feature map','Corrected MS RT (min)','Monoisotopic mass (Da)',series),'uv_mc_feature_map')
    elif section=='Modifications':
        tables=cached(modification_quality,mc);d=tables['Site_Specific_PTM_Proxy'];st.caption('Reuses existing modified/unmodified backbone MS Area fraction calculation; no calibrated site occupancy. Missing reference remains unavailable.')
        if not d.empty:
            matrix=d.pivot_table(index='backbone',columns='modification',values='modified_ms_area_pct',aggfunc='first',dropna=False);fig=go.Figure(go.Heatmap(x=matrix.columns.tolist(),y=matrix.index.tolist(),z=matrix.values,colorscale='Viridis'));fig.update_layout(title='Selected PTM fractions (%)');plot(fig,'uv_mc_ptm')
        else:st.info('No supported selected modified/unmodified peptide pairs.')
    elif section=='Sequence Coverage':
        chains=cached(reference_chains,experiment,dataset.data,dataset.experiments)
        if not chains or not default_mapping_proteins(chains):st.info('No target protein reference. Use Mapping · selected peptides to define the reference.')
        elif mc.peaks.empty:st.info('No selected run.')
        else:
            raw=mc.peaks.raw_file.iloc[0]
            report=cached(calculate_coverage,mc.components,experiment+' / '+raw,chains,selected_protein_numbers=default_mapping_proteins(chains))
            tables={'Protein_Coverage':report.summary,'Residue_Coverage':report.residue_table}
            d=report.summary
            plot(_figure('bar','Sequence coverage · imported reference','Protein','Coverage (%)',[('Coverage',d.protein,d.sequence_coverage_pct,{})]),'uv_mc_coverage')
            st.caption('Existing coverage calculation with imported reference and default target proteins; use Mapping · selected peptides for manually verified sequences and custom settings.')
            for warning in report.warnings[:5]:st.warning(warning)
    else:
        st.info('Multi-sample MC and PTM comparisons are available under Statistical comparison with reference below, using independent complete run profiles.')
    for name,frame in tables.items():details(frame,name.replace('_',' ')+' · detailed table','uv_mc_ext_'+name,downloads=True,height=320)
    if tables:lazy_download(st,'Download extended analysis workbook',lambda:cached(excel_bytes,tables),'extended_analysis.xlsx','application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',key='uv_mc_extended_xlsx')


def modification_comparison_panel(results,scope):
    import streamlit as st
    from bpf_postprocess.processing.extended_analysis import compare_modifications
    d=cached(compare_modifications,results)
    if d.empty:st.info('No supported selected modified/unmodified peptide pairs in comparison runs.');return
    d['attribute']=d.backbone+' · '+d.modification
    matrix=d.pivot_table(index='attribute',columns='run',values='modified_ms_area_pct',aggfunc='first',dropna=False).reindex(columns=list(results))
    fig=go.Figure(go.Heatmap(x=matrix.columns.tolist(),y=matrix.index.tolist(),z=matrix.values,colorscale='Viridis',hoverongaps=False))
    fig.update_layout(title='Modification comparison · MS Area fractions (%)')
    st.caption('Matched backbone and modification, same selected PTM pool; missing forms/references remain blank. No site occupancy or molar content is inferred.')
    plot(fig,'uv_mc_ptm_compare_'+scope)
    details(d,'Modification comparison · detailed table','uv_mc_ptm_comparison',downloads=True)
