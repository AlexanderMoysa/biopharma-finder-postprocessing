"""Selected-component UV mapping, independent of BF coverage/abundance.

RT assignment is evidence of coelution, not chemical identification or UV purity.
All areas are preserved; each positive-area MS component is assigned at most once.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import re
import numpy as np
import pandas as pd
from .rt_alignment import corrected_ms


@dataclass
class UVMapping:
    peaks: pd.DataFrame
    components: pd.DataFrame
    peptides: pd.DataFrame
    unassigned: pd.DataFrame


def short_label(identification):
    """Keep chain/range and suffixes (including SS, modifications and adducts)."""
    return re.sub(r'\s*=\s*[+-]?\d+(?:\.\d+)?[ma](?=\s|\[|\(|$)', '', str(identification)).strip()


def annotated_label(identification, modification=''):
    label=short_label(identification)
    mod=str(modification or '').strip()
    if mod.lower() not in ('','none','nan') and mod not in label:
        label+=f' ({mod})'
    return label


def map_uv_ms(ms, integration, delay, *, experiment, raw_file, confirmed=False,
              trace=None, exclusions=None):
    """Use only explicitly selected MS rows; preserve every integrated UV peak.

    Shared exact boundary belongs to the later interval; genuine overlapping
    interiors are ambiguous. Interval overlap is diagnostic, not assignment.
    No positive-area evidence = no observed peptide, even if BF has a zero-area ID.
    """
    if delay is None or not math.isfinite(float(delay)):
        raise ValueError('A finite applied delay is required')
    if not ms.empty and (not ms.experiment.eq(experiment).all() or not ms.raw_file.eq(raw_file).all()):
        raise ValueError('MS components must belong to exactly the selected experiment / RAW')
    if ms.component_no.duplicated().any():
        raise ValueError('Duplicate MS component numbers in one RAW')
    p=integration.data.copy().sort_values(['rt_start_min','peak_no']).reset_index(drop=True)
    if p.peak_no.duplicated().any(): raise ValueError('Duplicate UV peak numbers')
    valid=(np.isfinite(p[['rt_min','rt_start_min','rt_stop_min']]).all(axis=1)&
           p.rt_start_min.le(p.rt_min)&p.rt_min.le(p.rt_stop_min)&p.rt_start_min.lt(p.rt_stop_min))
    p['uv_window_valid']=valid
    p.insert(0,'experiment',experiment); p.insert(1,'raw_file',raw_file)
    p['uv_sample_name']=integration.sample_name; p['uv_integration_file']=integration.source_file
    p['uv_trace_file']=trace.source_file if trace else ''
    p['uv_channel']=integration.channel; p['uv_wavelength_nm']=integration.wavelength_nm
    p['uv_integration_source_id']=integration.source_id; p['uv_trace_source_id']=trace.source_id if trace else ''
    for key in ('vial number','run time (min)','injection volume','instrument method','processing method','bandwidth','dilution factor','injection type'):
        p['uv_'+re.sub(r'[^a-z0-9]+','_',key).strip('_')]=integration.metadata.get(key,'')
    p['uv_injection_number']=trace.metadata.get('injection information',{}).get('Number','') if trace else ''
    p['applied_delay_min']=float(delay); p['alignment_confirmed']=bool(confirmed)
    exclusions=exclusions or {}
    p['included']=~p.peak_no.isin(exclusions)
    p['exclusion_reason']=p.peak_no.map(exclusions).fillna('')
    areas=pd.to_numeric(p.area_mau_min,errors='coerce')
    valid_area=areas.notna()&np.isfinite(areas)&areas.ge(0)
    p['uv_area_valid']=valid_area
    denom=areas[p.included&valid_area].sum()
    p['recalculated_uv_area_pct']=np.where(p.included&valid_area&(denom>0),100*areas/denom if denom>0 else np.nan,np.nan)
    d=corrected_ms(ms.reset_index(drop=True),float(delay))
    for c in ('corrected_rt_start_min','corrected_rt_stop_min'):
        if c not in d: d[c]=np.nan
    assigned=[]; statuses=[]; candidates=[]; overlaps=[]; fractions=[]
    starts=p.rt_start_min.to_numpy(); stops=p.rt_stop_min.to_numpy(); nos=p.peak_no.to_numpy(); good=valid.to_numpy()
    for r in d.itertuples(index=False):
        t=r.corrected_rt_min; a=r.ms_area
        hits=np.flatnonzero(good&(starts<=t)&(t<=stops)) if pd.notna(t) and np.isfinite(t) else np.array([],dtype=int)
        # Only resolve exact shared endpoints, not intervals with genuine overlap.
        if len(hits)>1 and np.any(starts[hits]==t) and np.all((starts[hits]==t)|(stops[hits]==t)):
            hits=hits[starts[hits]==t]
        candidates.append('; '.join(str(nos[i]) for i in hits))
        s,e=r.corrected_rt_start_min,r.corrected_rt_stop_min
        width=e-s
        ov=np.maximum(0,np.minimum(stops,e)-np.maximum(starts,s)) if pd.notna(width) and np.isfinite(width) and width>0 else np.zeros(len(p))
        overlaps.append('; '.join(str(nos[i]) for i in np.flatnonzero(good&(ov>0))))
        if pd.isna(a) or not np.isfinite(a) or a<=0: status='No positive MS area'
        elif pd.isna(t) or not np.isfinite(t): status='Missing MS RT'
        elif len(hits)>1: status='Ambiguous overlapping UV windows'
        elif len(hits)==0: status='Outside integrated UV peaks'
        else: status='Assigned'
        statuses.append(status); assigned.append(int(nos[hits[0]]) if status=='Assigned' else pd.NA)
        fractions.append(float(ov[hits[0]]/width*100) if status=='Assigned' and pd.notna(width) and np.isfinite(width) and width>0 else np.nan)
    d['uv_peak_no']=pd.array(assigned,dtype='Int64'); d['assignment_status']=statuses
    d['candidate_uv_peaks']=candidates; d['overlapping_uv_peaks']=overlaps; d['ms_window_overlap_pct']=fractions
    d['applied_delay_min']=float(delay); d['alignment_confirmed']=bool(confirmed)
    d['uv_integration_file']=integration.source_file; d['uv_trace_file']=trace.source_file if trace else ''
    idmask=d.identified.fillna(False)&d.identification.fillna('').astype(str).str.strip().ne('')
    d['selected_identified']=idmask
    a=d.loc[d.assignment_status.eq('Assigned')].copy()
    u=d.loc[~d.assignment_status.eq('Assigned')].copy()
    # Full UV values repeated for convenient component-level export.
    uvfields=['peak_no','peak_name','rt_min','rt_start_min','rt_stop_min','area_mau_min','height_mau','relative_area_pct','peak_width_min','recalculated_uv_area_pct','included','exclusion_reason']
    uvlookup=p[uvfields].rename(columns={c:'uv_'+c for c in uvfields})
    a=a.merge(uvlookup,on='uv_peak_no',how='left',validate='many_to_one')
    a['uv_rt_residual_sec']=(a.corrected_rt_min-a.uv_rt_min)*60
    a['relative_ms_area_within_uv_pct']=100*a.ms_area/a.groupby('uv_peak_no').ms_area.transform('sum')
    summaries=[]; peptide_rows=[]
    for r in p.itertuples(index=False):
        sub=a.loc[a.uv_peak_no.eq(r.peak_no)]; ids=sub.loc[sub.selected_identified]
        total=float(sub.ms_area.sum()); id_area=float(ids.ms_area.sum())
        group=ids.groupby('identification',sort=True).ms_area.sum().sort_values(ascending=False,kind='stable')
        main=str(group.index[0]) if len(group) else ''
        tie=len(group)>1 and math.isclose(group.iloc[0],group.iloc[1],rel_tol=1e-12,abs_tol=0)
        main_row=ids.loc[ids.identification.eq(main)].sort_values('ms_area',ascending=False).iloc[0] if main else None
        state=('Identified association' if id_area>total/2 else 'Minor identified association') if main else ('Only selected unidentified MS' if len(sub) else 'No selected MS signal')
        if not r.uv_window_valid: state='Invalid UV window'
        summaries.append(dict(peak_no=r.peak_no,association_status=state,main_ms_peptide=main,main_peptide_tie=bool(tie),
            main_ms_label=annotated_label(main,main_row.get('modification','')) if main else '',all_identified_peptides='; '.join(map(str,group.index)),
            all_peptide_labels='; '.join(annotated_label(f,ids.loc[ids.identification.eq(f),'modification'].iloc[0] if 'modification' in ids else '') for f in group.index),
            main_peptide_sequence=main_row.get('peptide_sequence','') if main else '',main_peptide_modification=main_row.get('modification','') if main else '',
            main_peptide_confidence_pct=main_row.get('confidence_pct',np.nan) if main else np.nan,
            identified_peptide_count=len(group),identified_ms_components=len(ids),unidentified_ms_components=len(sub)-len(ids),
            total_selected_ms_area=total,identified_ms_area=id_area,unidentified_ms_area=total-id_area,
            main_peptide_ms_area=float(group.iloc[0]) if main else 0.,main_peptide_ms_area_pct=100*group.iloc[0]/total if main and total>0 else np.nan,
            identified_ms_area_pct=100*id_area/total if total>0 else np.nan,
            main_original_ms_rt_min=main_row.rt_min if main else np.nan,main_corrected_ms_rt_min=main_row.corrected_rt_min if main else np.nan))
        for feature,area in group.items():
            g=ids.loc[ids.identification.eq(feature)].sort_values('ms_area',ascending=False); top=g.iloc[0]
            peptide_rows.append(dict(experiment=experiment,raw_file=raw_file,uv_peak_no=r.peak_no,uv_rt_min=r.rt_min,
                identification=feature,peptide_label=annotated_label(feature,top.get('modification','')),peptide_sequence=top.get('peptide_sequence',''),
                modification=top.get('modification',''),site=top.get('site',''),positions=top.get('positions',''),protein=top.get('protein',''),
                component_count=len(g),ms_area=float(area),relative_ms_area_within_uv_pct=100*area/total,
                original_ms_rt_min=top.rt_min,corrected_ms_rt_min=top.corrected_rt_min,confidence_pct=top.get('confidence_pct',np.nan)))
    p=p.merge(pd.DataFrame(summaries),on='peak_no',validate='one_to_one')
    peptide_cols=['experiment','raw_file','uv_peak_no','uv_rt_min','identification','peptide_label','peptide_sequence','modification','site','positions','protein','component_count','ms_area','relative_ms_area_within_uv_pct','original_ms_rt_min','corrected_ms_rt_min','confidence_pct']
    return UVMapping(p,a,pd.DataFrame(peptide_rows,columns=peptide_cols),u)


def association_statistics(peaks):
    """Counts and area; excluded peaks separate, never claim UV purity."""
    p=peaks.copy(); p['category']=np.where(p.included,p.association_status,'Excluded UV peak')
    p['area_for_statistics']=pd.to_numeric(p.area_mau_min,errors='coerce').where(lambda a:np.isfinite(a)&a.ge(0))
    s=p.groupby('category',sort=False).agg(peak_count=('peak_no','size'),uv_area_mau_min=('area_for_statistics','sum')).reset_index()
    n=len(p); total=p.area_for_statistics.sum(); included=p.loc[p.included,'area_for_statistics'].sum()
    s['peak_count_pct']=100*s.peak_count/n if n else np.nan
    s['original_uv_area_pct_from_sum']=100*s.uv_area_mau_min/total if total>0 else np.nan
    s['included_uv_area_pct']=np.where(s.category.ne('Excluded UV peak'),100*s.uv_area_mau_min/included if included>0 else np.nan,np.nan)
    return s


def compare_uv_peaks_legacy(reference, targets, rt_tolerance=.3):
    """Conservative reference-based, one-to-one peptide-supported matching.

    Exact full BF ID, unique dominant identification in each run, same set of
    selected coeluting IDs, RT tolerance. No RT-only matches. Ambiguous/missing
    targets are retained separately; no numeric delta for an unconfirmed match.
    Caller must restrict comparison to same preparation and detector wavelength.
    """
    if not math.isfinite(rt_tolerance) or rt_tolerance<0: raise ValueError('Invalid RT tolerance')
    rp=reference.peaks; long=[]; wide=[]; unmatched=[]
    def ids(mapping,no):
        cols=['identification','peptide_sequence','modification','site','positions','protein']
        return frozenset(mapping.peptides.loc[mapping.peptides.uv_peak_no.eq(no),cols].fillna('').astype(str).itertuples(index=False,name=None))
    for r in rp.itertuples(index=False):
        row={'reference_experiment':r.experiment,'reference_raw_file':r.raw_file,'reference_uv_peak_no':r.peak_no,
             'reference_uv_rt_min':r.rt_min,'reference_main_ms_peptide':r.main_ms_peptide,'reference_all_identified_peptides':r.all_identified_peptides,
             'reference_included':r.included,'reference_uv_area_mau_min':r.area_mau_min,'reference_uv_area_pct':r.relative_area_pct,
             'reference_recalculated_uv_area_pct':r.recalculated_uv_area_pct,
             'reference_uv_peak_name':r.peak_name,'reference_uv_start_min':r.rt_start_min,'reference_uv_stop_min':r.rt_stop_min,
             'reference_uv_height_mau':r.height_mau,'reference_uv_width_min':r.peak_width_min,
             'reference_main_peptide_ms_area_pct':r.main_peptide_ms_area_pct,'reference_total_selected_ms_area':r.total_selected_ms_area,
             'reference_association_status':r.association_status,'reference_applied_delay_min':r.applied_delay_min,'reference_alignment_confirmed':r.alignment_confirmed}
        wide.append(row)
    for target_name,target in targets.items():
        tp=target.peaks; used=set()
        for i,r in enumerate(rp.itertuples(index=False)):
            feature=r.main_ms_peptide; matches=tp.loc[tp.main_ms_peptide.eq(feature)] if feature else tp.iloc[:0]
            status='Matched'; t=None
            if not r.included: status='Reference excluded'
            elif not feature: status='No reference MS identification'
            elif r.main_peptide_tie or rp.main_ms_peptide.eq(feature).sum()!=1: status='Ambiguous reference peptide'
            elif len(matches)==0: status='No matching dominant MS identification'
            elif len(matches)!=1: status='Ambiguous target peptide'
            else:
                t=next(matches.itertuples(index=False))
                if not t.included: status='Target excluded'
                elif not r.uv_area_valid or not t.uv_area_valid: status='Invalid UV area'
                elif t.main_peptide_tie: status='Ambiguous target peptide'
                elif r.association_status=='Minor identified association' or t.association_status=='Minor identified association': status='Review minor MS identification'
                elif abs(t.rt_min-r.rt_min)>rt_tolerance: status='Review RT difference'
                elif ids(reference,r.peak_no)!=ids(target,t.peak_no): status='Review coeluting identifications'
                elif not r.alignment_confirmed or not t.alignment_confirmed: status='Provisional alignment'
            rec={'reference_raw_file':r.raw_file,'reference_experiment':r.experiment,'reference_uv_peak_no':r.peak_no,'reference_uv_rt_min':r.rt_min,
                 'reference_main_ms_peptide':feature,'reference_uv_area_mau_min':r.area_mau_min,'reference_recalculated_uv_area_pct':r.recalculated_uv_area_pct,
                 'target_run':target_name,'status':status,'candidate_target_peak_numbers':'; '.join(str(x) for x in matches.peak_no),
                 'target_uv_peak_no':t.peak_no if t else pd.NA,'target_uv_rt_min':t.rt_min if t else np.nan,
                 'target_main_ms_peptide':t.main_ms_peptide if t else '', 'target_uv_area_mau_min':t.area_mau_min if t else np.nan,
                 'target_uv_area_pct':t.relative_area_pct if t else np.nan,'target_recalculated_uv_area_pct':t.recalculated_uv_area_pct if t else np.nan,
                 'target_uv_peak_name':t.peak_name if t else '', 'target_uv_start_min':t.rt_start_min if t else np.nan,'target_uv_stop_min':t.rt_stop_min if t else np.nan,
                 'target_uv_height_mau':t.height_mau if t else np.nan,'target_uv_width_min':t.peak_width_min if t else np.nan,
                 'target_all_identified_peptides':t.all_identified_peptides if t else '', 'target_main_peptide_ms_area_pct':t.main_peptide_ms_area_pct if t else np.nan,
                 'target_total_selected_ms_area':t.total_selected_ms_area if t else np.nan,'target_association_status':t.association_status if t else '',
                 'target_applied_delay_min':t.applied_delay_min if t else np.nan,'target_alignment_confirmed':t.alignment_confirmed if t else None,
                 'delta_rt_min':t.rt_min-r.rt_min if t else np.nan,'delta_uv_area_pct_points':t.recalculated_uv_area_pct-r.recalculated_uv_area_pct if status=='Matched' else np.nan,
                 'uv_area_ratio':t.area_mau_min/r.area_mau_min if status=='Matched' and r.area_mau_min>0 else np.nan}
            if status=='Matched': used.add(t.peak_no)
            long.append(rec)
            for k in (k for k in rec if k.startswith('target_') and k!='target_run' or k in ('status','candidate_target_peak_numbers','delta_rt_min','delta_uv_area_pct_points','uv_area_ratio')):
                wide[i][f'{k} | {target_name}']=rec[k]
        unmatched.append(tp.loc[~tp.peak_no.isin(used)].assign(comparison_run=target_name))
    return pd.DataFrame(wide),pd.DataFrame(long),pd.concat(unmatched,ignore_index=True) if unmatched else rp.iloc[:0].copy()


# UV-first comparison; mapping and Main peptide above remain unchanged.
from .uv_comparison import compare_uv_peaks
