"""UV-first, ordered one-to-one comparison and existing BF ID evidence.

No new MS identification, no raw spectra, no change to mapping or areas.
"""
from __future__ import annotations
import math
import numpy as np
import pandas as pd

MATCHED = 'Matched'
AMBIGUOUS = 'Ambiguous UV match'
REF_ONLY = 'Reference only'
TARGET_ONLY = 'Target only'


def _eligible(p):
    return p.loc[p.included & p.uv_window_valid & p.uv_area_valid & np.isfinite(p.rt_min)].sort_values(['rt_min','peak_no']).reset_index(drop=True)


def _identity(row):
    if row is None: return ('',)*3
    return tuple('' if pd.isna(row.get(k,'')) or str(row.get(k,'')).strip().lower() in ('','none','nan') else str(row.get(k,'')).strip() for k in ('main_ms_peptide','main_peptide_modification','main_peptide_sequence'))


def _ordered_match(r, t, tol, blocked=None):
    """Maximise number of pairs, then minimise total |delta RT|, then prefer same ID.

    Dynamic programming preserves elution order. Equal-cost ties deterministic.
    """
    n,m=len(r),len(t)
    rt_r=r.rt_min.to_numpy(); rt_t=t.rt_min.to_numpy()
    rids=[_identity(x) for x in r.to_dict('records')]; tids=[_identity(x) for x in t.to_dict('records')]
    scores=[[ (0,0.,0) for _ in range(m+1)] for _ in range(n+1)]
    prev=np.zeros((n+1,m+1),dtype=np.int8)
    for i in range(1,n+1):
        for j in range(1,m+1):
            best,action=scores[i-1][j],1
            if scores[i][j-1]>best: best,action=scores[i][j-1],2
            d=abs(rt_r[i-1]-rt_t[j-1])
            if d<=tol+1e-12 and (i-1,j-1)!=blocked:
                c,neg,ids=scores[i-1][j-1]
                score=(c+1,round(neg-d,12),ids+int(bool(rids[i-1][0]) and rids[i-1]==tids[j-1]))
                if score>=best: best,action=score,3
            scores[i][j]=best;prev[i,j]=action
    pairs=[];i,j=n,m
    while i and j:
        a=prev[i,j]
        if a==3: pairs.append((i-1,j-1));i-=1;j-=1
        elif a==1:i-=1
        else:j-=1
    return list(reversed(pairs)),scores[n][m]


def match_uv_ordered(reference, target, rt_tolerance=.06, manual=None, ambiguity_min=.005):
    """Manual pairs are anchors (may exceed RT tolerance), None forces unmatched.

    Flag a proposed automatic pair when a nearly equivalent ordered assignment
    can omit it. MS only resolves exact RT-cost ties; it cannot veto a UV pair.
    """
    if not math.isfinite(rt_tolerance) or rt_tolerance<0 or not math.isfinite(ambiguity_min) or ambiguity_min<0:
        raise ValueError('RT tolerances must be finite and nonnegative')
    r,t=_eligible(reference),_eligible(target)
    ri={int(v):i for i,v in enumerate(r.peak_no)};ti={int(v):i for i,v in enumerate(t.peak_no)}
    manual=manual or {}; anchors=[]; forced_missing=set()
    for rn,tn in manual.items():
        if int(rn) not in ri: raise ValueError(f'Manual reference peak {rn} is not eligible')
        if tn is None: forced_missing.add(ri[int(rn)]);continue
        if int(tn) not in ti: raise ValueError(f'Manual target peak {tn} is not eligible')
        anchors.append((ri[int(rn)],ti[int(tn)]))
    anchors.sort()
    if any(a[1]>=b[1] for a,b in zip(anchors,anchors[1:])): raise ValueError('Manual pairs must be unique and preserve elution order')
    pairs={int(r.peak_no.iloc[i]):(int(t.peak_no.iloc[j]),MATCHED,'Manual') for i,j in anchors}
    for (a,b),(c,d) in zip([(-1,-1)]+anchors,anchors+[(len(r),len(t))]):
        rs=r.iloc[a+1:c].drop(index=list(forced_missing.intersection(range(a+1,c))))
        ts=t.iloc[b+1:d]
        chosen,score=_ordered_match(rs,ts,rt_tolerance)
        for i,j in chosen:
            # Re-solve only when another candidate exists for either endpoint;
            # otherwise exclusion necessarily reduces the attainable cardinality.
            alternatives=(sum(abs(ts.rt_min-rs.rt_min.iloc[i])<=rt_tolerance+1e-12)>1 or sum(abs(rs.rt_min-ts.rt_min.iloc[j])<=rt_tolerance+1e-12)>1)
            ambiguous=False
            if alternatives:
                _,alt=_ordered_match(rs,ts,rt_tolerance,blocked=(i,j))
                ambiguous=(alt[0]==score[0] and score[1]-alt[1]<=ambiguity_min+1e-12 and (abs(score[1]-alt[1])>1e-10 or alt[2]>=score[2]))
            pairs[int(rs.peak_no.iloc[i])]=(int(ts.peak_no.iloc[j]),AMBIGUOUS if ambiguous else MATCHED,'Automatic RT')
    return pairs


def _main_status(r,t):
    if r is None or t is None:return 'No UV pair'
    a,b=_identity(r),_identity(t)
    if not a[0] and not b[0]:return 'Both unidentified'
    if not a[0] or not b[0]:return 'MS ID missing'
    if r.get('main_peptide_tie') or t.get('main_peptide_tie'):return 'Tied main peptide — review'
    if a!=b:return 'Different main peptide'
    if set(str(r.get('all_identified_peptides','')).split('; '))!=set(str(t.get('all_identified_peptides','')).split('; ')):
        return 'Same main peptide, different minor IDs'
    return 'Same main peptide'


def _ms_evidence(source, source_map, other_map, full_ms, tol, other_peak=None):
    """Search existing exact BF IDs in imported component records, not spectra.

    Match selected main peptide's full BF ID/modification/site to existing IDs.
    RT is the corrected MS RT of the most abundant source component, not UV apex.
    """
    out=dict(cross_sample_ms_status='Not applicable',cross_sample_ms_id='',cross_sample_ms_rt_min=np.nan,
             cross_sample_ms_rt_delta_min=np.nan,cross_sample_ms_area=np.nan,cross_sample_ms_component_count=0,
             cross_sample_ms_uv_location='',uv_integration_review='')
    if source is None or not source.get('main_ms_peptide') or source.get('main_peptide_tie'):
        out['cross_sample_ms_status']='No unique source main peptide';return out
    if other_map.peaks.empty:out['cross_sample_ms_status']='MS data unavailable';return out
    if not source.get('alignment_confirmed') or not bool(other_map.peaks.alignment_confirmed.iloc[0]):
        out['cross_sample_ms_status']='Unconfirmed MS alignment';return out
    ident=source['main_ms_peptide'];rt=source.get('main_corrected_ms_rt_min',np.nan)
    if not np.isfinite(rt):out['cross_sample_ms_status']='Source MS RT unavailable';return out
    if full_ms is None:
        d=pd.concat([other_map.components,other_map.unassigned],ignore_index=True)
    else:
        exp,raw=other_map.peaks[['experiment','raw_file']].iloc[0]
        d=full_ms.loc[full_ms.experiment.eq(exp)&full_ms.raw_file.eq(raw)].copy()
        d['corrected_rt_min']=pd.to_numeric(d.rt_min,errors='coerce')-float(other_map.peaks.applied_delay_min.iloc[0])
    if d.empty:out['cross_sample_ms_status']='MS ID not found';return out
    # Retain exact modification annotation including disulfides and adducts.
    mask=d.identified.fillna(False)&d.identification.eq(ident)&pd.to_numeric(d.ms_area,errors='coerce').gt(0)&np.isfinite(pd.to_numeric(d.ms_area,errors='coerce'))
    source_rows=source_map.components.loc[source_map.components.uv_peak_no.eq(source['peak_no']) & source_map.components.identification.eq(ident)]
    if not source_rows.empty:
        top=source_rows.sort_values('ms_area',ascending=False).iloc[0]
        for col in ('modification','site','positions','protein','peptide_sequence'):
            if col in d and col in top.index:
                norm=lambda v: '' if pd.isna(v) or str(v).strip().lower() in ('','none','nan') else str(v).strip()
                actual=d[col].map(norm); expected=norm(top[col])
                if col=='modification': mask &= actual.eq(expected)
                elif expected: mask &= actual.eq('') | actual.eq(expected)
    d=d.loc[mask & (d.corrected_rt_min-rt).abs().le(tol+1e-12)].copy()
    if other_peak is not None:d=d.loc[d.corrected_rt_min.between(other_peak['rt_start_min'],other_peak['rt_stop_min'])]
    if d.empty:out['cross_sample_ms_status']='MS ID not found';return out
    top=d.sort_values(['ms_area','corrected_rt_min'],ascending=[False,True]).iloc[0]; found=float(top.corrected_rt_min)
    locations=[]
    for p in other_map.peaks.itertuples(index=False):
        if p.uv_window_valid and d.corrected_rt_min.between(p.rt_start_min,p.rt_stop_min).any():
            locations.append(f'{p.peak_no}'+(' (excluded)' if not p.included else ''))
    out.update(cross_sample_ms_status='Same BF ID found',cross_sample_ms_id=ident,cross_sample_ms_rt_min=found,
               cross_sample_ms_rt_delta_min=found-rt,cross_sample_ms_area=float(d.ms_area.sum()),cross_sample_ms_component_count=len(d),
               cross_sample_ms_uv_location='; '.join(locations) if locations else 'Outside integrated UV peaks',
               uv_integration_review=('Review UV integration / neighboring peak' if locations else 'Review potentially missed UV integration') if other_peak is None else 'Review MS selection / identification')
    return out


def _fields(p, prefix):
    cols={'experiment':'experiment','raw_file':'raw_file','peak_no':'uv_peak_no','rt_min':'uv_rt_min','main_ms_peptide':'main_ms_peptide',
          'all_identified_peptides':'all_identified_peptides','included':'included','area_mau_min':'uv_area_mau_min','relative_area_pct':'uv_area_pct',
          'recalculated_uv_area_pct':'recalculated_uv_area_pct','peak_name':'uv_peak_name','rt_start_min':'uv_start_min','rt_stop_min':'uv_stop_min',
          'height_mau':'uv_height_mau','peak_width_min':'uv_width_min','main_peptide_ms_area_pct':'main_peptide_ms_area_pct',
          'total_selected_ms_area':'total_selected_ms_area','association_status':'association_status','applied_delay_min':'applied_delay_min','alignment_confirmed':'alignment_confirmed',
          'main_ms_label':'main_ms_label','main_peptide_sequence':'main_peptide_sequence','main_peptide_modification':'main_peptide_modification',
          'main_peptide_confidence_pct':'main_peptide_confidence_pct','main_peptide_ms_area':'main_peptide_ms_area','identified_ms_area_pct':'identified_ms_area_pct'}
    return {prefix+'_'+v:(p.get(k,np.nan) if p is not None else np.nan) for k,v in cols.items()}


def _dominant(mapping,peak,prefix):
    out={prefix+'_'+k:np.nan for k in ('dominant_ms_component_no','dominant_ms_id','dominant_ms_area','dominant_ms_area_pct','dominant_ms_id_type','dominant_ms_rt_min','main_peptide_id_type')}
    if peak is None:return out
    d=mapping.components.loc[mapping.components.uv_peak_no.eq(peak['peak_no'])]
    if d.empty:return out
    top=d.sort_values('ms_area',ascending=False).iloc[0]
    main=d.loc[d.identification.eq(peak.get('main_ms_peptide','')) & d.identified.fillna(False)]
    out.update({prefix+'_dominant_ms_component_no':top.component_no,prefix+'_dominant_ms_id':top.identification if top.identified else 'NoID',prefix+'_dominant_ms_area':top.ms_area,
                prefix+'_dominant_ms_area_pct':top.relative_ms_area_within_uv_pct,prefix+'_dominant_ms_id_type':top.get('id_type','Unavailable'),prefix+'_dominant_ms_rt_min':top.corrected_rt_min,
                prefix+'_main_peptide_id_type':'; '.join(sorted(set(main.get('id_type',pd.Series(dtype=str)).dropna().astype(str))))})
    return out


def compare_uv_peaks(reference, targets, rt_tolerance=.06, *, ms_rt_tolerance=.06, full_ms=None, manual=None, ambiguity_min=.005):
    """Return wide reference table, long audit (including target-only), target-only table."""
    if not math.isfinite(ms_rt_tolerance) or ms_rt_tolerance<0:raise ValueError('Invalid MS RT tolerance')
    rp=reference.peaks; refs=rp.to_dict('records'); wide={int(r['peak_no']):_fields(r,'reference')|_dominant(reference,r,'reference') for r in refs}; long=[];unmatched=[]
    for name,target in targets.items():
        tp=target.peaks; by={int(t['peak_no']):t for t in tp.to_dict('records')}; used=set()
        overrides=(manual or {}).get(name,{})
        pairs=match_uv_ordered(rp,tp,rt_tolerance,overrides,ambiguity_min)
        def record(r,t,status,method,candidates):
            rec=_fields(r,'reference')|_fields(t,'target')|_dominant(reference,r,'reference')|_dominant(target,t,'target')
            rec.update(target_run=name,status=status,uv_matching_status=status,matching_method=method,candidate_target_peak_numbers=candidates,ms_comparison_status=_main_status(r,t))
            rec['delta_rt_min']=t['rt_min']-r['rt_min'] if r is not None and t is not None else np.nan
            a,b=rec['reference_recalculated_uv_area_pct'],rec['target_recalculated_uv_area_pct']; ra,ta=rec['reference_uv_area_mau_min'],rec['target_uv_area_mau_min']
            ok=status==MATCHED and np.isfinite(a) and np.isfinite(b)
            rec.update(delta_uv_area_pct_points=b-a if ok else np.nan,relative_uv_area_change_pct=100*(b-a)/a if ok and a>0 else np.nan,
                       relative_uv_area_ratio=b/a if ok and a>0 else np.nan,uv_area_ratio=ta/ra if ok and ra>0 else np.nan,
                       delta_original_uv_area_pct_points=rec['target_uv_area_pct']-rec['reference_uv_area_pct'] if ok else np.nan)
            evidence=_ms_evidence(None,reference,target,full_ms,ms_rt_tolerance);evidence['cross_sample_ms_status']='Not applicable';direction=''
            if status==REF_ONLY or (status==MATCHED and r.get('main_ms_peptide') and not t.get('main_ms_peptide')):
                evidence=_ms_evidence(r,reference,target,full_ms,ms_rt_tolerance,t);direction='Reference → Test'
            elif status==TARGET_ONLY or (status==MATCHED and t.get('main_ms_peptide') and not r.get('main_ms_peptide')):
                evidence=_ms_evidence(t,target,reference,full_ms,ms_rt_tolerance,r);direction='Test → Reference'
            rec.update(evidence,cross_sample_ms_direction=direction)
            long.append(rec);return rec
        for r in refs:
            rn=int(r['peak_no']); candidates=tp.loc[(tp.rt_min-r['rt_min']).abs().le(rt_tolerance+1e-12)]
            cand='; '.join(map(str,candidates.peak_no));t=None;method=''
            if not r['included']: status='Reference excluded'
            elif not r['uv_window_valid'] or not r['uv_area_valid'] or not np.isfinite(r['rt_min']):status='Invalid reference UV peak'
            elif rn in pairs:
                tn,status,method=pairs[rn];t=by[tn];used.add(tn)
            elif rn in overrides and overrides[rn] is None:status=REF_ONLY;method='Manual unmatched'
            elif any(int(x) in {v[0] for v in pairs.values() if v[1]==AMBIGUOUS} for x in candidates.peak_no):status=AMBIGUOUS
            elif not candidates.empty and not candidates.included.any():status='Target excluded — review'
            elif not candidates.empty and not (candidates.uv_window_valid & candidates.uv_area_valid & candidates.included).any():status='Invalid target candidate — review'
            else:status=REF_ONLY
            rec=record(r,t,status,method,cand)
            for k,v in rec.items():
                if not k.startswith('reference_') and k!='target_run':wide[rn][f'{k} | {name}']=v
        for tn,t in by.items():
            if tn in used:continue
            if not t['included']:status='Target excluded'
            elif not t['uv_window_valid'] or not t['uv_area_valid'] or not np.isfinite(t['rt_min']):status='Invalid target UV peak'
            elif any(s==AMBIGUOUS and abs(by[n]['rt_min']-t['rt_min'])<=rt_tolerance for n,s,_ in pairs.values()):status='Ambiguous target — review'
            elif not rp.loc[(rp.rt_min-t['rt_min']).abs().le(rt_tolerance)&~rp.included].empty and rp.loc[(rp.rt_min-t['rt_min']).abs().le(rt_tolerance)&rp.included].empty:status='Reference excluded — review'
            else:status=TARGET_ONLY
            rec=record(None,t,status,'','');unmatched.append(rec)
    extra=pd.DataFrame(unmatched,columns=list(long[0]) if long else [])
    if 'target_run' in extra:extra['comparison_run']=extra.target_run
    return pd.DataFrame(wide.values()),pd.DataFrame(long),extra


def comparison_statistics(long):
    """Descriptive metrics; unmatched bins count toward TVD only, not measured areas.

    Suppress full-profile similarity when unresolved ambiguity/exclusion counterpart
    or invalid data prevent a defensible assignment of the complete included profile.
    """
    rows=[]; msrows=[]
    for name,d in long.groupby('target_run',sort=False):
        paired=d.loc[d.status.eq(MATCHED)]
        matched=paired.loc[paired.delta_uv_area_pct_points.notna()]
        ref=d.loc[d.reference_included.eq(True)&d.reference_uv_peak_no.notna()]; tar=d.loc[d.target_included.eq(True)&d.target_uv_peak_no.notna()]
        x=matched.reference_recalculated_uv_area_pct.to_numpy(float);y=matched.target_recalculated_uv_area_pct.to_numpy(float);delta=y-x
        good=d.status.isin([MATCHED,REF_ONLY,TARGET_ONLY,'Reference excluded','Target excluded']).all()
        all_a=ref.reference_recalculated_uv_area_pct;all_b=tar.target_recalculated_uv_area_pct
        tvd=np.nan
        if good and all_a.notna().all() and all_b.notna().all() and np.isclose(all_a.sum(),100) and np.isclose(all_b.sum(),100):
            tvd=.5*(np.abs(delta).sum()+d.loc[d.status.eq(REF_ONLY),'reference_recalculated_uv_area_pct'].sum()+d.loc[d.status.eq(TARGET_ONLY),'target_recalculated_uv_area_pct'].sum())
        same=paired.ms_comparison_status.str.startswith('Same')
        review=d.uv_integration_review.str.startswith('Review')&d.status.isin([REF_ONLY,TARGET_ONLY])
        rows.append(dict(target_run=name,reference_peak_count=len(ref),target_peak_count=len(tar),matched_peak_count=len(paired),quantitative_pair_count=len(matched),matched_reference_peak_pct=100*len(paired)/len(ref) if len(ref) else np.nan,
                         matched_reference_uv_area_pct=paired.reference_recalculated_uv_area_pct.sum(min_count=1) if len(paired) else (0. if all_a.notna().any() else np.nan),matched_target_uv_area_pct=paired.target_recalculated_uv_area_pct.sum(min_count=1) if len(paired) else (0. if all_b.notna().any() else np.nan),reference_only_count=int(d.status.eq(REF_ONLY).sum()),target_only_count=int(d.status.eq(TARGET_ONLY).sum()),
                         reference_only_uv_area_pct=d.loc[d.status.eq(REF_ONLY),'reference_recalculated_uv_area_pct'].sum(),target_only_uv_area_pct=d.loc[d.status.eq(TARGET_ONLY),'target_recalculated_uv_area_pct'].sum(),
                         unresolved_count=int((~d.status.isin([MATCHED,REF_ONLY,TARGET_ONLY,'Reference excluded','Target excluded'])).sum()),
                         same_main_peptide_count=int(same.sum()),same_main_peptide_reference_uv_area_pct=paired.loc[same,'reference_recalculated_uv_area_pct'].sum(),potential_missed_uv_count=int(review.sum()),
                         unmatched_ms_id_found_count=int((d.status.isin([REF_ONLY,TARGET_ONLY])&d.cross_sample_ms_status.eq('Same BF ID found')).sum()),
                         unmatched_ms_id_not_found_count=int((d.status.isin([REF_ONLY,TARGET_ONLY])&d.cross_sample_ms_status.eq('MS ID not found')).sum()),
                         unmatched_ms_evidence_unavailable_count=int((d.status.isin([REF_ONLY,TARGET_ONLY])&~d.cross_sample_ms_status.isin(['Same BF ID found','MS ID not found'])).sum()),
                         ms_id_outside_uv_count=int((review&d.cross_sample_ms_uv_location.eq('Outside integrated UV peaks')).sum()),
                         pearson_r=np.corrcoef(x,y)[0,1] if len(x)>1 and np.std(x)>0 and np.std(y)>0 else np.nan,
                         cosine_similarity=float(x@y/(np.linalg.norm(x)*np.linalg.norm(y))) if np.linalg.norm(x)*np.linalg.norm(y)>0 else np.nan,
                         mean_absolute_difference_pp=np.mean(abs(delta)) if len(delta) else np.nan,max_absolute_difference_pp=np.max(abs(delta)) if len(delta) else np.nan,
                         rmse_pp=np.sqrt(np.mean(delta**2)) if len(delta) else np.nan,mean_absolute_rt_difference_min=matched.delta_rt_min.abs().mean(),tvd_pp=tvd,uv_profile_similarity_pct=100-tvd if np.isfinite(tvd) else np.nan))
        for status,g in paired.groupby('ms_comparison_status',sort=False):
            msrows.append(dict(target_run=name,ms_comparison_status=status,peak_count=len(g),peak_count_pct=100*len(g)/len(paired),reference_uv_area_pct=g.reference_recalculated_uv_area_pct.sum(),target_uv_area_pct=g.target_recalculated_uv_area_pct.sum()))
    return pd.DataFrame(rows),pd.DataFrame(msrows)


def replicate_statistics(long, run_metadata, reference_metadata=None):
    """Summarize target injections within Sample ID, then sample means within Group.

    Sample IDs are user-defined experimental units, not inferred production lots.
    Missing peak values remain missing. SD is undefined at n=1.
    """
    d=long.loc[long.status.eq(MATCHED),['target_run','reference_uv_peak_no','target_recalculated_uv_area_pct','target_uv_rt_min']].merge(run_metadata,on='target_run',how='left',validate='many_to_one')
    if reference_metadata is not None:
        ref=long.loc[long.reference_included.eq(True)&long.reference_uv_peak_no.notna()&~long.status.eq('Invalid reference UV peak'),['reference_uv_peak_no','reference_recalculated_uv_area_pct','reference_uv_rt_min']].drop_duplicates('reference_uv_peak_no').rename(columns={'reference_recalculated_uv_area_pct':'target_recalculated_uv_area_pct','reference_uv_rt_min':'target_uv_rt_min'})
        d=pd.concat([d,ref.assign(**reference_metadata)],ignore_index=True)
    if d.empty:return pd.DataFrame(),pd.DataFrame()
    d['sample']=d['sample'].fillna(d.target_run).replace('',np.nan).fillna(d.target_run);d['sample_group']=d.sample_group.fillna('').replace('','Ungrouped')
    def aggregate(frame,keys,area,rt):
        s=frame.groupby(keys,dropna=False).agg(n=(area,'count'),mean_uv_area_pct=(area,'mean'),sd_uv_area_pp=(area,'std'),min_uv_area_pct=(area,'min'),max_uv_area_pct=(area,'max'),mean_rt_min=(rt,'mean'),sd_rt_min=(rt,'std')).reset_index()
        s['rsd_pct']=100*s.sd_uv_area_pp/s.mean_uv_area_pct.where(s.mean_uv_area_pct.ne(0));return s
    bysample=aggregate(d,['reference_uv_peak_no','sample_group','sample'],'target_recalculated_uv_area_pct','target_uv_rt_min').rename(columns={'n':'n_injections'})
    bygroup=aggregate(bysample,['reference_uv_peak_no','sample_group'],'mean_uv_area_pct','mean_rt_min').rename(columns={'n':'n_samples'})
    return bysample,bygroup
