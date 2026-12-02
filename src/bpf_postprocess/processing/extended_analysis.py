"""Descriptive diagnostics from existing selected BF/UV observations only."""
import re
import numpy as np
import pandas as pd
from .coverage import parse_peptide_regions
from .missed_cleavage import percent, NOID, ARTIFACT
from .relative_modifications import modification_fractions


def cleavage_sites(mc, chains, specificity):
    """Simple C-terminal cleavage only. A species contributes once per site.
    Multi-region complexes containing both states are separately audited.
    """
    cols=['site','missed_ms_area','cleaved_ms_area','mixed_ms_area','informative_peptide_count','missed_signal_index_pct']
    if not isinstance(specificity,str) or not re.fullmatch('[A-Z]+',specificity) or not chains or not all(c.verified for c in chains):return pd.DataFrame(columns=cols)
    cmap={c.number:c.sequence for c in chains}; sites={(i,j):[0.,0.,0.,0] for i,s in cmap.items() for j,a in enumerate(s[:-1],1) if a in specificity}
    for r in mc.peptides.itertuples(index=False):
        regions=parse_peptide_regions(r.identification);seqs=str(r.peptide_sequence).split('/')
        if not regions or len(regions)!=len(seqs) or pd.isna(r.mc_count):continue
        states={}; valid=True; nmiss=0
        for (i,start,end,aa,zz),seq in zip(regions,seqs):
            s=cmap.get(i,'');sub=s[start-1:end]
            if not sub or sub!=seq or sub[0]!=aa or sub[-1]!=zz or end>len(s):valid=False;break
            for j in range(start,end):
                if (i,j) in sites:states.setdefault((i,j),set()).add('missed');nmiss+=1
            for j in (start-1,end):
                if (i,j) in sites:states.setdefault((i,j),set()).add('cleaved')
        if not valid or nmiss!=r.mc_count:continue
        for k,v in states.items():
            a=sites[k];a[2 if len(v)>1 else 0 if 'missed' in v else 1]+=r.ms_area;a[3]+=1
    return pd.DataFrame([dict(site=f'{i}:{cmap[i][j-1]}{j}',missed_ms_area=a[0],cleaved_ms_area=a[1],mixed_ms_area=a[2],informative_peptide_count=a[3],missed_signal_index_pct=percent(a[0],a[0]+a[1])) for (i,j),a in sites.items()],columns=cols)


def digestion_quality(mc, chains, specificity):
    d=mc.peptides.copy();d['length']=d.peptide_sequence.fillna('').astype(str).str.replace('/','',regex=False).str.len();d.loc[d.length.eq(0),'length']=np.nan
    nonspecific=d.identification.str.contains('nonspecific',case=False,regex=False)|d.modification.fillna('').str.contains('nonspecific',case=False,regex=False)
    d['specificity_category']=np.where(nonspecific,'BF flagged nonspecific','Not flagged nonspecific')
    s=d.groupby('specificity_category',as_index=False).agg(peptide_count=('identification','size'),ms_area=('ms_area','sum'))
    s['ms_area_pct']=100*s.ms_area/d.ms_area.sum() if d.ms_area.sum()>0 else np.nan
    p=mc.peaks.loc[mc.peaks.included].copy();p['specificity_category']='Unclassified'
    # Specificity and MC are independent attributes. A missing MC count is
    # not grounds for dropping an otherwise eligible explicit BF flag.
    a=mc.components.loc[mc.components.mc_eligible&mc.components.assignment_status.eq('Assigned'),['uv_peak_no','identification']].drop_duplicates()
    eligible_pairs=set(a.itertuples(index=False,name=None))
    known=p.uv_window_valid&p.uv_area_valid&~p.main_peptide_tie&p.main_peptide_ms_area_pct.ge(mc.summary['dominance_threshold_pct'])&pd.Series([(r.peak_no,r.main_ms_peptide) in eligible_pairs for r in p.itertuples()],index=p.index,dtype=bool)
    flag=p.main_ms_peptide.str.contains('nonspecific',case=False,regex=False)|p.main_peptide_modification.str.contains('nonspecific',case=False,regex=False)
    p.loc[known,'specificity_category']='Not flagged nonspecific';p.loc[known&flag,'specificity_category']='BF flagged nonspecific'
    uv=p.groupby('specificity_category',as_index=False).agg(peak_count=('peak_no','size'),uv_area_pct=('recalculated_uv_area_pct',lambda v:v.sum(min_count=1)))
    return {'Nonspecific_MS':s,'Nonspecific_UV':uv,'Cleavage_Sites':cleavage_sites(mc,chains,specificity),'Peptide_Length_Mass':d}


def uv_quality(mc):
    p=mc.peaks.loc[mc.peaks.included].copy();total=mc.components.ms_area.sum()
    p['main_peptide_ms_area_pct']=p.main_peptide_ms_area_pct.fillna(0).where(p.total_selected_ms_area.gt(0));p['other_identified_pct']=(p.identified_ms_area_pct-p.main_peptide_ms_area_pct).clip(lower=0);p['unidentified_pct']=100-p.identified_ms_area_pct
    p['selected_ms_area_pct']=100*p.total_selected_ms_area/total if total>0 else np.nan
    p['rt_residual_sec']=(p.main_corrected_ms_rt_min-p.rt_min)*60
    good=p.uv_window_valid&p.main_peptide_ms_area_pct.ge(mc.summary['dominance_threshold_pct'])&~p.main_peptide_tie&p.alignment_confirmed
    p['rt_residual_sec']=p.rt_residual_sec.where(good)
    return {'UV_MS_Composition':p}


def ms_quality(mc):
    d=mc.components.copy()
    for col in ['mono_mass_da','delta_ppm','confidence_pct','charge','corrected_rt_min']:
        d[col]=pd.to_numeric(d[col],errors='coerce') if col in d else np.nan
        d[col]=d[col].where(np.isfinite(d[col]))
    d['delta_ppm_origin']=d['delta_ppm_origin'].fillna('unavailable') if 'delta_ppm_origin' in d else 'unavailable'
    err=d.loc[d.mc_eligible&d.delta_ppm.notna()].groupby('delta_ppm_origin').delta_ppm.agg(['count','mean','std','median',lambda x:x.abs().max()]).reset_index().rename(columns={'<lambda_0>':'max_absolute_ppm','std':'sd'})
    return {'MS_Features':d,'Mass_Error_Summary':err}


def modification_quality(mc):
    return {'Site_Specific_PTM_Proxy':modification_fractions(mc.components.loc[mc.components.mc_eligible])}


def compare_modifications(results):
    tables=[]
    for run,m in results.items():
        d=modification_quality(m)['Site_Specific_PTM_Proxy']
        if len(d):tables.append(d.assign(run=run))
    return pd.concat(tables,ignore_index=True) if tables else pd.DataFrame()
