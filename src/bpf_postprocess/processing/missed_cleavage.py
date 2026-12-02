"""Selected-only digestion statistics; UV attribution is a dominant-ID proxy.
No imputation of unknown cleavage counts or calibrated molar abundance.
"""
from dataclasses import dataclass
import re
import numpy as np
import pandas as pd

UNKNOWN='Unknown MC'; MIXED='Mixed / uncertain'; NOID='No selected ID'; INVALID='Invalid UV window / area'; EXCLUDED='Excluded UV peak'; ARTIFACT='Analytical artifact'
ARTIFACT_RE=r'gasphase|\(na\+\)|\(ca2\+\)|\(fe[23]\+\)|\(al3\+\)|\[\d+x\]|\(rearranged\)|(?:^|,)\s*(?:na\+|ca2\+|fe[23]\+|al3\+|\d+x|rearranged)\s*(?:,|$)'

def percent(n,d): return 100*n/d if d>0 else np.nan

def mc_category(n): return f'{int(n)} MC' if pd.notna(n) else UNKNOWN

def category_key(c):
    m=re.fullmatch(r'(\d+) MC',str(c)); return (0,int(m[1])) if m else (1,str(c))

def is_mc(c): return bool(re.fullmatch(r'[1-9]\d* MC',str(c)))

def _col(d,k,default=np.nan): return d[k] if k in d else pd.Series(default,index=d.index)

@dataclass
class CleavageResult:
    peaks: pd.DataFrame
    components: pd.DataFrame
    peptides: pd.DataFrame
    uv_stats: pd.DataFrame
    ms_stats: pd.DataFrame
    summary: dict


def missed_cleavage(mapping, threshold=50., gap=.035):
    if not np.isfinite(threshold) or not 0<=threshold<=100: raise ValueError('Dominance threshold must be 0–100%')
    if not np.isfinite(gap) or gap<=0: raise ValueError('Peptide RT grouping gap must be positive')
    d=pd.concat([mapping.components,mapping.unassigned],ignore_index=True)
    if d.duplicated(['experiment','raw_file','component_no']).any(): raise ValueError('Duplicate MS components')
    area=pd.to_numeric(d.ms_area,errors='coerce'); d=d.loc[np.isfinite(area)&area.gt(0)].copy()
    d['ms_area']=area.loc[d.index].astype(float)
    ident=_col(d,'selected_identified',False).fillna(False).astype(bool)&d.identification.fillna('').astype(str).str.strip().ne('')
    mc=pd.to_numeric(_col(d,'missed_cleavages'),errors='coerce'); mc=mc.where(np.isfinite(mc)&mc.ge(0)&mc.mod(1).eq(0))
    d['mc_count']=mc.where(ident)
    mod=_col(d,'modification','').fillna('').astype(str)
    art=d.identification.fillna('').astype(str).str.contains(ARTIFACT_RE,case=False,regex=True)|mod.str.contains(ARTIFACT_RE,case=False,regex=True)
    d['mc_eligible']=ident&~art
    d['mc_category']=d.mc_count.map(mc_category); d.loc[~ident,'mc_category']=NOID; d.loc[ident&art,'mc_category']=ARTIFACT
    # Distinct exact BF identifications + RT clusters, not charge-state counts.
    # Missing RT stays separate; never silently merge independent observations.
    e=d.loc[d.mc_eligible].copy(); e['_rt']=pd.to_numeric(e.rt_min,errors='coerce');e['_rt']=e._rt.where(np.isfinite(e._rt))
    # Full annotation identity prevents conflating positional/modification variants.
    fields=['identification','peptide_sequence','modification','site']
    for col in fields:e[col]=_col(e,col,'').fillna('').astype(str)
    e=e.sort_values(fields+['_rt','component_no'],kind='stable')
    new=e[fields].ne(e[fields].shift()).any(axis=1)|e._rt.diff().gt(gap)|e._rt.isna()|e._rt.shift().isna()
    e['_group']=new.cumsum()
    e['missed_cleavages_origin']=_col(e,'missed_cleavages_origin','unavailable').fillna('unavailable').astype(str)
    e['mono_mass_da']=_col(e,'mono_mass_da')
    g=e.groupby('_group',sort=False)
    pep=g.agg(ms_area=('ms_area','sum'),component_count=('component_no','size'),known_count=('mc_count','count'),unique_mc=('mc_count','nunique'),mc_count=('mc_count','first'))
    top=e.sort_values(['ms_area','component_no'],ascending=[False,True],kind='stable').drop_duplicates('_group').set_index('_group')
    pep=pep.join(top[fields+['rt_min','mono_mass_da']])
    origins=e[['_group','missed_cleavages_origin']].drop_duplicates().sort_values('missed_cleavages_origin').groupby('_group').missed_cleavages_origin.agg('; '.join)
    pep=pep.join(origins)
    pep['mc_count']=pep.mc_count.where(pep.unique_mc.eq(1)&pep.known_count.eq(pep.component_count))
    pep['category']=pep.mc_count.map(mc_category);pep.loc[pep.unique_mc.gt(1),'category']=MIXED
    pep=pep.drop(columns=['known_count','unique_mc']).rename_axis('mc_feature_group').reset_index()
    d['mc_feature_group']=e['_group'].reindex(d.index).astype('Int64')
    d['mc_feature_category']=d.mc_feature_group.map(pep.set_index('mc_feature_group').category).fillna(d.mc_category)
    p=mapping.peaks.copy(); lookup={k:g for k,g in d.loc[d.assignment_status.eq('Assigned')].groupby('uv_peak_no')}
    categories=[]; counts=[]; minor=[]; reasons=[]
    for r in p.itertuples(index=False):
        g=lookup.get(r.peak_no,d.iloc[:0]); main=g.loc[g.identification.eq(r.main_ms_peptide)&g.mc_eligible]; vals=main.mc_count.dropna().unique()
        count=np.nan; cat=UNKNOWN; reason='Main peptide MC unavailable or excluded artifact'
        if not r.included: cat=EXCLUDED; reason='UV excluded'
        elif not r.uv_window_valid or not r.uv_area_valid:cat=INVALID; reason='Invalid UV integration'
        elif not r.main_ms_peptide:cat=NOID; reason='No selected identification'
        elif r.main_peptide_tie or not np.isfinite(r.main_peptide_ms_area_pct) or r.main_peptide_ms_area_pct<threshold:cat=MIXED;reason='Dominance threshold or tie'
        elif len(vals)>1:cat=MIXED;reason='Conflicting MC counts for main ID'
        elif len(vals)==1 and len(main) and main.mc_count.notna().all():count=float(vals[0]);cat=mc_category(count);reason='Dominant selected BF identification'
        categories.append(cat);counts.append(count);reasons.append(reason)
        minor.append(float(g.loc[g.mc_eligible&g.mc_count.gt(0),'ms_area'].sum()))
    p['mc_category']=categories;p['main_peptide_missed_cleavages']=counts;p['mc_classification_reason']=reasons;p['mc_associated_ms_area']=minor
    p['mc_associated_ms_area_pct']=100*p.mc_associated_ms_area/p.total_selected_ms_area.where(p.total_selected_ms_area.gt(0))
    incl=p.loc[p.included]; uvdenom=incl.loc[incl.uv_area_valid,'area_mau_min'].sum(); total_area=d.ms_area.sum()
    known=pep.loc[pep.mc_count.notna()]; known_area=known.ms_area.sum()
    cats=sorted(set(incl.mc_category)|set(pep.category)|{'0 MC'},key=category_key)
    uvrows=[];msrows=[]
    for c in cats:
        u=incl.loc[incl.mc_category.eq(c)]; a=u.loc[u.uv_area_valid,'area_mau_min'].sum(); m=pep.loc[pep.category.eq(c)]; ma=m.ms_area.sum()
        uvrows.append(dict(category=c,peak_count=len(u),count_pct=percent(len(u),len(incl)),uv_area_mau_min=a,uv_area_pct=percent(a,uvdenom)))
        msrows.append(dict(category=c,peptide_count=len(m),count_pct=percent(len(m),len(pep)),ms_area=ma,ms_area_pct=percent(ma,pep.ms_area.sum()),classified_ms_area_pct=percent(ma,known_area) if c=='0 MC' or is_mc(c) else np.nan,classified_count_pct=percent(len(m),len(known)) if c=='0 MC' or is_mc(c) else np.nan))
    uv=pd.DataFrame(uvrows);ms=pd.DataFrame(msrows)
    up=uv.loc[uv.category.map(is_mc)];mp=ms.loc[ms.category.map(is_mc)]
    summary=dict(included_uv_peaks=len(incl),mc_uv_peaks=int(up.peak_count.sum()),mc_uv_count_pct=percent(up.peak_count.sum(),len(incl)),mc_uv_area_pct=percent(up.uv_area_mau_min.sum(),uvdenom),classified_uv_area_pct=percent(uv.loc[uv.category.map(lambda c:c=='0 MC' or is_mc(c)),'uv_area_mau_min'].sum(),uvdenom),
        eligible_ms_peptides=len(pep),classified_ms_peptides=len(known),mc_ms_peptides=int(mp.peptide_count.sum()),mc_ms_count_pct=percent(mp.peptide_count.sum(),len(known)),mc_ms_area_pct=percent(mp.ms_area.sum(),known_area),mc_ms_area_all_eligible_pct=percent(mp.ms_area.sum(),pep.ms_area.sum()),classified_ms_area_pct=percent(known_area,total_area),eligible_ms_area_pct=percent(pep.ms_area.sum(),total_area),artifact_ms_area_pct=percent(d.loc[d.mc_category.eq(ARTIFACT),'ms_area'].sum(),total_area),noid_ms_area_pct=percent(d.loc[d.mc_category.eq(NOID),'ms_area'].sum(),total_area),dominance_threshold_pct=threshold,peptide_group_gap_min=gap)
    return CleavageResult(p,d,pep,uv,ms,summary)


def compare_cleavage(results, metadata):
    """Independent per-run profiles, followed by equal-weight Sample ID summaries."""
    summary=pd.DataFrame([{'run':run,**m.summary} for run,m in results.items()]); ref=summary.iloc[0]
    for metric in ('mc_uv_area_pct','mc_ms_area_pct','mc_uv_count_pct','mc_ms_count_pct'):
        summary['delta_'+metric+'_pp']=summary[metric]-ref[metric]
    summary=summary.merge(metadata,on='run',how='left',validate='one_to_one')
    dist=pd.concat([t.assign(run=run,level=level) for run,m in results.items() for level,t in [('UV',m.uv_stats),('MS',m.ms_stats)]],ignore_index=True)
    summary['sample']=summary['sample'].fillna('').replace('',np.nan).fillna(summary.run);summary['sample_group']=summary.sample_group.fillna('').replace('','Ungrouped')
    def agg(d,keys,metrics):
        records=[]
        for k,g in d.groupby(keys,dropna=False,sort=False):
            for m in metrics:
                x=g[m].dropna();mean=x.mean();sd=x.std();records.append(dict(zip(keys,k if isinstance(k,tuple) else (k,)),metric=m,n=len(x),mean=mean,sd=sd,rsd_pct=100*sd/mean if mean>0 else np.nan,minimum=x.min(),maximum=x.max()))
        return pd.DataFrame(records)
    metrics=['mc_uv_area_pct','mc_ms_area_pct','mc_uv_count_pct','mc_ms_count_pct']
    samples=agg(summary,['sample_group','sample'],metrics)
    groups=agg(samples.pivot(index=['sample_group','sample'],columns='metric',values='mean').reset_index(),['sample_group'],metrics)
    return summary,dist,samples,groups
