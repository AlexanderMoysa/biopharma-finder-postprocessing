"""Selected-only MS association audit, independent of alignment landmark filtering."""
from __future__ import annotations
import math
import numpy as np
import pandas as pd

INCLUDED = 'Associated with included UV peaks'
EXCLUDED = 'Associated only with excluded UV peaks'
UNASSIGNED = 'Unassigned / no UV association'
AMBIGUOUS = 'Ambiguous overlapping UV windows'
MISSING = 'Missing MS RT'
MIXED = 'Mixed group association'
CATEGORIES = (INCLUDED, EXCLUDED, UNASSIGNED, AMBIGUOUS, MISSING, MIXED)


def ms_association(mapping, gap=.035):
    """Return component audit, RT group audit, and both summaries for one RAW.

    Positive finite areas only. Group adjacent finite RTs with the same gap rule
    as alignment, but without alignment confidence or minimum-area thresholds.
    Membership comes from existing component assignments, never a new match.
    Mixed groups remain a separate category; missing RTs cannot form groups.
    """
    if not math.isfinite(gap) or gap <= 0:
        raise ValueError('MS grouping gap must be positive and finite')
    d = pd.concat([mapping.components, mapping.unassigned], ignore_index=True)
    if d.duplicated(['experiment','raw_file','component_no']).any():
        raise ValueError('Duplicate MS component in association audit')
    if len(d[['experiment','raw_file']].drop_duplicates()) > 1:
        raise ValueError('MS association expects one RAW at a time')
    area = pd.to_numeric(d.ms_area, errors='coerce')
    d = d.loc[np.isfinite(area)&area.gt(0)].copy()
    d['ms_area'] = area.loc[d.index].astype(float)
    d['category'] = UNASSIGNED
    d.loc[d.assignment_status.eq('Ambiguous overlapping UV windows'),'category'] = AMBIGUOUS
    d.loc[d.assignment_status.eq('Missing MS RT'),'category'] = MISSING
    included = mapping.peaks.loc[mapping.peaks.included,'peak_no']
    assigned = d.assignment_status.eq('Assigned')
    d.loc[assigned & d.uv_peak_no.isin(included),'category'] = INCLUDED
    d.loc[assigned & ~d.uv_peak_no.isin(included),'category'] = EXCLUDED
    d['ms_group_id'] = pd.Series(pd.NA,index=d.index,dtype='Int64')
    finite = d.loc[np.isfinite(pd.to_numeric(d.rt_min,errors='coerce'))].sort_values(['rt_min','component_no'])
    ids = finite.rt_min.diff().gt(gap).cumsum()+1
    d.loc[finite.index,'ms_group_id'] = ids.astype('Int64')
    rows=[]
    for key,g in d.dropna(subset=['ms_group_id']).groupby('ms_group_id'):
        apex=g.loc[g.ms_area.idxmax()]
        cats=g.category.unique()
        rows.append(dict(ms_group_id=int(key), experiment=apex.experiment,raw_file=apex.raw_file,
                         original_ms_rt_min=apex.rt_min,corrected_ms_rt_min=apex.corrected_rt_min,
                         component_count=len(g),ms_area=g.ms_area.sum(),
                         category=cats[0] if len(cats)==1 else MIXED,
                         included_associated_ms_area=g.loc[g.category.eq(INCLUDED),'ms_area'].sum(),
                         component_numbers='; '.join(map(str,g.component_no)),group_gap_min=gap))
    groups=pd.DataFrame(rows,columns=['ms_group_id','experiment','raw_file','original_ms_rt_min','corrected_ms_rt_min','component_count','ms_area','category','included_associated_ms_area','component_numbers','group_gap_min'])
    return d,groups,_summary(d,'component_count'),_summary(groups,'group_count')


def _summary(d,count_name):
    total=d.ms_area.sum()
    rows=[]
    for cat in CATEGORIES:
        g=d.loc[d.category.eq(cat)]
        area=float(g.ms_area.sum())
        rows.append(dict(category=cat,**{count_name:len(g)},count_pct=100*len(g)/len(d) if len(d) else np.nan,
                         ms_area=area,ms_area_pct=100*area/total if total>0 else np.nan))
    return pd.DataFrame(rows)
