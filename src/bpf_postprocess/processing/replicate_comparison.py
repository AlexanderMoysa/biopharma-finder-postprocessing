"""Hierarchical descriptive replicate comparison, using observed values only.

Each RAW is normalized before aggregation. Groups weight independent Sample IDs
equally; technical injections are averaged within a Sample ID first.
"""
from dataclasses import dataclass
import numpy as np
import pandas as pd


@dataclass
class ReplicateResult:
    statistics: pd.DataFrame
    units: pd.DataFrame
    observations: pd.DataFrame
    catalog: pd.DataFrame
    level: str


def ms_observations(frame):
    """Sum finite nonnegative areas by full BF ID; normalize by selected ID signal.

    NoID, negative and nonfinite areas are not counted. A reported zero is
    distinct from an absent ID, and a zero total makes relative area undefined.
    """
    d=frame.loc[frame.identified].copy()
    d['feature']=d.identification.fillna('').astype(str).str.strip()
    d['run']=d.experiment.astype(str)+' / '+d.raw_file.astype(str)
    d['value']=pd.to_numeric(d.ms_area,errors='coerce')
    d=d.loc[d.feature.ne('') & np.isfinite(d.value) & d.value.ge(0)]
    a=d.groupby(['run','feature'],as_index=False).value.sum()
    a['absolute_ms_area']=a.value
    a['total_selected_identified_ms_area']=a.groupby('run').value.transform('sum')
    a['relative_ms_area_pct']=100*a.value/a.total_selected_identified_ms_area.where(a.total_selected_identified_ms_area.gt(0))
    return a


def summarize_replicates(observations, catalog, level):
    """Inputs: unique (run, feature, value); catalog includes all intended RAWs.

    Missing or invalid values are not imputed. n is the number of contributing
    independent units at the chosen level. n_runs counts finite measurements,
    n_positive_runs counts strictly positive values (not a universal detection
    criterion). Counts of selected units/runs remain visible even for missing IDs.
    """
    if level not in ('Sample means','Group means'):raise ValueError('Unknown comparison level')
    m=catalog[['run','sample','sample_group','preparation']].copy().drop_duplicates()
    if m.run.duplicated().any():raise ValueError('Conflicting metadata for a selected RAW')
    if len(m) and (m.preparation.nunique(dropna=False)!=1 or m.preparation.iloc[0] not in ('Reduced','Non-reduced')):
        raise ValueError('Select one explicitly labelled preparation (Reduced or Non-reduced).')
    for c in ('sample','sample_group'):m[c]=m[c].fillna('').astype(str).str.strip()
    m['sample']=m['sample'].where(m['sample'].ne(''),m.run)
    if level=='Group means':m=m.loc[m.sample_group.ne('')].copy()
    # Use distinct sample identities even if the same Sample ID is reused in another group.
    m['sample_unit']=m.groupby(['sample_group','sample'],sort=True).ngroup()
    sample_labels=m[['sample_unit','sample_group','sample']].drop_duplicates().copy()
    sample_labels['sample_label']=sample_labels['sample']
    dup=sample_labels['sample'].duplicated(keep=False)
    sample_labels.loc[dup,'sample_label']=sample_labels.loc[dup].apply(lambda r:f"{r['sample']} [{r.sample_group or 'Ungrouped'}]",axis=1)
    # A user label can itself contain a group suffix; ensure labels are unique.
    if sample_labels.sample_label.duplicated().any():sample_labels['sample_label']=sample_labels.apply(lambda r:f"{r.sample_label} (unit {r.sample_unit+1})",axis=1)
    m=m.merge(sample_labels[['sample_unit','sample_label']],on='sample_unit',validate='many_to_one')
    m['entity']=m.sample_group if level=='Group means' else m.sample_label
    m['unit']=m.sample_label if level=='Group means' else m.run
    if observations.duplicated(['run','feature']).any():raise ValueError('Duplicate feature measurement in a RAW')
    o=observations.merge(m,on='run',how='inner',validate='many_to_one')
    o['value']=pd.to_numeric(o.value,errors='coerce').replace([np.inf,-np.inf],np.nan)
    valid=o.loc[o.value.notna()].copy()
    valid['positive']=valid.value.gt(0).astype(int)
    u=valid.groupby(['entity','feature','unit'],as_index=False).agg(value=('value','mean'),n_runs=('value','count'),n_positive_runs=('positive','sum'))
    s=u.groupby(['entity','feature'],as_index=False).agg(n=('value','count'),mean=('value','mean'),sd=('value','std'),minimum=('value','min'),maximum=('value','max'),n_runs=('n_runs','sum'),n_positive_runs=('n_positive_runs','sum'))
    expected=m.groupby('entity',as_index=False).agg(n_expected=('unit','nunique'),n_expected_runs=('run','nunique'))
    # Materialize missing entities per observed feature without inventing measured zero.
    keys=pd.MultiIndex.from_product([expected.entity,sorted(o.feature.dropna().unique())],names=['entity','feature']).to_frame(index=False)
    s=keys.merge(s,on=['entity','feature'],how='left').merge(expected,on='entity',how='left')
    for c in ('n','n_runs','n_positive_runs'):s[c]=s[c].fillna(0).astype(int)
    s['rsd_pct']=100*s.sd/s['mean'].abs().where(s['mean'].ne(0))
    s['observed_run_pct']=100*s.n_runs/s.n_expected_runs
    s['positive_run_pct']=100*s.n_positive_runs/s.n_expected_runs
    s['preparation']=m.preparation.iloc[0] if len(m) else ''
    return ReplicateResult(s,u,o,m,level)


def reference_matrix(result,reference):
    s=result.statistics
    if reference not in set(s.entity):raise ValueError('Reference group/sample not available')
    base=s.loc[s.entity.eq(reference)].set_index('feature')
    columns={}
    cols=['mean','sd','rsd_pct','n','n_expected','n_runs','n_expected_runs','n_positive_runs','observed_run_pct','positive_run_pct']
    for entity in [reference,*[x for x in result.catalog.entity.unique() if x!=reference]]:
        part=s.loc[s.entity.eq(entity)].set_index('feature').reindex(base.index)
        suffix=entity+(' [REFERENCE]' if entity==reference else '')
        for c in cols:columns[f'{c} | {suffix}']=part[c]
        if entity!=reference:
            columns[f'Delta mean | {entity}']=part['mean']-base['mean']
            columns[f'Fold | {entity}']=part['mean']/base['mean'].where(base['mean'].gt(0))
            columns[f'Change (%) | {entity}']=100*(columns[f'Fold | {entity}']-1)
    return pd.DataFrame(columns,index=base.index).reset_index()


def uv_observations(long, reference_run):
    from .uv_comparison import MATCHED
    d=long.loc[long.status.eq(MATCHED),['target_run','reference_uv_peak_no','target_recalculated_uv_area_pct','target_main_ms_label']].rename(columns={'target_run':'run','target_recalculated_uv_area_pct':'value','target_main_ms_label':'main_ms_label'})
    ref=long.loc[long.reference_included.eq(True)&long.reference_uv_peak_no.notna()&~long.status.eq('Invalid reference UV peak'),['reference_uv_peak_no','reference_recalculated_uv_area_pct','reference_main_ms_label']].drop_duplicates('reference_uv_peak_no').rename(columns={'reference_recalculated_uv_area_pct':'value','reference_main_ms_label':'main_ms_label'}).assign(run=reference_run)
    out=pd.concat([d,ref],ignore_index=True)
    info=long.loc[long.reference_uv_peak_no.notna(),['reference_uv_peak_no','reference_uv_rt_min','reference_main_ms_label']].drop_duplicates('reference_uv_peak_no').set_index('reference_uv_peak_no')
    def peak_label(no):
        r=info.loc[no];rt=f' · {r.reference_uv_rt_min:.3f} min' if pd.notna(r.reference_uv_rt_min) else ''
        label=f' · {r.reference_main_ms_label}' if pd.notna(r.reference_main_ms_label) and r.reference_main_ms_label else ''
        return f'UV peak {int(no)}'+rt+label
    out['feature']=out.reference_uv_peak_no.map(peak_label)
    out['reference_main_ms_label']=out.reference_uv_peak_no.map(info.reference_main_ms_label)
    out['reference_uv_rt_min']=out.reference_uv_peak_no.map(info.reference_uv_rt_min)
    return out[['run','feature','value','reference_uv_peak_no','reference_uv_rt_min','reference_main_ms_label','main_ms_label']]


def ss_observations(statistics, complexes, metric):
    if metric=='SS peptide relative MS Area (%)':
        if complexes.empty:return pd.DataFrame(columns=['run','feature','value'])
        return complexes.groupby(['pair_experiment','identification'],as_index=False).nr_ss_ms_area_pct.sum(min_count=1).rename(columns={'pair_experiment':'run','identification':'feature','nr_ss_ms_area_pct':'value'})
    selected=statistics.loc[statistics.metric.isin([
        'Non-native required fraction of SS MS Area (%)',
        'Non-native required fraction of identified MS Area (%)',
        'Non-native dominant included UV Area (%)'])]
    return selected[['pair_experiment','metric','value']].rename(columns={'pair_experiment':'run','metric':'feature'})
