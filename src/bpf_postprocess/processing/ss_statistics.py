"""Conservative non-native SS diagnostics from existing BF identifications.

Categories refer to the user-confirmed expected map, not MS/MS validation or
proof of a preparation artifact. Areas are signal fractions, not mol fractions.
"""
import numpy as np
import pandas as pd

NATIVE='Unique native-compatible'
AMBIG='Native-compatible / ambiguous'
NON_NATIVE='Non-native required / unique'
NON_NATIVE_AMBIG='Non-native required / ambiguous'
INTER='Repeated peptide / intermolecular unresolved'
UNKNOWN='Unresolved SS'
NO_SS='No SS annotation'
NO_ID='No selected ID'
MIXED='Mixed / uncertain'
INVALID='Invalid UV window / area'
EXCLUDED='Excluded UV peak'
REQUIRED=(NON_NATIVE,NON_NATIVE_AMBIG)
SS_CATEGORIES=(NATIVE,AMBIG,NON_NATIVE,NON_NATIVE_AMBIG,INTER,UNKNOWN)
COLORS={NATIVE:'#269678',AMBIG:'#86c8b7',NON_NATIVE:'#dc2626',NON_NATIVE_AMBIG:'#ea580c',INTER:'#8b5cf6',UNKNOWN:'#a0a5ae',NO_SS:'#4477aa',NO_ID:'#b4b4b4',MIXED:'#d99b48',INVALID:'#777777'}


def bond_text(b):
    return '–'.join(f'{a[0]}:C{a[1]}' for a in b)


def connectivity_category(c):
    if not c['complete'] or not c['solutions']: return UNKNOWN
    if c.get('nonnative_required'):return NON_NATIVE if c['solutions']==1 else NON_NATIVE_AMBIG
    if c['repeated']:return INTER
    if c['native_possible']:return NATIVE if c['solutions']==1 else AMBIG
    return UNKNOWN


def pct(a,b):return 100*a/b if b>0 else np.nan


def uv_classification(mapping, categories, threshold):
    if mapping is None or not mapping.peaks.alignment_confirmed.all():return pd.DataFrame(columns=['peak_no','category','included','recalculated_uv_area_pct'])
    groups={k:g for k,g in mapping.components.groupby('uv_peak_no')}
    rows=[]
    from .disulfide import ss_count
    for p in mapping.peaks.to_dict('records'):
        category=NO_ID; g=groups.get(p['peak_no']); main=p['main_ms_peptide']
        if not p['included']:category=EXCLUDED
        elif not p['uv_window_valid'] or not p['uv_area_valid']:category=INVALID
        elif main and g is not None:
            if p['main_peptide_tie'] or p['main_peptide_ms_area_pct']<threshold:category=MIXED
            else:
                ids=g.loc[g.selected_identified & g.identification.eq(main)]
                cats={categories.get(r['component_no'], UNKNOWN if ss_count(r)!=0 else NO_SS) for r in ids.to_dict('records')}
                category=next(iter(cats)) if len(cats)==1 else MIXED
        rows.append(dict(peak_no=p['peak_no'],rt_min=p['rt_min'],included=p['included'],recalculated_uv_area_pct=p['recalculated_uv_area_pct'],
                         main_ms_peptide=main,main_peptide_ms_area_pct=p['main_peptide_ms_area_pct'],category=category))
    return pd.DataFrame(rows)


def summarize(c, component_categories, bond_records, mapping, identified_total, threshold):
    total=float(c.nr_ms_area.sum()) if len(c) else 0.
    rows=[]
    for cat in SS_CATEGORIES:
        g=c.loc[c.nonnative_category.eq(cat)] if len(c) else c
        area=float(g.nr_ms_area.sum()) if len(g) else 0.
        rows.append(dict(category=cat,complex_count=len(g),complex_count_pct=pct(len(g),len(c)),ms_area=area,
                         ss_ms_area_pct=pct(area,total),identified_ms_area_pct=pct(area,identified_total)))
    summary=pd.DataFrame(rows)
    uv=uv_classification(mapping,component_categories,threshold)
    included=uv.loc[uv.included] if len(uv) else uv
    uv_rows=[]
    for cat in (*SS_CATEGORIES,NO_SS,NO_ID,MIXED,INVALID):
        g=included.loc[included.category.eq(cat)]
        a=g.recalculated_uv_area_pct.sum(min_count=1) if len(g) else (0. if len(included) and included.recalculated_uv_area_pct.notna().any() else np.nan)
        uv_rows.append(dict(category=cat,peak_count=len(g),peak_count_pct=pct(len(g),len(included)),uv_area_pct=a))
    uv_summary=pd.DataFrame(uv_rows)
    b=pd.DataFrame(bond_records,columns=['complex_no','bond','evidence','enumeration_complete','identification','nr_ms_rt_min','nr_ms_area'])
    b['ss_ms_area_pct']=b.nr_ms_area.map(lambda x:pct(x,total)); b['identified_ms_area_pct']=b.nr_ms_area.map(lambda x:pct(x,identified_total))
    req=summary.loc[summary.category.isin(REQUIRED)]
    area=req.ms_area.sum(); n=int(req.complex_count.sum())
    # No selected SS evidence is zero only when identified signal exists; no UV mapping is unavailable.
    uv_req=uv_summary.loc[uv_summary.category.isin(REQUIRED)]
    extra=[('Non-native required SS complexes',n),('Non-native required SS MS Area',area),
           ('Non-native required fraction of SS MS Area (%)',pct(area,total)),
           ('Non-native required fraction of identified MS Area (%)',pct(area,identified_total)),
           ('Non-native dominant UV peaks',int(uv_req.peak_count.sum()) if len(uv) else np.nan),
           ('Non-native dominant included UV Area (%)',uv_req.uv_area_pct.sum(min_count=1)),
           ('SS UV dominance threshold (%)',threshold)]
    return summary,uv,uv_summary,b,extra


def compare_bonds(bonds):
    """One signal contribution per complex and bond; across bonds NOT additive.

    Candidate-only evidence never promoted to required. Missing run/bond is
    absent from this long table, not a measured zero.
    """
    cols=['pair_experiment','bond','evidence','complex_count','ms_area','ss_ms_area_pct','identified_ms_area_pct']
    if bonds.empty:return pd.DataFrame(columns=cols)
    b=bonds.drop_duplicates(['pair_experiment','bond','complex_no','evidence'])
    return b.groupby(['pair_experiment','bond','evidence'],as_index=False).agg(complex_count=('complex_no','size'),ms_area=('nr_ms_area','sum'),ss_ms_area_pct=('ss_ms_area_pct',lambda a:a.sum(min_count=1)),identified_ms_area_pct=('identified_ms_area_pct',lambda a:a.sum(min_count=1)))
