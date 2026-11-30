"""Propose a constant MS-minus-UV offset, not peptide identifications.

MS component groups and UV apices are independent landmarks; the offset is
always provisional until reviewed. Original data are never modified.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.signal import find_peaks

@dataclass(frozen=True)
class AlignmentSettings:
    min_delay: float = -.5
    max_delay: float = .5
    search_step: float = .001
    group_gap: float = .035
    min_group_fraction: float = .005
    min_prominence: float = 3.
    tolerance: float = .015
    min_landmarks: int = 3
    min_confidence: float = 90.

@dataclass
class AlignmentResult:
    delay_min: float | None
    landmarks: pd.DataFrame
    ms_groups: pd.DataFrame
    uv_peaks: pd.DataFrame
    warnings: tuple[str, ...]
    status: str


def ms_groups(ms, cfg):
    m=ms.loc[ms.identified.eq(True) & ms.ms_area.gt(0) & ms.confidence_pct.ge(cfg.min_confidence)].copy()
    m=m.loc[np.isfinite(m.rt_min)&np.isfinite(m.ms_area)].sort_values('rt_min').reset_index(drop=True)
    columns=['ms_rt_min','ms_group_area','component_no','identification','component_count']
    if m.empty: return pd.DataFrame(columns=columns)
    m['group']=m.rt_min.diff().gt(cfg.group_gap).cumsum()
    rows=[]
    for _,g in m.groupby('group',sort=True):
        x=g.loc[g.ms_area.idxmax()]
        rows.append((x.rt_min,g.ms_area.sum(),x.component_no,x.identification,len(g)))
    out=pd.DataFrame(rows,columns=columns)
    return out.loc[out.ms_group_area.ge(out.ms_group_area.max()*cfg.min_group_fraction)].reset_index(drop=True)


def uv_peaks(trace, cfg, integration=None):
    if trace is None:
        if integration is None: return pd.DataFrame(columns=['uv_rt_min','uv_prominence_mau','uv_peak_no'])
        d=integration.data
        return pd.DataFrame({'uv_rt_min':d.rt_min,'uv_prominence_mau':np.nan,'uv_peak_no':d.peak_no}).drop_duplicates('uv_rt_min').reset_index(drop=True)
    d=trace.data; t=d.time_min.to_numpy(); y=d.signal_mau.to_numpy()
    if len(t)<3: return pd.DataFrame(columns=['uv_rt_min','uv_prominence_mau','uv_peak_no'])
    # Estimate point-to-point noise robustly; retain a configurable floor.
    dy=np.diff(y); noise=1.4826*np.median(np.abs(dy-np.median(dy)))/np.sqrt(2)
    idx,props=find_peaks(y,prominence=max(cfg.min_prominence,6*noise,1e-12),distance=max(1,int(round(.02/np.median(np.diff(t))))))
    peaks=pd.DataFrame({'uv_rt_min':t[idx],'uv_prominence_mau':props['prominences'],'uv_peak_no':np.nan})
    if integration is not None:
        # Label matching report apices; retain unintegrated peaks as potential landmarks.
        for p in integration.data.itertuples():
            if not peaks.empty:
                i=(peaks.uv_rt_min-p.rt_min).abs().idxmin()
                if abs(peaks.at[i,'uv_rt_min']-p.rt_min)<=.01: peaks.at[i,'uv_peak_no']=p.peak_no
    return peaks


def _pairs(delta, diff, tol):
    i,j=np.where(np.abs(diff-delta)<=tol)
    order=np.argsort(np.abs(diff[i,j]-delta),kind='stable'); used_i=set(); used_j=set(); pairs=[]
    for k in order:
        a,b=int(i[k]),int(j[k])
        if a not in used_i and b not in used_j:
            pairs.append((a,b)); used_i.add(a); used_j.add(b)
    return pairs


def _landmarks(groups, peaks, pairs, delta):
    rows=[]
    for i,j in pairs:
        r={**groups.iloc[i].to_dict(),**peaks.iloc[j].to_dict()}
        r['delay_min']=r['ms_rt_min']-r['uv_rt_min']; r['delay_sec']=60*r['delay_min']; r['residual_sec']=60*(r['delay_min']-delta)
        rows.append(r)
    return pd.DataFrame(rows,columns=[*groups.columns,*peaks.columns,'delay_min','delay_sec','residual_sec']).sort_values('uv_rt_min').reset_index(drop=True)


def estimate_delay(ms, trace=None, integration=None, cfg=AlignmentSettings()):
    if (not all(np.isfinite([cfg.min_delay,cfg.max_delay,cfg.search_step,cfg.group_gap,cfg.min_group_fraction,cfg.min_prominence,cfg.tolerance,cfg.min_confidence])) or cfg.max_delay<cfg.min_delay or cfg.search_step<=0 or cfg.tolerance<=0 or cfg.group_gap<=0 or not 0<=cfg.min_group_fraction<=1 or cfg.min_prominence<0 or cfg.min_landmarks<2 or (cfg.max_delay-cfg.min_delay)/cfg.search_step>20000):
        raise ValueError('Invalid alignment settings')
    g=ms_groups(ms,cfg); p=uv_peaks(trace,cfg,integration); warnings=[]
    def failure(reason):
        return AlignmentResult(None,_landmarks(g,p,[],0),g,p,(reason,), 'Insufficient evidence')
    if len(g)<cfg.min_landmarks or len(p)<cfg.min_landmarks: return failure('Too few independent UV or MS landmarks')
    if len(g)*len(p)>2_000_000: return failure("Too many landmark pairs; increase MS group area or UV prominence threshold")
    diff=g.ms_rt_min.to_numpy()[:,None]-p.uv_rt_min.to_numpy()[None,:]
    # Only offsets within the requested interval can contribute. Search a grid
    # plus endpoints, rank by count then median absolute deviation.
    relevant=diff[(diff>=cfg.min_delay-cfg.tolerance)&(diff<=cfg.max_delay+cfg.tolerance)]
    if not len(relevant): return failure('No UV/MS pairs in search interval')
    grid=np.arange(cfg.min_delay,cfg.max_delay+cfg.search_step*.5,cfg.search_step); grid=grid[grid<=cfg.max_delay]; grid=np.unique(np.r_[grid,cfg.max_delay])
    # Limit work to plausible grid values; pairs are one-to-one at each offset.
    scores=[]
    for delta in grid:
        pairs=_pairs(delta,diff,cfg.tolerance)
        if len(pairs)<cfg.min_landmarks: continue
        vals=np.array([diff[i,j] for i,j in pairs]); med=float(np.median(vals))
        if not cfg.min_delay<=med<=cfg.max_delay: continue
        pairs=_pairs(med,diff,cfg.tolerance)
        if len(pairs)<cfg.min_landmarks: continue
        vals=np.array([diff[i,j] for i,j in pairs]); med=float(np.median(vals))
        if not cfg.min_delay<=med<=cfg.max_delay: continue
        pairs=[(i,j) for i,j in pairs if abs(diff[i,j]-med)<=cfg.tolerance]
        if len(pairs)<cfg.min_landmarks: continue
        vals=np.array([diff[i,j] for i,j in pairs]); med=float(np.median(vals))
        if not cfg.min_delay<=med<=cfg.max_delay: continue
        err=float(np.median(np.abs(vals-med)))
        scores.append((len(pairs),err,med,pairs))
    if not scores: return failure('No consistent offset with enough one-to-one landmarks')
    scores.sort(key=lambda x:(-x[0],x[1],abs(x[2])))
    n,err,delta,pairs=scores[0]
    if any(s[0]>=n-1 and abs(s[2]-delta)>2*cfg.tolerance for s in scores[1:]): warnings.append('Competing offset found; inspect landmarks before use')
    if min(delta-cfg.min_delay,cfg.max_delay-delta)<=cfg.tolerance: warnings.append('Offset near search boundary')
    lm=_landmarks(g,p,pairs,delta)
    if lm.uv_rt_min.max()-lm.uv_rt_min.min()<1: warnings.append('Landmarks cover less than 1 min; check across the gradient')
    if trace is None: warnings.append('Integration RT only; raw UV trace unavailable')
    if trace is not None and trace.warnings: warnings.append('Raw UV import warnings; verify trace integrity')
    return AlignmentResult(delta,lm,g,p,tuple(warnings),'Needs verification')


def review_landmarks(result, applied_delay, tolerance=.015):
    """Include nearest UV candidate for each MS group, mark outliers/duplicates."""
    g,p=result.ms_groups,result.uv_peaks
    if g.empty or p.empty or applied_delay is None or not np.isfinite(applied_delay): return _landmarks(g,p,[],0)
    if len(g)*len(p)>2_000_000: return _landmarks(g,p,[],0)
    diff=g.ms_rt_min.to_numpy()[:,None]-p.uv_rt_min.to_numpy()[None,:]
    accepted=set(_pairs(applied_delay,diff,tolerance)); nearest=[(i,int(np.argmin(np.abs(diff[i]-applied_delay)))) for i in range(len(g))]
    pairs=sorted(accepted|set(nearest),key=lambda x:x[0]); d=_landmarks(g,p,pairs,applied_delay)
    keys={(float(g.iloc[i].ms_rt_min),float(p.iloc[j].uv_rt_min)) for i,j in accepted}
    d['in_tolerance_one_to_one']=[(a,b) in keys for a,b in zip(d.ms_rt_min,d.uv_rt_min)]
    return d


def corrected_ms(ms, delay_min):
    result=ms.copy()
    for col in ['rt_min','rt_start_min','rt_stop_min']:
        if col in result: result['corrected_'+col]=pd.to_numeric(result[col],errors='coerce')-delay_min
    return result
