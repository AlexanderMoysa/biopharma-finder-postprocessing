"""Conservative post-processing of existing BF SS IDs; no RAW/MSMS search.

Enumerate chemically possible pairings of cysteine *occurrences*, not merely
residue numbers (repeated peptides may belong to different protein molecules).
Connectivity means sequence-level inference, not experimental MS/MS localization.
"""
from __future__ import annotations
from dataclasses import dataclass
import re
import math
import numpy as np
import pandas as pd
from .coverage import ProteinChain, parse_peptide_regions, check_sequences
from ..importers.peptide_metrics import H

SS = re.compile(r'(?<!\w)(\d+)ss(?!\w)', re.I)


def cysteines(chains):
    return [(c.number, i) for c in chains for i, aa in enumerate(c.sequence, 1) if aa == 'C']


def bond_key(a, b):
    return tuple(sorted((tuple(a), tuple(b))))


def validate_expected(chains, bonds):
    chains=check_sequences(chains)
    if not chains or any('?' in c.sequence or not c.verified for c in chains):
        raise ValueError('Confirm complete protein sequences first.')
    valid=set(cysteines(chains)); used=set(); result=[]
    for a,b in bonds:
        a,b=tuple(a),tuple(b)
        if a==b or a not in valid or b not in valid or a in used or b in used:
            raise ValueError('Expected bonds must connect distinct, unused cysteines in the confirmed sequence.')
        used.update((a,b)); result.append(bond_key(a,b))
    if not result: raise ValueError('Define at least one expected bond.')
    return sorted(result)


def ss_count(row):
    # BF ID and Mod normally repeat the same count, not independent bonds.
    a={int(x) for x in SS.findall(str(row.get('identification','')))}
    b={int(x) for x in SS.findall(str(row.get('modification','')))}
    counts=a|b
    return next(iter(counts)) if len(counts)==1 else (-1 if counts else 0)


def regions_for(row, chains):
    feature=str(row.get('identification',''))
    # Accept both original BF mass-bearing IDs and exported short labels.
    region_text=re.split(r'[\[\(=]',feature,1)[0].strip()
    regions=parse_peptide_regions(region_text)
    cmap={c.number:c.sequence for c in chains}
    seqs=[]
    for idx,lo,hi,first,last in regions:
        seq=cmap.get(idx,'')[lo-1:hi]
        if len(seq)!=hi-lo+1 or seq[0]!=first or seq[-1]!=last: return [],[]
        seqs.append(seq)
    given=str(row.get('peptide_sequence','') or '').strip().upper()
    if given not in ('','NAN','NONE') and given!='/'.join(seqs): return [],[]
    return regions,seqs


def possible_pairings(regions, seqs, n, limit=5000):
    """Return occurrence-level solutions, and whether enumeration completed.

    All peptide occurrences of an SS complex must be connected by its bonds.
    Each occurrence may contain unpaired Cys. Bound explored nodes as well as
    solutions, and never infer uniqueness from an incomplete search.
    """
    nodes=[(i,r[0],r[1]+j) for i,(r,s) in enumerate(zip(regions,seqs)) for j,a in enumerate(s) if a=='C']
    if n<1 or 2*n>len(nodes) or n<len(regions)-1: return [],True
    if len(nodes)>24: return [],False
    found=[]; visited=0; complete=True
    def connected(pairs):
        seen={0}
        while True:
            nxt=seen|{b[0] for a,b in pairs if a[0] in seen}|{a[0] for a,b in pairs if b[0] in seen}
            if nxt==seen: return len(seen)==len(regions)
            seen=nxt
    def visit(left, pairs, remaining):
        nonlocal visited,complete
        visited+=1
        if visited>limit*20 or len(found)>=limit:
            complete=False; return
        if remaining==0:
            if connected(pairs): found.append(tuple(pairs))
            return
        if len(left)<2*remaining or not complete: return
        a,*tail=left
        for i,b in enumerate(tail):
            visit(tail[:i]+tail[i+1:],pairs+[(a,b)],remaining-1)
            if not complete:return
        if len(left)>2*remaining: visit(tail,pairs,remaining)
    visit(nodes,[],n)
    return found,complete


def describe_pair(a,b):
    return f'{a[1]}:C{a[2]}–{b[1]}:C{b[2]}'


def classify(regions, seqs, n, expected):
    solutions,complete=possible_pairings(regions,seqs,n)
    expected=set(expected)
    # Repeated residue positions imply more than one molecular copy. Do not
    # classify as native monomer, even if projected numbers look native.
    positions=[(r[0],j) for r in regions for j in range(r[1],r[2]+1)]
    repeated=len(set(positions))!=len(positions)
    projected=[{bond_key(a[1:],b[1:]) for a,b in p} for p in solutions]
    native=[p for p in projected if p<=expected and not repeated]
    possible=set.union(*projected) if projected else set()
    forced=set.intersection(*projected) if projected and complete and not repeated else set()
    if not complete: status='Unresolved — enumeration limit'
    elif not solutions: status='Insufficient evidence — incompatible SS annotation'
    elif repeated: status='Possible intermolecular complex'
    elif native and len(solutions)==1: status='Unique native-compatible connectivity'
    elif native: status='Native-compatible — ambiguous connectivity'
    elif len(solutions)==1: status='Unique non-native connectivity'
    else: status='Non-native required — ambiguous connectivity'
    # Project occurrence-level bonds only for the new non-native evidence fields.
    # Do NOT credit repeated molecular copies to expected monomer coverage.
    unexpected=[p-expected for p in projected]
    required=bool(complete and unexpected and all(unexpected))
    possible_non_native=set.union(*unexpected) if unexpected else set()
    forced_non_native=set.intersection(*unexpected) if complete and unexpected else set()
    return dict(status=status,solutions=len(solutions),complete=complete,possible=possible,forced=forced,
                nonnative_required=required,non_native_possible=possible_non_native,
                non_native_forced=forced_non_native,
                native_possible=bool(native) if complete else False,
                candidate_patterns='; '.join(' + '.join(describe_pair(a,b) for a,b in p) for p in solutions[:30]),
                repeated=repeated)


def _rows(frame):
    area=pd.to_numeric(frame.ms_area,errors='coerce')
    out=frame.loc[frame.identified.fillna(False)&frame.identification.fillna('').astype(str).str.strip().ne('')&np.isfinite(area)&area.gt(0)].copy().reset_index(drop=True)
    out['ms_area']=pd.to_numeric(out.ms_area,errors='coerce')
    out['rt_min']=pd.to_numeric(out.rt_min,errors='coerce')
    return out


def _plain(row):
    mod=str(row.get('modification','')).strip()
    labels=[x.strip() for x in mod.split(',')] + re.findall(r'\[([^\]]*)\]|\(([^()]*)\)',str(row.get('identification','')))
    labels=[(''.join(x) if isinstance(x,tuple) else x).strip() for x in labels]
    return all(x.casefold() in ('','none','nan','nonspecific') or SS.fullmatch(x) for x in labels)


def _uv_lookup(mapping):
    if mapping is None:return {},{}
    p={int(r.peak_no):r._asdict() for r in mapping.peaks.itertuples(index=False)}
    return {r.component_no:int(r.uv_peak_no) for r in mapping.components.itertuples(index=False) if pd.notna(r.uv_peak_no)},p


def _uv_info(group, lookup, peaks):
    nos=sorted({lookup[i] for i in group.component_no if i in lookup})
    included=[n for n in nos if peaks[n]['included']]
    return dict(uv_peak_numbers=', '.join(map(str,nos)),uv_rt_min=', '.join(f"{peaks[n]['rt_min']:.4f}" for n in nos),
                uv_area_pct=sum(peaks[n]['recalculated_uv_area_pct'] for n in included) if included else np.nan,
                uv_original_area_pct=sum(peaks[n]['relative_area_pct'] for n in included) if included else np.nan,
                uv_area_mau_min=sum(peaks[n]['area_mau_min'] for n in included) if included else np.nan,
                uv_status='No confirmed UV mapping' if not peaks else ('Associated UV peak' if included else ('Excluded UV peak' if nos else 'No integrated UV peak association')))


@dataclass
class DisulfideResult:
    complexes: pd.DataFrame
    constituents: pd.DataFrame
    coverage: pd.DataFrame
    statistics: pd.DataFrame
    residual: pd.DataFrame
    connectivity_summary: pd.DataFrame
    uv_connectivity: pd.DataFrame
    uv_connectivity_summary: pd.DataFrame
    nonnative_bonds: pd.DataFrame


def analyze_pair(nr, reduced, chains, bonds, *, nr_uv=None, reduced_uv=None, rt_gap=.06, dominance_threshold=50.):
    """Analyze one explicit pair. Relative MS area is selected SS signal only."""
    from .ss_statistics import connectivity_category, bond_text, summarize
    expected=validate_expected(chains,bonds)
    if not math.isfinite(dominance_threshold) or not 0<=dominance_threshold<=100:raise ValueError("Dominance threshold must be 0–100%.")
    if not math.isfinite(rt_gap) or rt_gap<=0:raise ValueError('RT grouping gap must be positive.')
    for frame in (nr,reduced):
        if len(frame[['experiment','raw_file']].drop_duplicates())>1 or frame.component_no.duplicated().any():
            raise ValueError('Each input must be one RAW, with unique component numbers.')
    if len(nr) and len(reduced) and (nr.experiment.iloc[0]!=reduced.experiment.iloc[0] or nr.raw_file.iloc[0]==reduced.raw_file.iloc[0]):
        raise ValueError('Pair distinct RAWs within the same BF experiment.')
    n=_rows(nr); r=_rows(reduced)
    n['ss_count']=[ss_count(x) for x in n.to_dict('records')]; r['ss_count']=[ss_count(x) for x in r.to_dict('records')]
    ss=n.loc[n.ss_count.ne(0)].copy(); residual=r.loc[r.ss_count.ne(0)].copy()
    nl,npk=_uv_lookup(nr_uv); rl,rpk=_uv_lookup(reduced_uv)
    rindex={}
    for row in r.loc[r.ss_count.eq(0)].to_dict('records'):
        regs,seqs=regions_for(row,chains)
        if len(regs)==1 and not re.search(r'GasPhase|\b\d+x\b',str(row.get('identification',''))+' '+str(row.get('modification','')),re.I): rindex.setdefault(tuple(regs[0]),[]).append(row)
    complexes=[]; constituents=[]; component_categories={}; bond_records=[]; supported={b:[] for b in expected}; unique={b:[] for b in expected}
    total=float(ss.ms_area.sum()); all_r_peaks=set(); all_n_peaks=set()
    for _,same in ss.groupby(['identification','modification','peptide_sequence','ss_count'],dropna=False,sort=True):
        # Distinguish RT-separated species, without using RT between preparations.
        same=same.sort_values('rt_min',na_position='last'); groups=[]; last=None
        for ix,row in same.iterrows():
            rt=row.rt_min
            if not groups or not pd.notna(rt) or last is None or rt-last>rt_gap:groups.append([])
            groups[-1].append(ix); last=float(rt) if pd.notna(rt) else None
        for indexes in groups:
            g=same.loc[indexes]; top=g.sort_values('ms_area',ascending=False).iloc[0].to_dict(); nss=int(top['ss_count']); regs,seqs=regions_for(top,chains)
            cid=len(complexes)+1; area=float(g.ms_area.sum())
            cl=classify(regs,seqs,nss,expected) if regs and nss>0 else dict(status='Insufficient evidence — invalid sequence or SS count',solutions=0,complete=True,possible=set(),forced=set(),native_possible=False,candidate_patterns='',repeated=False)
            category=connectivity_category(cl)
            component_categories.update({i:category for i in g.component_no})
            for b in sorted(cl.get('non_native_possible',set())):
                bond_records.append(dict(complex_no=cid,bond=bond_text(b),
                    evidence='Required specific bond' if b in cl.get('non_native_forced',set()) else 'Candidate only',
                    enumeration_complete=cl['complete'],identification=top['identification'],nr_ms_rt_min=top['rt_min'],nr_ms_area=area))
            for b in expected:
                if cl['complete'] and b in cl['possible'] and not cl['repeated']: supported[b].append(cid)
                if b in cl['forced']: unique[b].append(cid)
            u=_uv_info(g,nl,npk); all_n_peaks.update(nl[i] for i in g.component_no if i in nl)
            mass_parts=[]; found=0
            for occ,(reg,seq) in enumerate(zip(regs,seqs),1):
                matches=pd.DataFrame(rindex.get(tuple(reg),[])); m=matches if not matches.empty else r.iloc[0:0]
                if len(m):found+=1
                all_r_peaks.update(rl[i] for i in m.component_no if i in rl)
                plain=m.loc[[_plain(x) for x in m.to_dict('records')]] if len(m) else m
                # Measured mono mass only, for unmodified compatible parent ions.
                masses=pd.to_numeric(plain.mono_mass_da,errors='coerce')
                plain=plain.loc[np.isfinite(masses)&masses.gt(0)]
                mass=float(plain.sort_values('ms_area',ascending=False).iloc[0].mono_mass_da) if len(plain) else np.nan
                mass_parts.append(mass)
                constituents.append(dict(complex_no=cid,occurrence=occ,chain=reg[0],start=reg[1],end=reg[2],sequence=seq,
                    status='BF ID found' if len(m) else 'Not found in selected Reduced data',reduced_identifications='; '.join(sorted(set(m.identification))),
                    reduced_modifications='; '.join(sorted(set(m.modification.fillna('').astype(str)))),reduced_component_count=len(m),reduced_ms_area=float(m.ms_area.sum()) if len(m) else np.nan,
                    reduced_ms_rt_min=', '.join(f'{v:.4f}' for v in sorted(set(m.rt_min.dropna()))),reduced_mono_mass_da=mass,
                    reduced_id_types='; '.join(sorted(set(m.id_type.fillna('').astype(str)))),reduced_confidence_pct=pd.to_numeric(m.confidence_pct,errors='coerce').max(),
                    reduced_component_numbers=', '.join(str(v) for v in m.component_no),
                    **{f'reduced_{k}':v for k,v in _uv_info(m,rl,rpk).items()}))
            nm=pd.to_numeric(top.get('mono_mass_da'),errors='coerce')
            predicted=sum(mass_parts)-2*H*nss if mass_parts and all(np.isfinite(mass_parts)) and _plain(top) and nss>0 and np.isfinite(nm) and nm>0 else np.nan
            ppm=(nm-predicted)/predicted*1e6 if np.isfinite(predicted) and predicted>0 else np.nan
            complexes.append(dict(complex_no=cid,identification=top['identification'],peptide_sequence='/'.join(seqs) or top.get('peptide_sequence',''),modification=top.get('modification',''),ss_count=nss,
                cysteines=' / '.join(', '.join(f'{reg[0]}:C{reg[1]+i}' for i,a in enumerate(seq) if a=='C') for reg,seq in zip(regs,seqs)),
                nonnative_category=category,non_native_required=cl.get('nonnative_required',False),
                repeated_residue_occurrences=cl['repeated'],
                required_non_native_bonds='; '.join(bond_text(b) for b in sorted(cl.get('non_native_forced',set()))),
                candidate_non_native_bonds='; '.join(bond_text(b) for b in sorted(cl.get('non_native_possible',set()))),
                nr_identified_ms_area_pct=100*area/n.ms_area.sum() if n.ms_area.sum()>0 else np.nan,
                connectivity_status=cl['status'],possible_connectivity_count=cl['solutions'],enumeration_complete=cl['complete'],native_compatible=cl['native_possible'],
                candidate_connectivities=cl['candidate_patterns'],unique_inferred_bonds='; '.join(f'{a[0]}:C{a[1]}–{b[0]}:C{b[1]}' for a,b in sorted(cl['forced'])),
                nr_ms_rt_min=top['rt_min'],nr_mono_mass_da=nm,nr_ms_area=area,nr_ss_ms_area_pct=100*area/total if total else np.nan,nr_component_count=len(g),
                nr_confidence_pct=top.get('confidence_pct'),nr_id_type=top.get('id_type'),nr_component_numbers=', '.join(str(x) for x in g.component_no),
                reduced_occurrences_found=found,reduced_occurrences_expected=len(regs),reduction_evidence=('All distinct constituent sequences found' if regs and found==len(regs) else 'Partial constituent evidence' if found else 'No constituent evidence'),
                predicted_nr_mass_da=predicted,mass_balance_error_ppm=ppm,reduced_same_ss_id_area=float(residual.loc[residual.identification.eq(top['identification']),'ms_area'].sum()),
                **{f'nr_{k}':v for k,v in u.items()}))
    c=pd.DataFrame(complexes); d=pd.DataFrame(constituents)
    cov=pd.DataFrame([dict(cysteine_1=f'{a[0]}:C{a[1]}',cysteine_2=f'{b[0]}:C{b[1]}',status='Uniquely inferred' if unique[(a,b)] else 'Compatible candidate only' if supported[(a,b)] else 'Not observed',
                        supporting_complexes=', '.join(map(str,supported[(a,b)])),unique_complexes=', '.join(map(str,unique[(a,b)]))) for a,b in expected])
    def uv_total(nos,peaks):
        if not peaks:return np.nan
        return sum(peaks[i]['recalculated_uv_area_pct'] for i in nos if peaks[i]['included'])
    metrics=[('Expected bonds',len(expected)),('Uniquely inferred expected bonds',sum(bool(x) for x in unique.values())),('Expected bonds among enumerated candidates',sum(bool(x) for x in supported.values())),('SS complexes (RT groups)',len(c)),('NR SS component count',len(ss)),('NR selected SS MS Area',total),('NR SS fraction of selected identified MS Area (%)',100*total/n.ms_area.sum() if n.ms_area.sum()>0 else np.nan),('Reduced residual SS components',len(residual)),('Reduced residual SS MS Area',float(residual.ms_area.sum())),('NR associated included UV Area (%)',uv_total(all_n_peaks,npk)),('Reduced constituent associated included UV Area (%)',uv_total(all_r_peaks,rpk))]
    summary,uv,uv_summary,bond_table,extra=summarize(c,component_categories,bond_records,nr_uv,float(n.ms_area.sum()),dominance_threshold)
    return DisulfideResult(c,d,cov,pd.DataFrame(metrics+extra,columns=['metric','value']),residual,summary,uv,uv_summary,bond_table)
