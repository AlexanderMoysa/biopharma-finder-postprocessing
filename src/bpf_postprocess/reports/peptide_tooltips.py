"""Compact, escaped display-only peptide annotations. Never infer MS/MS localization."""
from html import escape
import re
from functools import lru_cache
from bpf_postprocess.processing.coverage import parse_peptide_regions
from bpf_postprocess.processing.disulfide import possible_pairings, ss_count
from bpf_postprocess.processing.uv_ms_mapping import short_label

# Candidate chemistry, not a localization score or a new identification.
CHEMISTRY = {'deamidation':('NQ','#d97706'), 'oxidation':('MWHYFC','#ea580c'),
             'double oxidation':('MWHYFC','#ea580c'), 'gln->pyro-glu':('Q','#2563eb'),
             'glu->pyro-glu':('E','#2563eb'), 'nem':('C','#15803d'),
             'carbamidomethyl':('C','#15803d'), 'glycation':('K','#db2777')}

def clean(value):
    s=str(value if value is not None else '').strip()
    return '' if s.casefold() in ('','none','nan','<na>','unavailable') else s

@lru_cache(maxsize=4096)
def peptide_tooltip(identification, sequence, modification='', site='', mc='', site_origin=''):
    """Return safe rich HTML and a Plotly-compatible compact text alternative.

    Residue numbers refer to BF chains, not inferred mature-chain names. A
    repeated occurrence is a distinct node. Candidate chemistry never assigns
    a site; only an explicit, unambiguous residue reference gets solid color.
    """
    ident,seq,mod,site=map(clean,(identification,sequence,modification,site))
    title=escape(short_label(ident)) if ident else 'No selected peptide identification'
    regs=parse_peptide_regions(re.split(r"[\[\(=]",ident,1)[0].strip()); seqs=seq.upper().split('/') if seq else []
    valid=bool(regs and len(regs)==len(seqs) and all(re.fullmatch('[A-Z]+',s) and len(s)==r[2]-r[1]+1 and s[0]==r[3] and s[-1]==r[4] for r,s in zip(regs,seqs)))
    notes=[]; marks={}; bonds=[]
    nodes=[(i,r[0],r[1]+j,aa) for i,(r,s) in enumerate(zip(regs,seqs)) for j,aa in enumerate(s)] if valid else []
    def mark(node,color,uncertain):marks.setdefault(node[:3],[]).append((color,uncertain))
    n=ss_count({'identification':ident,'modification':mod})
    if n:
        solutions,complete=possible_pairings(regs,seqs,n) if valid and n>0 else ([],False)
        if complete and len(solutions)==1:
            bonds=list(solutions[0]); involved={a for pair in bonds for a in pair}
            for node in nodes:
                if node[:3] in involved:mark(node,'#7c3aed',False)
            notes.append(f'{n} SS · '+', '.join(f'{a[1]}:C{a[2]}–{b[1]}:C{b[2]}' for a,b in bonds)+' (sequence-inferred)')
        else:
            for node in nodes:
                if node[3]=='C':mark(node,'#7c3aed',True)
            notes.append((f'{n} SS' if n>0 else 'SS count uncertain')+' · '+('Ambiguous connectivity' if complete and len(solutions)>1 else 'Connectivity unresolved'))
    mods=[x.strip() for x in re.split(r'[,;]',mod) if clean(x) and not re.fullmatch(r'\d+ss',x.strip(),re.I)]
    # Site tokens from BF text are the only explicit site evidence. If the
    # combined Site field cannot be associated with an individual modification,
    # do not silently assign a residue. Tilde marks uncertain localization.
    for name in dict.fromkeys(mods):
        key=name.casefold(); chem=CHEMISTRY.get(key); color=chem[1] if chem else '#64748b'
        explicit=re.findall(r'(?<![A-Za-z0-9])(~?[A-Z]\d+)\s*\+\s*'+re.escape(name)+r'(?=[,;\])]|$)',ident,re.I)
        if not explicit and len(mods)==1 and site and re.fullmatch(r'~?[A-Z]\d+(?:\s*[,;]\s*~?[A-Z]\d+)*',site):
            explicit=re.split(r'\s*[,;]\s*',site)
        candidates=[]; uncertain=False
        for token in explicit:
            m=re.fullmatch(r'(~?)([A-Z])(\d+)',token.upper())
            if not m:continue
            tilde,aa,num=m.groups()
            hits=[v for v in nodes if v[2]==int(num) and v[3]==aa]
            if tilde:
                # Approximate site: all chemically plausible residues in the
                # peptide, not just the residue reported as approximate.
                hits=[v for v in nodes if v[3] in (chem[0] if chem else aa)]
            if tilde or len(hits)!=1:uncertain=True
            candidates.extend(hits)
        if not explicit and chem:
            candidates=[v for v in nodes if v[3] in chem[0] and (not key.endswith('pyro-glu') or v[2]==regs[v[0]][1])]
            uncertain=True
        if explicit and (len(explicit)>1 or not candidates):uncertain=True
        candidates=list(dict.fromkeys(candidates))
        for v in candidates:mark(v,color,uncertain)
        suffix=''
        if candidates:
            names=list(dict.fromkeys(f'{v[1]}:{v[3]}{v[2]}' for v in candidates))
            suffix=' · '+(' or '.join(names) if uncertain else ', '.join(names))+(' (?)' if uncertain else '')
        elif explicit or chem:suffix=' · Site unresolved'
        notes.append(name+suffix)
    try:
        count=float(mc)
        if count>0 and count.is_integer():notes.append(f'{int(count)} MC')
    except (ValueError,TypeError):pass
    # Compact rows (max 28 residues), with actual SS arcs/links only for unique
    # connectivity. An occurrence index disambiguates homodimers.
    html=f'<div class="bpf-peptide-title">{title}</div>'
    fallback=[title]
    if valid:
        coords={}; lines=[]; y=36 if bonds else 24; width=0
        for i,(r,s) in enumerate(zip(regs,seqs)):
            for start in range(0,len(s),28):
                chunk=s[start:start+28]; width=max(width,12+len(chunk)*16)
                for j,aa in enumerate(chunk):
                    node=(i,r[0],r[1]+start+j);x=12+j*16;coords[node]=(x,y)
                    ms=marks.get(node,[])
                    for k,(color,uncertain) in enumerate(ms):
                        lines.append(f'<rect x="{x-7+k}" y="{y-13+k}" width="{14-2*k if k<5 else 4}" height="{20-2*k if k<5 else 10}" rx="2" fill="{color if not uncertain else "none"}" fill-opacity="{.24 if not uncertain else 1}" stroke="{color}" stroke-dasharray="{"2 2" if uncertain else "none"}"/>')
                    lines.append(f'<text x="{x}" y="{y+1}" text-anchor="middle" font-size="13" font-family="monospace" font-weight="600" fill="#202020">{aa}</text>')
                y+=52 if bonds else 25
            fallback.append(''.join(f'<span style="color:{marks[(i,r[0],r[1]+j)][0][0]}"><b>{aa}{"?" if any(m[1] for m in marks[(i,r[0],r[1]+j)]) else ""}</b></span>' if (i,r[0],r[1]+j) in marks else aa for j,aa in enumerate(s)))
        paths=[]
        for a,b in bonds:
            x1,y1=coords[a];x2,y2=coords[b]
            if y1==y2:paths.append(f'<path d="M{x1} {y1-14} Q{(x1+x2)/2} {y1-34} {x2} {y2-14}"/>')
            else:
                if y1>y2:x1,y1,x2,y2=x2,y2,x1,y1
                paths.append(f'<path d="M{x1} {y1+8} L{x2} {y2-14}"/>')
        h=y-25 if bonds else y-9
        html+=f'<svg xmlns="http://www.w3.org/2000/svg" width="{max(width,60)}" height="{h}" viewBox="0 0 {max(width,60)} {h}" aria-label="Peptide sequence"><g fill="none" stroke="#7c3aed" stroke-width="1.5">'+''.join(paths)+'</g>'+''.join(lines)+'</svg>'
    else:
        if seq and all(re.fullmatch('[A-Z]+',s) for s in seqs):
            html+='<div class="bpf-peptide-seq">'+'<br>'.join(escape(s) for s in seqs)+'</div>';fallback.extend(map(escape,seqs))
            notes.append('Residue positions unresolved')
        elif ident:notes.append('Sequence unavailable')
    for note in notes:
        html+='<div class="bpf-peptide-note">'+escape(note)+'</div>';fallback.append(escape(note))
    return html,'<br>'.join(fallback)


def peak_tooltips(peaks, components=None):
    """Use main-peptide evidence; do not combine conflicting site assignments."""
    groups={} if components is None or components.empty else dict(tuple(components.groupby('uv_peak_no',sort=False)))
    result={}
    for p in peaks.itertuples(index=False):
        ident=clean(p.main_ms_peptide);seq=clean(getattr(p,'main_peptide_sequence',''));mod=clean(getattr(p,'main_peptide_modification',''));site='';mc=''
        d=groups.get(p.peak_no)
        if d is not None and ident:
            g=d.loc[d.identification.eq(ident)]
            def unique(col):
                vals={clean(x) for x in g[col]} if col in g else set()
                return next(iter(vals)) if len(vals)==1 else ''
            site=unique('site');mc=unique('missed_cleavages')
            if unique('peptide_sequence'):seq=unique('peptide_sequence')
            if unique('modification'):mod=unique('modification')
        rich,plain=peptide_tooltip(ident,seq,mod,site,mc)
        result[str(p.peak_no)]=(rich,plain)
    return result
