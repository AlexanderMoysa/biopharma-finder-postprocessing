"""Explicitly derived peptide metrics, never advertised as native PMF fields."""
import re

RESIDUE_MASS = dict(zip('ARNDCEQGHILKMFPSTWYV', [71.037113805,156.10111105,114.04292747,115.026943065,103.009184505,129.042593135,128.05857754,57.021463735,137.058911875,113.084063975,113.084063975,128.094963015,131.040484645,147.068413945,97.052763875,87.032028435,101.047678505,186.07931298,163.063328575,99.068413945]))
WATER=18.010564684
H=1.00782503223
# Only explicitly understood modifications. Unrecognized chemistry stays unavailable.
SHIFT={'Deamidation':0.984015583,'Double Oxidation':31.98982924,'Oxidation':15.99491462,'Gln->Pyro-Glu':-17.026549101,'Glu->Pyro-Glu':-18.010564684,'Na+':21.981943,'Ca2+':37.946941,'Fe2+':53.919289,'Fe3+':52.911464,'Al3+':23.958063,'GasPhaseOxidationOfWY':13.979264}


def peptide_mass(identification, annotations):
    """Return a calculated neutral monoisotopic mass, or None for unsupported chemistry.

    BF ID mass is an unmodified/parent mass for many annotations. It is not
    blindly copied to the modified theoretical mass column.
    """
    # An 'a' label is an average-mass assignment, not a monoisotopic mass.
    if not re.search(r'=\s*\d+(?:\.\d+)?m(?:\s|\[|\(|$)',identification):return None
    seqs=annotations['peptide_sequence'].split('/')
    if not seqs or any(not seq or any(a not in RESIDUE_MASS for a in seq) for seq in seqs):
        return None
    labels=annotations['modification'].split(',')
    labels=[m.strip() for m in labels if m.strip() not in ('','None','nonspecific')]
    # Handle only single-chain y-ion products, no ambiguous combined fragment mods.
    if any(m.startswith('GasPhase-y') for m in labels):
        if len(seqs)!=1 or len(labels)!=1: return None
        match=re.fullmatch(r'GasPhase-y(\d+)',labels[0]); n=int(match[1]) if match else 0
        if not 0<n<=len(seqs[0]):return None
        return sum(RESIDUE_MASS[a] for a in seqs[0][-n:])+WATER
    base=sum(sum(RESIDUE_MASS[a] for a in seq)+WATER for seq in seqs)
    for label in labels:
        ss=re.fullmatch(r'(\d+)ss',label); mult=re.fullmatch(r'(\d+)x',label)
        if ss:
            n=int(ss[1]);
            if n<1 or 2*n>sum(seq.count('C') for seq in seqs): return None
            base-=2*H*n
        elif mult:
            if len(seqs)!=1 or len(labels)!=1:return None
            base*=int(mult[1])
        elif label in SHIFT:base+=SHIFT[label]
        else:return None
    if len(seqs)>1 and not any(re.fullmatch(r'\d+ss',x) for x in labels):return None
    return base if base>0 else None


def internal_cleavages(annotations, digest):
    """Count internal cleavage sites for supported simple C-terminal specificity."""
    specificity=digest.get('SpecificityCTerm')
    if (not specificity or digest.get('SpecificityNTerm') or digest.get('CleaveBeforeAminoAcid')
            or digest.get('NoCleaveSites') or not re.fullmatch('[A-Z]+',str(specificity))):return None
    seqs=annotations['peptide_sequence'].split('/')
    if any(not s or any(a not in RESIDUE_MASS for a in s) for s in seqs):return None
    return sum(sum(a in specificity for a in s[:-1]) for s in seqs)



def candidate_disulfide_sites(identification, annotations):
    """Candidate cysteines, not MS/MS-confirmed pairing or native BF Site."""
    if not re.search(r'\[\d+ss\]', identification, re.I): return ""
    from bpf_postprocess.importers.annotation_parser import SEGMENT_RE
    regions = list(SEGMENT_RE.finditer(identification.partition('=')[0]))
    sequences = annotations['peptide_sequence'].split('/')
    if len(regions) != len(sequences): return ""
    result=[]
    for region, seq in zip(regions, sequences):
        positions=[int(region['start'])+i for i,aa in enumerate(seq) if aa=='C']
        if not positions: continue
        prefix='~' if len(positions)>1 else ''
        result.append(region['chain']+':'+','.join(f'{prefix}C{n}' for n in positions))
    return '/'.join(result)
