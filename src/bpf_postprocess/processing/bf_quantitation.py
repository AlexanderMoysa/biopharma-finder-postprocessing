"""Independent BF-like quantitation reconstructed for selected reduced and non-reduced peptides.

Validation: four selections of one reduced run and a separate 6 h reduced/non-reduced pair.
Not an exact general-purpose Thermo implementation. No native DLL is loaded.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import re
import pandas as pd

EXCLUDED_MARKERS = (
    ('+glycation', 'Glycation'), ('+mannosylation', 'Mannosylation'),
    ('na+)', 'Sodium adduct'), ('(ca2+)', 'Calcium adduct'),
    ('(fe', 'Iron adduct'), ('(al3+)', 'Aluminium adduct'),
    ('gasphase', 'Gas-phase product'), ('(rearranged)', 'Rearranged'),
    ('[2x]', 'Dimer'),
)
ABUNDANCE_PRIMARY_MAX_MASS_DA = 4000.0
METRIC = 'Reconstructed BF Recovery: eligible regional MS Area / chain self-weighted mean × 100'


@dataclass
class Quantitation:
    status: str
    regions: pd.DataFrame
    audit: pd.DataFrame
    chain_scores: dict[int, float]
    abundance: dict[int, float]

    @property
    def available(self) -> bool:
        return self.status in ('reconstructed', 'experimental_nonreduced')


def reconstruct_quantitation(report) -> Quantitation:
    """Use only report segments after all applied component/peptide filters.

    Non-reduced extension: the linked-peptide branch of the inspected Coverage
    function adds the component's full signal to each resolved interval. We
    resolve explicitly annotated disulfide intervals from BF identification
    coordinates; repeated identical intervals receive the signal once per occurrence.
    These regional signals are not a partition of total measured MS Area.
    Ambiguous IDs and other crosslinks remain unsupported. Preparation is not an eligibility gate for explicit SS identifications.
    """
    def unavailable(reason):
        return Quantitation(reason, pd.DataFrame(), pd.DataFrame(), {}, {})

    preparation = report.preparation.strip().casefold()
    if preparation not in ('reduced', 'non-reduced'):
        return unavailable('Requires an explicit Reduced or Non-reduced preparation')
    nonreduced = preparation == 'non-reduced'
    if not report.chains or not all(c.verified for c in report.chains):
        return unavailable('Verify full-length reference sequences before quantitation')
    seg = report.segments.copy()
    if seg.empty:
        return unavailable('No selected mapped peptide signal')
    if seg.feature.str.contains(r'\[nonunique\]|xlink\]', case=False, regex=True).any():
        return unavailable('Ambiguous or other crosslink identifications; quantitative allocation not validated')
    sizes = (seg.groupby('feature').original_region_count.max() if 'original_region_count' in seg
             else seg.groupby('feature').size())
    linked = sizes[sizes > 1].index
    if len(linked) and any(not re.search(r'\[\d+ss\]', f, re.I) for f in linked):
        return unavailable('Multi-region identification without supported disulfide annotation')
    # Unmapped selected IDs should not silently produce an apparently complete abundance.
    if any(w.startswith(('Cannot map', 'No valid reference', 'ID residues disagree',
                         'Peptide Sequence disagrees')) for w in report.warnings):
        return unavailable('Some selected identifications could not be mapped; review warnings')
    audit = seg.copy()
    audit['linked_region_count'] = audit.feature.map(sizes)
    audit['signal_assignment'] = audit.linked_region_count.map(
        lambda n: 'Full complex area per interval occurrence (research reconstruction)' if n > 1 else 'Single interval')
    # Keep both occurrences in a homodimer. Only regional signals, not measured
    # MS Area/peak counts, are multiplied by stoichiometry.
    audit['interval_multiplicity'] = audit.groupby(['feature','chain_number','start','end']).feature.transform('size')
    audit['exclusion_reason'] = audit.feature.map(lambda f: next(
        (reason for marker, reason in EXCLUDED_MARKERS if marker in f.casefold()), ''))
    audit['quantitation_included'] = audit.exclusion_reason.eq('') & audit.ms_area.map(
        lambda a: math.isfinite(float(a)) and float(a) > 0)
    audit.loc[audit.exclusion_reason.eq('') & ~audit.quantitation_included,
              'exclusion_reason'] = 'Invalid/non-positive MS Area'
    eligible = audit.loc[audit.quantitation_included].copy()
    if eligible.empty:
        return Quantitation('No eligible quantitative peptide signal', pd.DataFrame(), audit, {}, {})
    keys = ['run','experiment','raw_file','preparation','protein','chain_number','start','end']
    regional = eligible.groupby(keys, as_index=False, dropna=False).agg(
        regional_ms_area=('ms_area','sum'), component_count=('component_count','sum'),
        identification_count=('feature','nunique'),
        linked_identification_count=('linked_region_count',lambda x: int((x > 1).sum())))
    # Use the strongest INDIVIDUAL selected component for the displayed RT,
    # not the sum of an identification's charge states.
    dominant_col = 'dominant_component_ms_area' if 'dominant_component_ms_area' in eligible else 'ms_area'
    dominant = eligible.sort_values([dominant_col,'feature'], ascending=[False,True],
                                   kind='stable').drop_duplicates(keys)
    # The native 4000 cutoff is applied to a separate representative-component
    # field (offset 0x3c); interpreted as theoretical mass. Fall back to ID mass
    # if the native importer cannot expose the theoretical mass.
    dominant = dominant.copy()
    mass = pd.to_numeric(dominant.get('representative_theoretical_mass_da', pd.Series(index=dominant.index,dtype=float)),errors='coerce')
    label_mass = pd.to_numeric(dominant.feature.str.extract(r'=\s*(\d+(?:\.\d+)?)m',expand=False),errors='coerce')
    dominant['abundance_representative_mass_da'] = mass.where(mass > 0,label_mass)
    dominant['abundance_mass_source'] = 'Identification mass (fallback)'
    dominant.loc[mass > 0,'abundance_mass_source'] = 'Representative component theoretical mass'
    regional = regional.merge(dominant[keys+['feature','modification','rt_min','abundance_representative_mass_da','abundance_mass_source']].rename(
        columns={'feature':'representative_feature','modification':'representative_modification'}),
        on=keys,validate='one_to_one')
    regional['length'] = regional.end - regional.start + 1
    regional['recovery_pct'] = 0.0
    regional['self_weighted_mean'] = 0.0
    regional['top_k'] = False
    regional['abundance_candidate'] = False
    regional['metric_definition'] = METRIC
    regional['abundance_selection_pass'] = ''
    regional['abundance_exclusion_reason'] = ''
    if len(linked):
        regional['metric_definition'] += '; full complex area credited per mapped interval occurrence'
    scores = {}
    for chain in report.chains:
        part = regional.loc[regional.chain_number.eq(chain.number)]
        areas = part.regional_ms_area
        normalizer = float((areas**2).sum()/areas.sum()) if not areas.empty else 0.
        if normalizer:
            regional.loc[part.index,'self_weighted_mean'] = normalizer
            regional.loc[part.index,'recovery_pct'] = 100*areas/normalizer
        length = len(chain.sequence)
        length_ok = (part.length > 5) | (part.length == length)
        mass_ok = part.abundance_representative_mass_da.lt(ABUNDANCE_PRIMARY_MAX_MASS_DA)
        regional.loc[part.index[~length_ok], 'abundance_exclusion_reason'] = 'Short interval (primary pass)'
        regional.loc[part.index[~mass_ok], 'abundance_exclusion_reason'] = 'Representative mass >=4000 Da or unavailable (primary pass)'
        candidates = part.loc[length_ok & mass_ok]
        selection_pass = 'primary'
        if candidates.empty:
            # Native fallback relaxes length and mass (uses map maximum mass).
            # Other native confidence conditions are not fully reconstructed.
            max_mass = float(getattr(report,'parameters',{}).get('maximum_peptide_mass_da',0) or 12000)
            candidates = part.loc[(part.length >= 5) & part.abundance_representative_mass_da.lt(max_mass)]
            selection_pass = 'fallback'
        regional.loc[candidates.index,'abundance_selection_pass'] = selection_pass
        regional.loc[candidates.index,'abundance_exclusion_reason'] = ''
        regional.loc[candidates.index,'abundance_candidate'] = True
        chosen = candidates.sort_values(['regional_ms_area','start','end'],
            ascending=[False,True,True],kind='stable').head(min(8,2+length//150))
        regional.loc[chosen.index,'top_k'] = True
        scores[chain.number] = float(chosen.regional_ms_area.mean()) if not chosen.empty else 0.
    total = sum(scores.values())
    abundance = {k:100*v/total for k,v in scores.items()} if total > 0 else {}
    # Keep the recovery calculation available even if no abundance candidates exist.
    return Quantitation('experimental_nonreduced' if nonreduced else 'reconstructed', regional.sort_values(['chain_number','start','end']).reset_index(drop=True),
                       audit, scores, abundance)
