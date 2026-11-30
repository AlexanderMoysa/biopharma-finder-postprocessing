"""Qualitative union of already-filtered per-RAW coverage, never pooled signal."""
from __future__ import annotations

from collections.abc import Sequence
import pandas as pd
from bpf_postprocess.processing.coverage import CoverageResult


def combine_residue_coverage(reports: Sequence[CoverageResult]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return summary and per-residue evidence for the union of selected RAWs.

    Only reports from one experiment with identical selected references are
    compatible. Quantitative MS areas, peak counts, Recovery and Abundance are
    deliberately absent: this is a qualitative sequence union, not a BF mode.
    """
    if not reports:
        raise ValueError('Select at least one RAW report')
    first = reports[0]
    reference = [(c.number, c.name, c.sequence, c.verified) for c in first.chains]
    if len({r.run for r in reports}) != len(reports):
        raise ValueError('A RAW must not be included twice')
    for r in reports:
        if r.experiment != first.experiment or [(c.number,c.name,c.sequence,c.verified) for c in r.chains] != reference:
            raise ValueError('Combined coverage requires one experiment and identical selected protein references')
    evidence = {}
    for r in reports:
        for row in r.residue_table.loc[r.residue_table.covered].itertuples():
            evidence.setdefault((row.chain_number,row.position),[]).append(r.raw_file)
    residues=[]
    summary=[]
    for chain in first.chains:
        covered=0
        for pos,aa in enumerate(chain.sequence,1):
            runs=evidence.get((chain.number,pos),[])
            covered += bool(runs)
            residues.append(dict(experiment=first.experiment, protein=chain.name,chain_number=chain.number,
                position=pos,amino_acid=aa,covered=bool(runs),covered_raw_count=len(runs),covered_raw_files='; '.join(runs)))
        summary.append(dict(experiment=first.experiment,protein=chain.name,chain_number=chain.number,
            sequence_length=len(chain.sequence),covered_residues=covered,
            combined_sequence_coverage_pct=100*covered/len(chain.sequence),coverage_verified=chain.verified,
            selected_raw_count=len(reports),selected_raw_files='; '.join(r.raw_file for r in reports)))
    return pd.DataFrame(summary),pd.DataFrame(residues)
