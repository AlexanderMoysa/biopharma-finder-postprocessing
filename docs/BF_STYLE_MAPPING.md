# BF-style mapping and reconstructed quantitation (v0.4.7)

**Current behavior:** see the v0.4.7 section below. The earlier release notes are retained for provenance and describe historical implementations.

The independent Python implementation is in `processing/bf_quantitation.py`.
It accepts the existing `CoverageResult` after applied selections and filters for
one RAW. It never reads original/unselected rows. No Thermo code is bundled or executed.

## Quantitative model

For verified Reduced references with unambiguous single-region identifications, and experimental Non-reduced mapping:

1. Retain positive finite MS areas; exclude the observed BF annotation markers for
   Na/Ca/Fe/Al adducts, GasPhase, dimer [2x], rearrangement, Glycation and Mannosylation
   from the quantitative regional groups. Intrapeptide single-region [1ss] is retained.
2. Sum eligible identification signals by (chain, start, end). Choose RT from the
   highest-area individual eligible component. This RT rule is an approximation.
3. For each chain, W = sum(S_i²)/sum(S_i); Recovery_i = 100*S_i/W.
   Values may exceed 100%. Ten strict > thresholds are used: 50,20,10,5,2,1,0.5,0.2,0.1,0.
4. For abundance use regions with length >5 or full-length span; if no candidates,
   fallback to length >=5. Take up to K=min(8,2+floor(chain_length/150)) strongest
   groups. Average their signals, normalize these means across chains. If no chain
   has positive candidate signal, leave abundance N/A.
5. Draw a single bar per eligible interval. Pack from left to right, longest interval
   first at a given start. This reproduces the reference layout, but is not a proven
   general Thermo layout algorithm.

All selected **mapped** components still contribute to coverage counts, allocated areas
and residue coverage. This is distinct from the quantitative groups. Detailed mode
shows all selected mapped identifications, with the old relative MS-area color proxy.

## Reference validation

The private local validation fixture is an 80-component Reduced insulin glargine
selection. The four measured Thermo Abundance A results (display precision) are
14.93%, 14.93%, 5.053%, 1.127%; the regression tests reproduce them with the
corresponding exclusions. Baseline has 22 A/58 B peaks, 24.1/75.9% area, both 100%
coverage, and 20 eligible intervals. Tests check main recovery color classes, RT
replacement, per-RAW isolation and lane order. The private fixture is included in
the user-delivered archive only; do not commit it to a public repository.

## Non-reduced extension and protein scope (v0.4.5)

The inspected Coverage routine has a separate branch for `ss]` / `xlink]` annotations.
The linked-interval loop adds full component signal to each resolved interval.
We implement this for explicit `[1ss]`, `[2ss]`, `[3ss]` (and other positive integer
ss annotations) using the coordinates in the BF identification. Each distinct
(chain, start, end) interval receives the full signal, not half. Repeated identical
intervals in one feature are credited once as an explicit implementation choice;
this homodimer convention is not confirmed against Thermo. Other crosslinks and
nonunique annotations remain unsupported. The same chain-normalized Recovery and
top-K model are applied after grouping. Values are labeled experimental in the UI and Excel. These regional areas are not additive measured MS peak areas.
In v0.4.5 the summary is corrected independently of regional quantitation. The
inspected selected-component summary branch in `FUN_18009c290` (labels
`LAB_1800a13bb` / `LAB_1800a13c6`) parses the leading protein number,
increments that protein's counter once and adds the full area. The analogous
all-component branch uses the same rule. The Python implementation now credits
one measured component once to the original first chain, not to every partner.
When a first-chain owner is hidden, its count and area are omitted, never moved
to a visible partner; linked regions still support visible partner coverage and
quantitation. Scope is stored in Parameters and the original owner in MappedPeptides
and MappedSegments. All selected-chain MS area percentages use the selected-owner
denominator. Abundance normalization includes only selected chains.

The user's non-reduced `4197p26_non_reduced / 4197p26_05.raw` screenshot gives
A/B/GluC counts 22/21/4, area 66.3/33.5/0.2%, coverage 100/100/13.5%, and abundance
36.48/63.42/0.1026%. v0.4.4 showed 22/39/4 and 33.3/66.6/0.2%; abundance
36.68/63.21/0.1031%. GluC has 36 of 266 residues covered in both images.
`tests/test_protein_mapping_scope.py` creates a synthetic 47-row fixture matching
these displayed summary counts/area/coverage, not the original component export.
The original exact 47-component non-reduced export is not available. A separate
available `4197_combined` CSV selection (confidence >90, area >0, 79 rows) was
checked independently: A/B counts 34/45, area 69.157957/30.842043%, conserved
204746061.8134489 total MS Area. It is NOT the same processing experiment as the
screenshot. Non-reduced Abundance remains experimental; no coefficient was fitted.

Protein scope defaults are a name heuristic only; all proteins may be selected.
The full reference (including hidden linked partners) is retained for validating
identification coordinates. Clearing the protein picker produces no map. Batch
export uses each experiment's saved selection or target-name defaults.

The two explanatory footnotes were removed from all plot formats. Technical details
remain in the audit, Parameters and Warnings exports and UI.

## Scope and unresolved cases

This is a research reconstruction, verified on four selection states of one run,
not four independent experiments. Other reduced samples are exploratory. Numerical
BF input filters, unknown annotations, ambiguity handling and linked-peptide resolution
are not fully reproduced. Unverified references or ambiguous/unsupported multi-region
reports fall back to the legacy compact proxy and N/A Abundance. The existing optional minimum signal and overlap controls remain
MS-area proxies, not BF recovery filters. Do not interpret reconstructed Abundance
as a calibrated molar concentration or release-tested regulated measurement.

## Audit

`ProteinCoverage` includes abundance, chain scores and status. `BFStyleRegions`
contains regional eligible area, Recovery, normalizer, top-K flag and representative
RT (fallback exports retain proxy fields). `BFQuantitationAudit` records eligibility
and exclusion reason for each mapped identification segment. `MappedSegments` and
`MappedPeptides` retain the all-selected data. Parameters identify the metric used.

## Presentation (v0.4.6)

The shared figure renderer removes the algorithm subtitle from PNG, SVG, PDF,
preview and batch plots. It uses the BF Recovery legend with ten strict thresholds
shown to one decimal place; good spans the first three bins, fair the next three,
and poor the last four. Detailed and unsupported maps keep a relative MS-area
legend, without Recovery quality labels. The experimental status and metric
definition remain in the app and audit exports. No quantitation changes.

## Unified quantitation (v0.4.7)

### Evidence and reconstruction

The provided Ghidra output `coverage_core_decompiled.c`, in the top-K block
(lines 3321–3450), confirms a strict comparison of a representative-record
float field to `DAT_1801aae34`. Reading the PE file at the corresponding virtual
address gives 4000.0. The field is copied from offset 0x3c of the component record
and is interpreted here as theoretical mass. For a native import without this
field the code uses the identification mass, which is approximate for modified
forms. Confidence conditions and some native ambiguity/fallback semantics remain
only partially reconstructed. No proprietary code or DLL is included.

Explicit SS multi-region IDs are accepted in both Reduced and Non-reduced runs.
The regional signal is added per occurrence rather than per distinct interval;
this addresses the homodimer 2:F1-E13/2:F1-E13. First-chain summary ownership is
unchanged. The 4000 Da limit affects only primary abundance selection, not the
coverage, Recovery color or measured signal. If there are no primary candidates,
the fallback allows length >=5 and mass below the configured maximum (12000 Da
when the mapping mass filter is disabled). The fallback remains provisional.

### Reference validation

From the supplied `4197_6h_reduced_non_reduced.xlsx`, use the two RAW detail
rows for each of the 88 selected IDs, retaining positive MS area only. The
result is 71 non-reduced and 79 reduced components. Tests use these exact
records locally and preserve the four earlier selection-scenario tests.

| RAW | Peaks A/B | Area A/B % | BF abundance A/B % | v0.4.7 A/B % |
|---|---|---|---|---|
| 6h_digest_47 | 38/33 | 64.7/35.3 | 29.92/70.08 | 29.924597/70.075403 |
| with_DTT_6h_digest_49 | 34/45 | 21.7/78.3 | 13.20/86.80 | 13.198130/86.801870 |

Both have 100% sequence coverage for A/B. Compact map contains 19 and 23
regions, respectively. The main color classes are tested. The previous
non-reduced 47-component screenshot fixture is synthetic; its exact selected
source records remain unavailable. General exact BF parity is not established.

The BFStyleRegions export includes the representative mass, mass source,
selection pass and candidate-exclusion reason. BFQuantitationAudit records
interval multiplicity, so duplicate occurrences can be inspected without
confusing them with additional measured components.

### Combined coverage

The separate Combined coverage expander computes a Boolean union of covered
residues from selected RAWs in the same experiment with identical chosen
references. It displays a summary and residue evidence and exports Excel.
It never pools peak counts, MS Area, Recovery or Abundance. Individual maps
and existing batch exports remain separate. The combined view is an app
feature, not a claim about BF behavior without explicit RAW selection.
