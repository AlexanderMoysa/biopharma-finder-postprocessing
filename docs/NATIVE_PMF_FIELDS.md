# Native peptide metadata (v0.4.8)

## Scope

The reader inspects PMF inside `.resultsbpf` or compact core ZIP without reading or changing RAW files. Native layout is validated against BioPharma Finder 5.0.68.8; no Thermo DLL is loaded. Do not assume the same binary layout in other versions. Input dates are intentionally not added to the component model.

## Recovered fields

| Field | Status |
|---|---|
| RT, m/z, charge, MS Area, mono experimental mass, confidence | Existing PMF values |
| Average experimental mass | Float32 at ID-string start -16 |
| RT start / stop | Float32 at ID-string start -54 / -50 |
| Run ASR | Float32 at ID-string end +10 |
| Run ID Type | Validated reconstruction from ASR and adjacent fragment counts; zero ASR with no fragment statistics gives Full (or NoID for blank ID), positive ASR with consistent fragment statistics gives MS2 |
| Overall ID Type | Derived across all imported RAWs for the component |
| Best ASR | Minimum positive run ASR, or 0 when every run ASR is zero; missing run ASR prevents derivation |
| Peptide sequence, modifications, explicit modification sites | Derived from ID and reference sequence |
| Candidate disulfide sites | Separate candidate cysteine field; not a native site or confirmed bond pairing |
| BF ID mass/type | Original numeric label in ID, kept separately (m = mono, a = average) |
| Theoretical monoisotopic mass | Calculated from recognized chemistry, not the native BF field. Unsupported modifications and average-mass IDs are left blank. A positive measured mono mass differing by >100 ppm from calculated mass is treated as unsupported. A missing mono measurement prevents ppm; unsupported modified assignments with no observed mono mass are not guessed. |
| Delta ppm | Calculated from observed mono and calculated theoretical mass (not native BF delta). |
| Missed cleavages | Internal cleavage sites counted for simple C-terminal specificity from method metadata. Other cleavage rules are not guessed. |
| Integration Type, exact site/connectivity, native theoretical mass, native ppm | Not decoded; use a matching original BF CSV for authoritative values |

A record-tail marker and plausible field ranges are required before interpreting the new native fields. Missing ID Type is not NoID. Mass origins, ASR origin, ID-type origin, missed-cleavage origin and calculated ppm origin remain visible and exported. The average mass and ASR are run-specific, not values from a different RAW.

## Validation on private user data

- Previous 4197 combined experiment: 1,694 component/RAW records (847 per RAW), all 1,694 ID types match the original CSV. Average experimental mass matches all 1,694 to export rounding (0.0051 Da tolerance). Derived Best ASR matches all 117 identified component numbers to CSV rounding.
- 6 h experiment: 1,060 component/RAW records, including 186 identified and 874 unidentified. The independent Excel export covers 88 identified component numbers, or 176 component/RAW records. All 176 run ID types, overall ID types, ASR, average experimental mass and RT start/stop match. Derived Best ASR and missed-cleavage counts match all 176 rows. The calculated mass is not assumed to equal BF's original field exactly, especially for disulfide products. Ppm is not calculated when experimental monoisotopic mass is unavailable.
- Native 6 h input, selected confidence >90% and positive area, manually set RAW preparation: 71/79 peaks and abundance A/B 29.92/70.08% (non-reduced) and 13.20/86.80% (reduced). Existing mapping regressions remain intact.

The optional external-fixture tests in `tests/test_v048.py` allow local checks without publishing the proprietary PMF or original Excel. Set `BPF_TEST_CORE_ZIP`, `BPF_TEST_6H_PMF`, `BPF_TEST_6H_PEPTIDE_REFERENCE` for the private references. Without them the corresponding external tests skip.

## Display and export

Every Streamlit table uses a per-table column selector. All columns start visible. Checkboxes and necessary identity keys remain displayed in editable tables. Hidden fields still participate in processing and are preserved in full exports; this is a display setting only.

Mapping uses a white, compact BF-format summary with `Proteins`, `Number of MS Peaks`, `MS Peak Area`, `Sequence Coverage`, `Abundance (mol)` and an `Unidentified` row. The latter counts only selected positive-area unidentified records passing applicable map thresholds (never deselected proteins). The formatted summary uses the denominator of included protein owners plus included unknowns. This is a documented extension of the prior protein-only summary; exact Thermo behavior with selected unknowns has not been validated. `ProteinCoverage` retains its prior numeric calculation, and the `BFStyleSummary` export matches the figure.

Validated on the available insulin examples only. Native field decoding and reconstructed quantitation are research implementations; confirm other versions, proteins, and chemistry independently.
