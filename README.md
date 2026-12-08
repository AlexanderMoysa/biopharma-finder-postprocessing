# BioPharma Finder Post-processing

**Version 0.4.34** — readable UV replicate plot labels ordered by retention time, preparation-specific titles, all-peak selection, orientation controls and reference-ID discrepancy audit. Quantitative results unchanged.

**Version 0.4.33** — visible RAW-by-RAW sequence coverage ZIP export progress, completion and errors; optional PNG-only batch export with all tables. Full-format default retained.

**Version 0.4.32** — support strictly grouped US and European Chromeleon numeric formats for UV TXT and integration text cells. Retains v0.4.31 features: hierarchical sample/group comparisons for MS, UV and disulfide replicates, relative MS area per RAW, observed points and Mean ± SD plots, complete comparison workbook. Windows double-click installation/start launchers. See [Replicate comparison](docs/REPLICATE_COMPARISON.md).

**Version 0.4.30** — non-native disulfide evidence, dominant UV attribution and multi-experiment comparison. See [Non-native SS statistics](docs/NON_NATIVE_SS.md).

**Version 0.4.29** — retain component filters and table settings across workspace navigation; use applied RAW labels consistently. Reset component filters without re-importing data or removing exclusions.

**Version 0.4.28** — reliable peptide sequence hover and click-to-pin within adaptive UV chromatograms, including exported HTML. Retains compact v0.4.27 PTM/SS tooltips, plot methodology, and quiet interface. See [Tooltips and methodology](docs/TOOLTIPS_AND_METHODOLOGY.md).

**Version 0.4.26** — automatic UV and MS Missed Cleavage Statistics, dominant-ID UV classification, MC annotation mode, reference/replicate comparisons, lazy collapsible tables, and on-demand Extended Analysis. See [Missed cleavage and extended analysis](docs/MISSED_CLEAVAGE.md). Existing UV–MS mapping and SS calculation algorithms unchanged.

**Version 0.4.25** — dependent cysteine selectors for manual SS editing; retains on-demand exports, isolated full-page workspaces, session-local calculation caching, optional two-process SS pair analysis and performance monitor. See [Performance](docs/PERFORMANCE.md) and [Disulfide Mapping](docs/DISULFIDE_MAPPING.md). Scientific calculation algorithms and source data are unchanged.

**Version 0.4.20** — highest-UV-apex-first local peak label placement; nearby collision-free positions, short noncrossing leader lines for shifted labels, bounded headroom and RT-only fallback. All analytical data retained.

**Version 0.4.19** — strict UV RT anchoring for all chromatogram labels; no horizontal shifts in interactive or static plots. Crowded labels may move upward only.

**Version 0.4.18** — portable Save/Open Project archives (`.bpfproject`), complete imported analysis sources without embedded MS RAW payloads, original path registry, applied filters and selections, confirmed alignment, vertical peak annotations at UV apex + 10 mAU. See [Project files](docs/PROJECT_FILES.md).

**Version 0.4.17** — UV–MS mapping opens as a scrollable full-page workspace; switch to a native compact dialog or back to analysis. No custom modal geometry. Existing filters, selection, calculations and exports retained.

**Version 0.4.16** — selected MS association by RT group/component count and component MS Area; arrowless RT labels, independent peptide key, zero-aligned dual axes, and wider UV–MS dialog.

**Version 0.4.15** — native fullscreen only; restore v0.4.11 RT-alignment autoscaling and original/corrected MS marker coordinates and distinguishable colors. Plain UV preview has RT labels but no extra colored marker series.

**Version 0.4.14** — restores compact v0.4.11 chromatogram style with apex-anchored RT labels, white plot on dark UI, retaining v0.4.12 controls.

**Version 0.4.12** — independent per-RAW and overall ID filters, expandable tables/chromatograms, manual RT and intensity limits, common-axis UV overlay, and RT/peptide labels in separate vertical lanes. Display settings do not alter mapping or calculations.

**Version 0.4.11** — selected-peptide UV–MS mapping dialog, per-peak summary and detailed component associations, unassigned MS audit, annotated UV chromatograms, UV peak exclusions and recalculated area, statistics, reference-based multi-sample UV comparison, CSV/Excel/figure/batch exports. See [UV–MS mapping](docs/UV_MS_MAPPING.md). Existing BF Mapping quantitation and alignment are unchanged.

**Version 0.4.10** — automatic UV–MS constant RT offset estimation, editable per-RAW delay, overlay, manual landmark selection and confirmation, and CSV audit. See [UV–MS alignment](docs/UV_MS_ALIGNMENT.md) and [UV data collection](docs/UV_DATA_COLLECTION.md). Existing BF Mapping quantitation is unchanged.

**Version 0.4.7** — unified Reduced/Non-reduced BF-style Recovery and Abundance reconstruction, including residual disulfides and repeated linked intervals. Matches displayed Thermo abundance for four selection scenarios of the original Reduced run and both RAWs of the separate 6 h experiment. Includes qualitative combined coverage. See [quantitation notes](docs/BF_STYLE_MAPPING.md).

**Retained from 0.4.1–0.4.2:** fixes missing BioPharma Finder CSV metadata. Import a matching PMF/.resultsbpf **together with** its original CSV: strict component, identification and signal checks prevent double-counting, preserve precise PMF measurements, and enrich ID Type (`Full` / `MS2` / `NoID`; overall `Both`), Δ ppm, Site, Best ASR, theoretical/average masses, missed cleavages, integration metadata and BF condition fields. The **entire original 43-column CSV** is retained in separate audit sheets and downloads. The selected-only per-RAW Mapping workflow from v0.4.0 is unchanged.

A modular, **local web application** for Thermo BioPharma Finder peptide mapping results. Import multiple peptide `.resultsbpf` archives (or compact PMF ZIPs or original BF CSV exports), retain **each RAW run separately**, filter identified and unidentified components, compare peptide areas, and export tables and figures.

> **Experimental research tool, not validated for GxP / quantitative use.** Native PMF structure has only been independently validated against a CSV for one BioPharma Finder 5.0.68.8 experiment. Verify every new file type/version against its original BioPharma Finder output.

## Quick start — Windows / VS Code

Install [Python 3.11+](https://www.python.org/), then open the project folder in VS Code and run in PowerShell:

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[test]"
streamlit run src/bpf_postprocess/ui/app.py
```

If `py -3.13` is not available, use `python -m venv .venv` instead. The app will open at `http://localhost:8501`. `.streamlit/config.toml` raises the upload limit to 1 GiB so original >200 MiB `.resultsbpf` exports can be selected. For faster uploads and lower memory use, a compact experiment ZIP without `RawFiles.zip` is recommended when available.

## Inputs

- **Native `.resultsbpf`**: inner `Experiment.zip` → `ExperimentSummary.json` + `.pmf`. Embedded `RawFiles.zip` is **not** extracted/read; the native reader scans the PMF's component records and run boundaries.
- **Compact PMF ZIP**: `ExperimentSummary.json` + `.pmf`, useful for testing without Thermo RAW data.
- **Original BF `.csv`**: supports *multiple* `MS Area:<raw>.raw` columns; other run-specific fields are normalized into individual rows. CSV provides direct `Mod`, `Site`, `Positions`, `Peptide Sequence`. In v0.3.0 the PMF importer reconstructs the peptide sequence, positions, chain name, and modification labels from the ID annotation and the embedded protein sequences. These were checked against the 4197 CSV (234/234 matched for sequence and Mod). **Disulfide connectivity and all site annotations cannot be reliably recovered from the ID string** and may remain blank; prefer CSV for complete native site assignments.

**BF source fidelity (v0.4.1):** BioPharma Finder CSV has both experiment-wide `ID Type` (`Both` possible) and independent `ID Type:<RAW>` (`Full`, `MS2`, `NoID`). `∆ ppm:<RAW>` also differs by injection. Both fields are preserved separately. As of v0.4.8, validated PMF layouts expose run-specific ID Type and derived ppm values; exact native theoretical mass and original BF ppm remain unconfirmed. `Unavailable (not decoded)` is **not** `NoID`. To recover original BF metadata not yet decoded, upload the experiment's **matching CSV at the same time as its PMF**. Alternatively import CSV alone. The app validates keys, exact ID text, and numerical agreement before merging the two files, preserves PMF measurement precision, and rejects mismatched/duplicate sources instead of guessing. Filename copies such as `4197_combined(1).csv` are recognized as the original experiment name.

**Original source audit:** Each original BF CSV table is retained with all column names and cell text unchanged, including dynamic condition-specific Ratio, Max/Min Cond., Avg MS Area and `%CV`. View/download it under **Original BioPharma Finder CSV · all source columns (audit)** and in the full report workbook's `BF_<experiment>` sheets. These original-source sheets are intentionally unfiltered; analytical selections are reflected only in derived sheets. See [source-column mapping and safety notes](docs/BF_CSV_FIELDS.md).

A single experiment can contain many RAW runs (for example, reduced and non-reduced injections). The interface initially infers `Reduced` only when explicitly indicated by filename; set the other preparation labels manually in the editable RAW run table.

## Modules / pages (v0.4.7)

- **ID Type filter and displays (v0.3.3)**: Sidebar multiselect `ID Type (per RAW)` defaults to **all** categories and combines with Confidence (%) and Minimum MS Area. Component Explorer shows `id_type` and `id_type_overall`; peptide and multi-sample comparisons show ID Type for every RAW, preserving multiple different types as an explicit list where peptide components are summed. Modifications, relative PTM area fractions, unknown-component summaries and Excel exports retain the corresponding types. Export Report includes an `IDTypeSummary` sheet.
- **Component Explorer**: shows BF `ID Type` (per RAW and overall), run-specific Δ ppm, Best ASR, theoretical/average mass, missed cleavages, BF ratio/conditions, average area and %CV, integration type and comments when CSV is supplied. All rows start checked; uncheck individual component/RUN records and click **Apply selection** to exclude them from downstream analysis. Selection persists across filters. Select/Deselect All visible controls are provided. Set a minimum `confidence_pct` in the sidebar. A positive threshold excludes missing-confidence/unidentified records.
- **Experiment/RAW metadata**: edit Sample ID, Group (DS, DP, stressed, control), Preparation and Replicate labels.
- **RAW comparison configuration**: choose one reference RAW run and manually select any number of comparison RAW files. By default only RAW runs with the same `Preparation` label (Reduced / Non-reduced / Other / Unspecified) are eligible. Set missing preparation labels before comparison. This comparison-specific selection does not remove runs from Component Explorer or Modifications.
- **Peptide comparison**: per-feature annotated matrix with peptide sequence, modification, site, positions, protein and **MS Area, dominant-peak RT (min), component count, Δ ppm, Best ASR, experimental/theoretical mass, missed cleavages and ID Type (overall/per RAW) for each selected RAW**. Areas of multiple components with the exact same BF identification are summed. RT/charge/mz/confidence in aggregated comparisons refer to the highest-area component in that RAW, never an invented averaged peak. If the summed area is zero, dominant RT and other measurements are blank. A separate downloadable **Individual components** table preserves *all* component RT, m/z, charge, mass, confidence, site, source/annotation fields and areas. Downloadable figures (PNG/SVG/HTML) remain available.
- **Multi-sample**: an explicitly selected RAW reference compared only with the **manually chosen RAW runs of the same preparation**, fold/percent changes (undefined if reference area is 0/missing). The reference comparison table includes peptide annotation and separately labelled run-specific representative RT, m/z, charge, mass, confidence, component count and area. Heatmap PNG/SVG/HTML and grouped plots use the same chosen run subset; no automatic reduced/non-reduced mixing.
- **Replicate statistics**: one aggregated peptide area per RAW run; n, mean, sample SD and %RSD grouped by Sample ID or user-assigned Group and preparation. With n=1, SD and %RSD are undefined.
- **Modification analysis**: BF modification labels, exploratory relative MS-area percentage for a selected modification among *unmodified + selected target PTMs of the same peptide backbone*. A missing unmodified reference returns blank, not 100%. This is not site occupancy and is not corrected for ionization efficiency.
- **Unidentified components**: kept separate; no cross-experiment matching by Component No.
- **Selection in every analysis tab (v0.3.2)**: use the **Use in analysis** checkbox at the start of each peptide matrix, RAW-labeled comparison, modification peptide inventory or export selection grid; click **Apply peptide selection**. All peptides are checked by default. The exclusion is keyed to full BF peptide identification and applies to every RAW and all tabs, including plots and selected-result exports. The editor retains unchecked rows so they can be checked again. **Unidentified** has no peptide ID, so it provides independent RAW/component checkboxes. All controls also offer **Select all visible** / **Deselect all visible**. Peptide selection is in addition to Component Explorer row selection.
- **Downloads**: selected analytical tables and full workbook explicitly as CSV/Excel; each original BF CSV is independently downloadable with all its original fields and included in the full Excel report. Charts as PNG/SVG/HTML where available. `SelectedComponents` contains only chosen peptides/components; `VisibleComponents` and `PeptideSelection` are audit sheets that intentionally include filtered-out items with selection metadata for reproducibility.

The reference and comparator controls appear in **section 3 (Choose RAW files for peptide comparison)** above the analysis tabs. The first comparison table and the heatmap reflect only those RAW files. If the run's preparation shows `Unspecified`, edit it in **section 1** and click Apply RAW run labels. For peptide comparability, also verify protein identity and digestion/BF analysis method.

For component equivalence between experiments, peptide comparisons use an exact identification key across native PMF and CSV, assuming samples share a compatible protein and BioPharma Finder processing method. **No automated deconvolution, unidentified alignment, automatic response normalization, or modification occupancy interpretation.**

## Sequence Coverage Map — selected peptides ONLY (v0.4.0)

The **Peptide comparison** and **Multi-sample** checkbox areas now have a green rounded border. Under each highlighted table, click **Mapping · selected peptides** to open a separate modal. **First click Apply peptide selection** after unchecking peptides. The map is built independently for each RAW in the global filter scope, including Reduced and Non-reduced RAWs, using only **applied** component-level and peptide-level selections. An unselected peptide is never reintroduced, even if it was present in the original BF export. An empty selection yields 0% coverage.

The map shows the complete protein/chains, numbered amino acids, color-coded overlapping peptide bars and RT labels, per-chain sequence coverage percentages, selected component peak/area summary, and exports in **PNG / SVG / PDF / CSV / XLSX**. A ZIP can export separate maps/results for multiple filtered RAWs. PMF provides full reference sequences; original CSV can seed reference sequences from positional peptide identifications, but the user must verify inferred sequence completeness. This inferred reference *does not supply* coverage evidence.

**Scope of quantitation:** compact mode uses reconstructed Recovery and Abundance for verified, single-region Reduced runs and experimentally for supported Non-reduced disulfide-linked runs. Unsupported or unverified runs retain a labeled MS-area proxy and N/A abundance. This is not validated as a general Thermo-equivalent or calibrated molar quantitation method. See [complete mapping design, calculations, limitations and Thermo documentation](docs/SEQUENCE_COVERAGE.md).

## Updating a downloaded ZIP project

The initial folder downloaded as ZIP does not contain Git history. Download the updated ZIP from GitHub **Code → Download ZIP** and replace the older project folder, then run `.\.venv\Scripts\python.exe -m pip install -e ".[test]"` after creating a venv if needed. For subsequent updates, prefer cloning the repository with `git clone https://github.com/AlexanderMoysa/biopharma-finder-postprocessing.git` and `git pull` in the project folder.

## Command-line import

```powershell
bpf-postprocess "C:\path\experiment_1.resultsbpf" "C:\path\experiment_2.csv" --out outputs
```

For a **new** PMF dataset, validate the reader against BioPharma Finder's own CSV export before interpreting results:

```powershell
bpf-validate-pmf "C:\path\experiment.resultsbpf" "C:\path\experiment.csv" --out outputs\pmf_validation.json
```

Emits `components.csv` (one row per RAW/component), `runs.csv`, `experiments.json`, and warnings. Run in the same Python virtual environment as the app.

## Repository layout

```
src/bpf_postprocess/
  importers/    # native nested ZIP + PMF binary parser, CSV parser, file dispatch
  model.py      # normalized long-form component/run schema
  processing/   # filters, peptide comparison, modifications, unidentified
  reports/      # downloadable CSV / XLSX / PNG / SVG
  ui/app.py     # Streamlit UI (no business logic inside importers)
  cli.py        # reproducible batch export
tests/          # synthetic unit tests; optional local instrument fixture
.github/workflows/tests.yml
```

## Validation and privacy

- Run `pytest -q` (or `BPF_TEST_CORE_ZIP=/path/to/core.zip pytest -q` on Linux/macOS for optional native fixture; Windows can set `$env:BPF_TEST_CORE_ZIP="..."`).
- Use original BF CSV as reference when bringing in a new PMF format, instrument processing method or BF version.
- `.resultsbpf`, `.pmf`, `.raw`, experiment exports, and real datasets are excluded from Git by `.gitignore`. Do not commit confidential lab data.
- The Streamlit app runs locally and has no network/API integration. Dependencies need normal pip access during installation.

See [Russian quick start](docs/GETTING_STARTED_RU.md), [roadmap](docs/ROADMAP.md), and [architecture](docs/ARCHITECTURE.md) for the data contract and known limitations.

### v0.3.1 — RAW-labeled multi-sample comparison

The primary **Multi-sample & replicates** table is now one row per identified peptide.
Every quantitative column includes the exact `Experiment / RAW filename`, and the
reference metrics carry `[REFERENCE]`. Each selected comparator has its own
`MS Area`, `RT`, `component count`, `Delta MS Area`, `Fold`, and `Change (%)` columns.
This applies to 2, 3, or more RAW runs without mixing reduced and non-reduced
preparations. The original long-form detailed comparison remains available in
a collapsible section and both forms are included in Excel/CSV exports.
Missing peptide signals remain blank (NaN), not assumed to be zero.

## BF-style compact coverage (v0.4.7)

Open **Mapping · selected peptides** and choose **BF-style compact** (default) or
**Detailed**. Apply component and peptide selections first. Set Preparation to Reduced or Non-reduced
and verify the full reference sequences. To compare against a BF User Defined map,
set the additional mapping filters to zero. The existing optional signal/overlap
filters are still legacy MS-area proxies, not BF Recovery thresholds.

- **Compact:** eligible signals grouped by chain and interval; color is the
  regional signal divided by its chain's self-weighted mean, times 100.
  RT uses the strongest eligible individual component. Lane order prioritizes
  leftmost positions and longest intervals at each start. Ten recovery color bins.
- **Abundance (mol):** top-K eligible regional signals (K = min(8, 2 + floor(L/150))),
  primary selection length >5 or full-chain span and representative mass <4000 Da,
  fallback length >=5 and map maximum mass (12000 Da when disabled); mean of chosen
  signals normalized across chains. Full linked-complex area is credited per mapped
  interval occurrence, including repeats in homodimers. Quantitation is supported
  for explicit SS identifications regardless of Reduced/Non-reduced label.
  Matches four earlier Reduced selection scenarios and the 6 h pair to displayed precision;
  remains a research reconstruction, not a calibrated molar measurement.
- **Proteins to map:** Select all / Select targets / Clear. Recognized digestion enzymes
  and auxiliary protein names (including GluC) default to excluded; unknown names are
  retained. Protein numbers remain original BF indices. Protein selection is local to mapping.
- **Summary:** credit each component once to the first chain in its BF identification,
  including disulfide-linked components. Full selected-partner regional signals remain
  available for Coverage, Recovery and experimental Abundance. Unselected owners are
  excluded from the summary rather than reassigned. Percentages use selected owners only.
- **Detailed:** all selected mapped identifications with the legacy area color proxy.
  Counts, areas and sequence coverage continue to use all selected mapped components.
- **Exports:** ProteinCoverage, BFStyleRegions, BFQuantitationAudit, MappedPeptides,
  MappedSegments, Residues, Parameters and Warnings. Both plot styles are exported
  in batch ZIP. Excluded adducts remain in the original detailed component data.
- **Fallback:** N/A Abundance and clearly marked area-proxy colors for ambiguous or
  unsupported linked assignments, unverified references or absent eligible signal.
  Summary counts/areas use first-chain ownership.
  General Non-reduced Abundance and exact numeric Recovery across other samples remain unvalidated. The two technical figure
  footnotes are removed; details remain in Excel and UI.

No Thermo DLLs, binaries or decompiled source are included. See
[validation and limitations](docs/BF_STYLE_MAPPING.md).

### v0.4.6 — presentation-only update

- Both Mapping buttons have a locally drawn protein-ribbon icon instead of the DNA emoji.
- The exported map and its preview omit technical algorithm subtitles and footnotes.
- Reconstructed Recovery maps use the BF legend title, one-decimal thresholds and
  good / fair / poor group labels (3 / 3 / 4 bins). Detailed and unsupported maps
  explicitly identify relative MS-area colors rather than claiming BF Recovery.
- Quantitation, selection, lane placement, all summary values and audit exports are unchanged.
  Non-reduced Abundance remains experimental; technical status is retained in the UI and Excel.

### v0.4.7 — quantitative update

- Removed the preparation-dependent rejection of explicit disulfide-linked IDs.
- Primary abundance candidate limit: representative mass strictly below 4000 Da.
  The native field is interpreted as theoretical mass; when unavailable, use the mass in the ID.
  This does not remove intact complexes from Recovery or measured summary.
- Count repeated linked interval occurrences in regional signals, but count measured peaks/area once.
- Added separate qualitative combined coverage for selected RAWs of one experiment; no pooling of quantitative measurements.
- Private 6 h workbook-derived regression fixture: 71 non-reduced and 79 reduced positive-area component records.
  Do not publish private fixtures in the public repository.
- Previous v0.4.6 presentation retained.


### v0.4.8 — native peptide metadata and table controls

- All tables have a `Displayed columns` popover, with all columns initially visible. Column selection does not modify any calculations or full exports. Selection checkboxes and RAW keys needed for editing stay visible.
- BF-style Mapping summary uses exact BF column titles, single-decimal peak area and coverage, four significant digits for abundance, and an actual selected Unidentified row. The numeric `ProteinCoverage` audit is retained; the formatted `BFStyleSummary` is added to Mapping Excel/CSV.
- Native PMF: decoded average experimental mass, run ASR and RT bounds. ID Type and Best ASR reconstructed from validated run fields. Calculated theoretical monoisotopic mass, ppm and missed cleavage counts have explicit origin columns; unsupported cases remain missing. Candidate disulfide sites are not confirmed connectivity. No date fields added.
- Continue to validate original BF CSV annotations, especially integration type and exact site, for regulated use. See [native import notes](docs/NATIVE_PMF_FIELDS.md).

### v0.4.9 — UV data collection

- Independent multi-file uploaders for UV integration (.xls/.xlsx) and UV trace (.txt).
- Internal injection names, full-precision values, and one-to-one MS RAW matching.
- Missing/ambiguous/conflicting inputs are visible; manual matching is supported.
- Raw UV chromatogram preview, selectable table columns, and full CSV export.
- No delay estimation or peptide assignment yet.
