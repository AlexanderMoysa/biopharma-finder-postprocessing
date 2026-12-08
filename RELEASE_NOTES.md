# v0.4.34 — Correct UV replicate plot labeling

- Default UV plot order is retention time, with optional mean-area ordering. Show all matched reference peaks by default for a fresh selection; retain existing selections and provide Select all peaks / Clear plot selection.
- Wrap full labels, explicitly display all ticks with overflow allowance, use automatic margins and offer horizontal / 45° / 90° orientation. Apply the same feature order, preparation title and identification markers to PNG, SVG and HTML exports. Show visible error bars and observed/expected n on bars with incomplete data.
- UV tick annotations are explicitly the reference RAW's main MS ID, not a common identification across replicates. Mark differing or missing matched RAW IDs with an asterisk, show each group's observed RAW IDs in hover, and export a UV_ID_review sheet. Unidentified reference peaks are explicit. Matching, areas, confidence, normalization and statistical algorithms are unchanged.
- Show a replicate-specific description instead of the individual-RAW description in the group/sample modes.

# v0.4.33 — Mapping batch export progress and diagnostics

- Show the number of RAW files and maps before export, synchronous per-RAW coverage and rendering progress, archive size and completion status. Report skipped files and contextual export errors; discard previous prepared archives when analysis inputs or format change.
- Keep full PNG/SVG/PDF export as default; offer PNG-only export with the same full CSV and Excel results. Reuse each rendered coverage figure across formats and construct report tables once. Analytical calculations unchanged.
- An export rendering failure does not expose a partial ZIP as a completed archive.

# v0.4.32 — Chromeleon regional number formatting

- Accept conventional mixed thousands/decimal separators (`1,074.691765`, `1.074,691765`) in UV trace and integration numeric cells without changing the numeric value. Retain decimal comma/dot and space grouping behavior; reject malformed mixed grouping.
- Recognize grouped integer Data Points metadata in the trace header. Single separators in general numeric cells retain the original decimal interpretation; ambiguous integer grouping is not guessed.
- No change to MS/UV mapping, replicate comparisons, SS analysis, or project format.

# v0.4.31 — replicate comparisons

- Retain individual RAW comparison; add Sample means and Group means with equal weighting of independent Sample IDs, absolute or RAW-normalized relative MS area, SD/RSD, contributing and expected n, and reference-group differences.
- Include UV matched peak areas (including the reference RAW) and per-pair non-native SS metrics / SS peptide relative signal. Keep preparations separate. Missing values remain missing, not zero.
- Plot real independent unit values with mean ± SD; export CSV, XLSX, PNG, SVG and HTML on request. Project widget state persists; existing analytical calculations remain unchanged.
- Add Windows Install.bat and Start.bat; Python is still required, VS Code is not.

# v0.4.30 — non-native disulfide statistics

- Classify obligatory non-native SS connectivity, including repeated peptide homodimers, without changing expected bond coverage.
- Separate required specific bonds from possible candidates, with run-level MS and dominant UV statistics, comparison and Excel audit.
- Highlight non-native SS complexes in the existing overlay.

# v0.4.29 — preserve analysis state across workspaces

- Restore and detach persisted analysis widget values from conditional-widget cleanup before rendering any workspace. Live values (including intentional empty selections) take precedence over stored settings.
- Filter and analyze using applied RAW run labels rather than an unapplied editor draft. Apply label edits before navigation; invalidate the previous UV context when labels are applied.
- Provide Reset component filters in the sidebar and distinguish a filtered-out table from missing imported data. Reset does not change sources, applied exclusions, alignment or other settings.
- No analytical algorithm changes; full-page UV/SS isolation and caching remain intact.

# v0.4.28 — reliable peptide tooltip interaction

- Hit-test apex markers and rendered label bounds independently of Plotly hover arbitration; create tooltip DOM before chart initialization.
- Click a peak or label to pin its sequence tooltip; click again, elsewhere in the chart, or press Escape with the chart focused to dismiss. Recompute hit targets after zoom/resize. No change to short labels, chemical annotation or analytical calculations.
- Browser regression exercises actual mouse hover and click inside a sandboxed iframe, including No labels mode. Native Plotly fallback remains text-only on hover.

# v0.4.27 — compact peptide tooltips and analytical methodology

- Preserve short UV labels; hover shows peptide sequence and nonzero MC, modification names/sites and sequence-inferred unique SS links. Ambiguous sites and SS connectivity remain visibly unresolved.
- Plot help with short description and expandable, selectable equations and methodology. No copy/export controls.
- Hide Performance Monitor UI, retain instrumentation and cache. Collapse routine importer notes; keep actual data-quality warnings/errors visible.
- No analytical algorithm or project schema changes.

# v0.4.26 — missed cleavage and extended peptide mapping analysis

- Automatic UV and MS missed-cleavage statistics in Merging UV and MS data, immediately after association charts. Classify UV once using existing Main peptide and configurable minimum dominance (50% default). Separate unclassified, mixed, invalid and excluded observations. Retain all included valid UV areas in denominator.
- MS count is distinct exact BF annotation/sequence/modification/site plus adjacent RT clusters (default existing association gap); aggregate charge-state component areas. Include assigned and unassigned selected positive-area IDs, exclude explicit analytical artifact markers from quantitative pool. Unknown counts and conflicting MC retained; no imputed zero or true molar claim. Report classification coverage and component audit.
- New Missed cleavage annotation mode on the original adaptive UV chromatogram; existing annotation modes unchanged. Statistics and diagnostic tables collapsed by default and rendered on demand, with display-column persistence.
- Per-run UV/MS MC distribution, deltas vs reference, sample means and equal-weight group summaries, available under statistical comparison. Multi-run PTM heatmap uses existing modified/unmodified backbone signal fractions.
- Extended Analysis: digestion specificity flags, supported cleavage-site signal indices, peptide size, dominant composition, UV/MS signal comparison, confirmed RT residuals, mass error provenance, confidence, charge and BF feature map, existing sequence coverage and PTM fraction calculations. Compute only selected section. CSV/XLSX and plot PNG/SVG/HTML downloads prepared on request. No new dependencies.
- Project schema unchanged; new thresholds, annotation mode, expanded table states and analysis choices persist. Retain v0.4.24 caching, optional SS workers and v0.4.25 cysteine selector fix.
- Full browser Streamlit validation requires local installation; missing/unsupported digestion metadata prevents site index inference. MC MS Area is not true molar abundance. See docs/MISSED_CLEAVAGE.md.

# v0.4.25 — dependent cysteine selectors

- Cysteine 2 excludes the currently selected Cysteine 1, in addition to sites already paired. Invalid saved selections are cleared before rendering; valid selections are retained. Removing a bond makes both sites available again. No changes to analysis, performance or project format.

# v0.4.24 — performance and SS editing

- Isolate the full-page UV and SS workspaces from the main analysis; only the selected main analysis section executes. Main sections now use a radio selector instead of eager Streamlit tabs.
- SS edits only change the expected-bond definition. No paired analysis until the definition is confirmed and Run Disulfide Mapping is requested. Cache completed results and reuse unchanged UV mappings.
- Export buttons prepare Excel/CSV/images/HTML only on request, then offer a download. Batch ZIPs and projects remain explicit preparation operations.
- Session-local bounded result cache (128 MiB / 48 entries), keyed by full input values. Performance monitor reports server timings and hits; no scientific data are cached on disk or saved as cache bytes in the project.
- Optional two-process SS analysis of independent uncached NR/R pairs, serial by default. Windows-compatible spawn context; no worker touches Streamlit state. Serial fallback if the process pool cannot start.
- Import / alignment tools, component editor and original CSV audit can be hidden when not needed. Keep applied filters and Displayed columns in the saved project.
- Cache figure preparation and adaptive HTML; retain full-resolution UV traces, not downsampled. Browser transfer/rendering is not timed by the server monitor.
- No analytical algorithm changes. Full interactive Streamlit and Windows worker startup still require local verification.

# v0.4.23 — manual disulfide mapping and section navigation

- Color-coded functional section frames and headings, without changing analytical data.
- New full-page Disulfide Mapping workspace, manual expected cysteine pairs with confirmation, reference sequence verification, paired Reduced/Non-reduced RAW selection from the same BF experiment, independent confidence and applied-exclusion scope.
- Existing BF SS annotations only. Enumerates occurrence-level candidate bonds with connected peptide complexes; distinguishes unique inference, native-compatible ambiguity, non-native and repeated/intermolecular possibilities. Does not claim MS/MS site localization or infer new IDs. Bounded enumeration; complex cases remain unresolved.
- Search for exact constituent sequence regions in Reduced BF output, without RT matching across preparations. Report residual SS IDs, measured mass balance for unmodified parents, per-pair coverage, signal and UV statistics; exact-ID multi-sample SS signal matrix. Missing observations remain explicit.
- Confirmed UV alignments support existing integrated peak associations and original dual-trace overlay with adaptive labels, HTML/PNG/SVG export. MS-only analysis works without UV. Expected structures, analysis choices and displayed columns persist in .bpfproject, no schema bump.

# v0.4.22 — measured, responsive chromatogram labels

- Default interactive labelled UV chromatograms and exported HTML use the actual rotated Plotly SVG annotation bounds and current axis pixel lengths. Priority remains descending measured UV intensity. Keep the apex + 10 mAU position whenever it fits; search at one-pixel increments within ±20 px horizontally and +15 px vertically. Reject overlapping text, crossing leader lines, and label placement on the UV trace. Only displaced labels get a line. Compact RT-only or omitted labels are counted; data are preserved.
- Recompute on Plotly axis changes, zoom/reset, viewport resize and fullscreen. The embedded offline HTML uses SVG line traces rather than WebGL for browser compatibility, preserving every signal point. No additional libraries or online services. Native Plotly view remains available as a fixed-size fallback, including its original fullscreen control. Fullscreen in the adaptive iframe depends on host permissions. Standalone HTML also has fullscreen.
- PNG/SVG/PDF static exports use actual Matplotlib text extents and the same reduced search limits, not browser measurements. Manual axes, original data, project format, Main peptide, UV-first matching, MS integration review and statistics are unchanged. The native fallback preference is saved with the existing project state.
- Optional Chromium regression checks measure rendered text boxes after zoom and resize; Streamlit end-to-end rendering still needs verification on the installed environment.

# v0.4.21 — UV-first profile comparison

- Primary one-to-one UV RT matching, preserving elution order and independent of MS ID; adjustable tolerances and manual correspondence. Original and recalculated relative UV areas retained, including unmatched peaks; no imputed UV area.
- Independent BF composition comparison; exact existing BF main ID plus corrected MS RT for missing UV integration checks, in both directions. No RAW MS reading or new identifications.
- Dedicated statistical and integration review panels, merged exports, per-sample and per-group descriptive statistics, new settings saved in existing project format. No change to Main peptide, UV–MS mapping, alignment or chromatogram labels.

# v0.4.20 — priority-based chromatogram labels

- Process peaks by descending measured UV intensity at their integrated RT. The preferred position remains apex + 10 mAU; only labels needing displacement get a thin line back to the original apex. A bounded nearest-position search (48 px horizontal / 24 px upward at design size) rejects overlapping label boxes, leader intersections, and label placement over the UV trace. Long IDs may wrap; if no safe placement exists, show RT only or omit that visual label, with counts reported. All data, markers, and tables remain unchanged.
- Automatic intensity headroom is bounded and does not grow the plot by stacking annotations. Manual ranges are unchanged. Static PNG/SVG/PDF exports and interactive charts use the same placement algorithm. Native Plotly zoom/resizing does not recompute the layout; manual RT/intensity range changes rebuild it. Font metrics and interactive viewport size are estimates; overlap prevention is not guaranteed at all responsive sizes. No new dependencies, analytical or project-format changes.
- Chromium SVG-trace synthetic check at 1200 px figure width: 22 of 24 labels placed, no text bounding-box overlaps. WebGL and complete Streamlit UI were unavailable for this check.

# v0.4.19 — exact horizontal peak label alignment

- All RT and peptide annotations are centered at the integrated UV RT, with zero horizontal offset. Base height remains measured UV signal + 10 mAU; only upward offsets are allowed to avoid label collisions. Automatic intensity mode reserves additional space when needed; exact manual axis ranges are preserved. Very dense labels may still require RT zoom or additional manual intensity headroom.
- Applies to UV preview, RT alignment and UV–MS mapped figures including PNG/SVG/PDF/HTML exports. No changes to mapping calculations, MS group coordinates or project persistence.

# v0.4.18 — portable projects and vertical peak labels

- Save and reopen a data-only `.bpfproject` ZIP containing original imported BF CSV, UV integration spreadsheets and raw UV text traces. Native BF inputs are compacted to their exact PMF and ExperimentSummary JSON, retaining the `.resultsbpf` name and Experiment.zip wrapper; no embedded MS RAW files are copied. Source paths and original BF RAW path references are recorded. The archive is for this application, not a full native Thermo backup.
- Applied RAW labels, component/peptide selection, independent ID filters, comparison settings, sequence mapping settings, confirmed delays, UV matching and exclusions, and manual axes are serialized as JSON; no pickle. Input bytes and state checksums are verified on open, which uses only embedded files. Browser upload paths must be entered manually or supplied via local-path import.
- Restore RT and peptide identification at UV apex + 10 mAU in data coordinates. Vertical labels use arrowless layout; remove the duplicate peptide list inside the figure. Preserve detailed mapping tables and hover. Manual ranges remain exact; crowded labels may need RT zoom.
- User project archives are local and ignored by Git. Never publish project archives or experimental files.
- Native Streamlit UI end-to-end testing remains required. Browser-only Plotly rendering checked on synthetic data.

# v0.4.17 — UV–MS mapping window and scrolling

The mapping button now opens a normal wide-page workspace; Compact window opens a native Streamlit modal with a scrollable content container, and Back to analysis returns to the main page. The custom dialog max-height/width CSS was removed. The main widget tree stays mounted to preserve filter and selection state. Mapping calculations, statistics, chromatograms and exports are unchanged. Table and chart native fullscreen remains available. Switching mode does not apply pending UV exclusion edits; use Apply UV peak exclusions first. Browser verification of the full Streamlit flow is still required.

# v0.4.16 — MS association and chromatogram readability

Selected-only MS group and component audits; group gap is configurable, mixed groups distinct, positive finite MS Area counted once per component (including missing RT), no alignment threshold. Peptide keys beneath the UV trace in interactive and static figures; RT labels without leader lines; alignment UV markers use measured trace signal, and automatic MS axis zero aligns with UV zero when visible. Native fullscreen retained; scoped wide dialog styling requires browser verification.

# v0.4.15 — native fullscreen and alignment markers

Remove custom fullscreen checkbox and CSS. Use native table/Plotly fullscreen. Restore v0.4.11 automatic axis scaling in RT alignment; original MS markers use original RT, corrected markers use RT minus delay, both on MS group area axis. Explicit blue crosses and red filled circles. No additional markers on plain UV preview. Manual ranges and RT annotations retained.

# v0.4.14 — chromatogram hotfix

Restore v0.4.11 peak-relative annotations and white plot backgrounds. No global annotation lanes. Manual axes, fullscreen, independent ID filters, and scientific calculations retained. Dense plots may require RT zoom. Labels outside manual viewport are omitted from display only.

# v0.4.12 — UV–MS display improvements

Based on the full supplied v0.4.11 source archive. Existing UV–MS mapping, alignment, main-peptide selection, quantitative calculations, and experimental source readers are unchanged.

- Independent `ID Type (per RAW)` and `ID Type (overall BF experiment)` filters; select all / clear; AND logic; Both retained only as a distinct source value; unavailable not treated as NoID.
- Explicit full-window expansion for UV tables and chromatograms; native widget controls remain available. Full-window CSS needs browser verification on the installed Streamlit version.
- Independent RT and intensity manual limits, auto and reset; separate MS-group area limits in RT alignment; common-axis comparison for compatible UV traces.
- Integrated peak RT labels (3 decimals) and peptide/modification labels in distinct vertical lanes. Long labels wrap without truncating; manual RT limits rebuild the layout. Very dense plots grow in height. Native zoom may clip labels horizontally at the view boundary; manual range settings are preferred for exports.
- Mapping PNG/SVG/HTML exports honor manual range settings. Batch exports retain full ranges.
- Restored documented 1 GiB Streamlit upload limit in `.streamlit/config.toml` (missing from the supplied v0.4.11 ZIP).

## Checks

`python -m pytest -q -rs`: 123 passed, 8 skipped (optional original experimental reference files unavailable in this environment). Python compilation passed. Streamlit was not installed in the build environment; interactive browser testing remains necessary. This application is an experimental research tool, not validated for GxP quantitative use.

## GitHub

The existing main branch was found at v0.4.2, not v0.4.11. The build container cannot resolve github.com and cannot directly push this local source archive. `publish_release.ps1` publishes a new non-force-pushed branch from current main with the complete updated application. Experimental reference CSV fixtures are omitted by default from the public publication; include them only after reviewing disclosure authorization. The local ZIP contains the original fixtures for testing. The script has not been executed against GitHub from this environment.
