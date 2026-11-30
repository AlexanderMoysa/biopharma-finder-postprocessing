# v0.4.12 UI helpers — draft only

This branch is based on GitHub main (v0.4.2), not the latest v0.4.11 application archive. Do not install it as v0.4.12. The standalone helpers are not wired into the old app. Main has not been changed.

Standalone tests: `python -m pytest -q draft_v0412` (requires pandas, plotly, pytest). Six tests passed in the local development environment.

Pending integration against the actual v0.4.11 archive:
- Independent per-RAW and overall ID filters; all values selected by default, select all/reset, preserve unavailable values.
- Fullscreen UV-MS tables and chromatograms consistent with existing views.
- Independent RT and intensity ranges, auto/reset, common axes for multi-sample comparisons; display changes must not affect UV-MS mapping or quantitative calculations.
- All integrated peak RTs (three decimals) and existing peak annotations visible; arrange labels in lanes, preserve full peptide and modification text, use leader lines and recalculate layout on resize/zoom. The draft uses fixed-width estimated label boxes and is not browser-verified; no guarantee of collision-free rendering or legend/annotation placement yet.
- Keep Main peptide calculation, existing selection, comparisons and exports unchanged.
- Run the full regression suite and inspect dense plots before releasing.
