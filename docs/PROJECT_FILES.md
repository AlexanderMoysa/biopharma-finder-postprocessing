# Save and open a project

1. Import all BioPharma Finder and UV files. Browser uploads retain names only; use the optional local path input for exact source paths, or enter paths in **Project · Save / Open → Original source paths · provenance** and click **Apply source paths**.
2. Apply pending RAW labels, component/peptide selections, UV exclusions and RT confirmations. Open the analysis/UV–MS pages and choose the desired filters.
3. In **Project · Save / Open**, enter a project name, click **Prepare project archive**, then **Save Project**. If settings change, prepare again. The saved file is local; it is not sent to GitHub. Retain the original native files independently.
4. On another computer (same application version recommended), upload the `.bpfproject` file via **Open saved project** and click **Open Project**. The app checks checksums and reimports embedded analysis sources before replacing the current session. No original paths are accessed.

## Contents

ZIP container with `manifest.json` (format, schema, app version, source names, original paths when available, embedded RAW references, SHA-256 checksums), `state.json` (data-only JSON), and `sources/<index>/<filename>`.

Original BF CSV, Chromeleon UV integration spreadsheet, UV trace text are stored byte-for-byte. Native `.resultsbpf` retains `Experiment.zip` with the original PMF and ExperimentSummary JSON bytes. Compact BF ZIP retains the same two analysis entries. `RawFiles.zip` and all vendor RAW MS payloads are omitted; RAW **paths** are still preserved in original metadata and manifest. This is a portable analysis project, not a replacement for a complete vendor-native `.resultsbpf` with RAW files.

The archive stores applied run labels; component/peptide exclusions; active and remembered keyed filters including ID types, confidence, minimum area, modification/sequence, RAWs, comparison parameters, reference sequences and mapping thresholds; matching overrides; automatic alignment results, applied/confirmed offsets; UV exclusions; table column and manually entered plot axis settings. The results are rebuilt from stored sources. Browser-only zoom/pan, unsaved table edits, generated download caches and scroll position are not retained. If the application version changes, verify the recalculated results. The total archive input limit is 1 GiB; original source capture and archive creation require RAM for the compact analysis data. An old open session must reimport files before saving if its original files were not captured.

## Privacy and validation

Project paths, experiment names and analysis files may contain sensitive laboratory data. Keep archives in authorized local storage. Do not commit them to Git. No executable serialization or pickle is used. SHA-256 checks detect accidental changes; they are not digital signatures or a validated electronic-record/audit-trail system. Only open projects you trust. This remains research software, not validated GxP software.
