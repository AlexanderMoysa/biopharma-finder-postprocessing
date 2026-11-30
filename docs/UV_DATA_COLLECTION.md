# UV–MS data collection (v0.4.9)

Import BioPharma Finder data as before. Under the same Import experiments section, import integration reports (.xls/.xlsx, Integration worksheet) and continuous UV traces (.txt, Chromeleon). Each upload group has its own import and clear buttons. Multiple uploads accumulate in the current Streamlit session; clearing or restarting the session removes these in-memory UV records. Identical byte-for-byte copies are deduplicated. Source data are not changed.

## Data fidelity

Raw UV uses Injection Information / Name; Integration uses Injection Details / Injection Name. Filenames are retained for audit but do not determine sample identity. Raw chromatogram data are tab-delimited; decimal commas, UTF-8 BOM, nonbreaking and narrow nonbreaking thousands spaces are supported. Signed absorbance in mAU and original times in minutes are preserved, including negative values. First Step (s) may be missing. Time ordering and point count, header signal extrema and time limits are checked. XLS files require the new xlrd dependency; XLSX uses openpyxl. Integration columns are located by name rather than fixed row number. One integration block/channel per workbook is supported; multi-block exports require separate files. No UV baseline correction, smoothing, peak reintegration or RT correction is applied.

## Matching

The matching key is the MS (experiment, raw_file) tuple. The comparison uses the MS RAW basename (case insensitive, .raw removed), never BF experiment or Condition. Exact name is preferred; a unique trailing _digits suffix can be accepted as a name candidate. The suffix is not interpreted as a verified injection ID. Preserve preparation, batch and time identifiers; no fuzzy matching. If there are multiple candidate runs, do not auto-assign. One integration report and one trace can be assigned per MS RAW. Conflicting UV records are unassigned and shown individually. Every unmatched MS run or UV file is shown. Manual overrides are available, and conflicting channels or wavelengths are flagged. Same-name automatic candidates still need scientific confirmation, especially for repeated injections. This phase does not automatically equate DTT name variants or join files solely because they share a vial or wavelength.

## Preview and exports

The UV inventory, matched/missing rows, integration table and continuous UV data support column visibility. CSV downloads retain all displayed source fields independent of hidden columns. The UV preview uses all measured points. Alignment status initially remains Not calculated; no inferred lag or peptide assignments are created in this release. UV data and matching are independent of MS mapping filters and do not change the BF coverage/abundance algorithms.

## Reference checks

Two original 24 h TXT exports: 22,800 points each, 214 nm, 0.1 s sampling, header extrema reproduced exactly. Two 6 h XLS reports: 13 and 12 integration peaks, with area totals 102.05129043700585 and 323.7844822024472 mAU min. Integration row parser validated against decoded cells of both originals; direct xlrd end-to-end test not executed in the development environment (dependency unavailable). The test suite contains opt-in real file checks with BPF_TEST_UV_DIR. Do not publish private reference exports.

The 24 h traces do not match the 6 h MS RAW or integration files. Delay cannot be inferred from these mismatched injections. For the next phase obtain a continuous UV trace for the exact 6 h injection and its integration report plus corresponding MS RAW; optionally obtain TIC/BPC or XIC traces for stronger alignment evidence.
