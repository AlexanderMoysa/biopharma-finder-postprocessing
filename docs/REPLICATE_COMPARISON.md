# Replicate comparison (v0.4.31)

Apply RAW run labels first. For three independently prepared replicates from batch 5349, use three distinct Sample IDs (e.g. 5349-1, 5349-2, 5349-3), Group 5349, and Replicate labels 1, 2, 3. Use the same Sample ID for repeated injections of the same preparation. Repeat for batch 5350. Reduced and Non-reduced are kept separate. The Replicate field is descriptive, not a grouping key.

In **Multi-sample & replicates**, choose all six compatible RAWs (reference plus five comparison runs), select **Group means** and **Relative MS Area (%)**, then select reference group 5349 or 5350. Sample means compares individual Sample IDs. Individual RAW files retains the original table and run-weighted statistics. The original peptide-selection editor can be opened in either new mode.

In **Merging UV and MS data → Multi-sample UV comparison → Statistical comparison with reference**, open Replicate-level UV comparison and choose Sample means or Group means. Reference RAW anchors RT matching; reference group controls mean differences. Missing or ambiguous target matches are not imputed. Reference peak labels include the reference RT and main peptide. The entire included valid UV area within each RAW is the denominator, not only matched peaks.

In **Disulfide Mapping**, select compatible experiments/pairs and run mapping first. Replicate-level disulfide comparison summarizes each successfully analyzed pair using its Non-reduced RAW's Sample ID and Group. It compares non-native SS signal metrics or relative MS area of full SS IDs (all RT groups of one ID summed). SS selection still supports one NR/R pair per BF experiment. If Reduced and Non-reduced metadata differ, a warning is shown. UV fractions require confirmed alignment.

## Calculation

Relative MS Area (%) = 100 × sum of selected finite nonnegative component areas for the full BF ID / sum of selected identified finite nonnegative areas in that RAW. NoID, invalid and negative areas are excluded. Explicit measured zero stays zero; no ID or invalid value remains missing. Total zero makes relative area unavailable. Applied component and peptide selections change the denominator. This is relative detected signal, not molar abundance or absolute recovery.

Sample means: average finite measurements of the same Sample ID and Group over selected RAWs. Group means: first calculate each Sample ID's mean, then average the sample means with equal weight. Missing Group labels are excluded from Group means. Never combine different preparations.

Mean = sum(x)/n. SD = sqrt(sum((x-mean)^2)/(n-1)); RSD (%) = 100 × SD / abs(mean). SD/RSD undefined at n=1; RSD undefined at zero mean. n_expected counts the selected independent units (RAWs for Sample means; Sample IDs for Group means). n counts units contributing a finite value. n_runs and n_expected_runs show finite/selected RAW counts; positive_run_pct describes strictly positive values, not a validated detection criterion. Missing data can bias observed-only means; do not conclude absence or equivalence based on these summaries.

Delta mean = target mean − reference mean (percentage points for relative area). Fold = target mean / reference mean; change (%) = 100 × (fold − 1). Missing or zero reference is undefined. These are descriptive statistics, not a validated comparability acceptance test.

## Export and display

New workbook: Comparison, Statistics, Independent_units, RAW_observations, Selected_RAWs and Settings. Points on mean ± SD plots are actual RAW observations or actual Sample ID means, not synthesized from SD. Export HTML, PNG, SVG on demand. New UI selections persist in saved projects. Existing calculations, source files, filtering and SS assignment remain unchanged.

## Windows launch

Install Python (3.12 recommended; project requires >=3.10), extract complete ZIP, double-click Install.bat once, then Start.bat. Internet access is needed for dependency installation. Start.bat runs Streamlit on localhost without VS Code. Windows batch launchers have not been tested on a Windows machine in the build environment.

## Plot labeling (v0.4.34)

UV replicate plots default to RT order and all reference peaks for new selections. Choose Peak order (Retention time or Mean area), Select all peaks, and Peak label orientation (Wrapped, 45°, 90°). Titles identify Reduced or Non-reduced. The asterisk denotes a different or missing main MS ID in at least one matched RAW, not a confirmed change of chemical structure. The UV_ID_review worksheet and RAW_observations retain the actual labels. Quantitation remains UV peak area; the reference label is not a consensus peptide assignment.
