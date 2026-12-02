# Non-native disulfide statistics (v0.4.30)

Confirm full reference protein sequences and the expected disulfide map, select paired Reduced and Non-reduced RAWs, then run Disulfide Mapping. The module uses existing BioPharma Finder identifications, not a new MS/MS search. The expected map must be correct and complete for the intended reference structure; a bond outside this map is operationally non-native.

## Evidence categories

Enumerate occurrence-level connected SS pairings. A complex **requires non-native connectivity** if enumeration is complete, at least one solution exists and every solution contains at least one bond outside the expected map. A specific non-native bond is required only if it occurs in every solution. Candidate-only bonds can occur in some solutions; they are not localized. Invalid inputs and incomplete enumeration remain unresolved. Repeated peptide copies are tracked separately and never credited to expected monomer coverage. For example, two B:F1–E13 copies with one SS must connect B7–B7; this is outside the insulin expected map (A6–A11, A7–B7, A20–B19). Repeated copies with only expected projected pair numbers remain intermolecular unresolved, not counted as required non-native pair evidence.

The existing connectivity status is retained, with a separate non-native category, required flag, repeated-residue flag, required specific bonds and candidate bonds. These are sequence-level inferences conditioned on the BF identification. They do not prove MS/MS localization, chemical identity, or formation during sample preparation.

## Statistics and comparison

Count each SS RT group once. Sum its selected component MS area once. Relative SS signal = 100 × category area / all selected SS area. Relative identified signal = 100 × category area / all positive finite selected identified MS area. Each run has its own denominator. Unknown SS complexes stay in the denominator. A zero denominator is unavailable. Specific bond evidence tables can credit the same complex to more than one bond; **do not sum** their percentages. Candidate-only and required rows stay separate. Missing run/bond rows mean no observed evidence, not measured zero.

For confirmed UV mapping use the existing Main peptide and its relative MS area within each UV peak (default dominance threshold 50%; configurable). Ties, conflicting connectivity, invalid windows and unknown IDs remain separate. Only included peaks enter count statistics, and only valid included UV areas enter the area denominator. A minor non-native peptide never assigns the full UV area. The existing SS-associated UV coverage is still shown, but is not a quantitative non-native metric. Missing UV data are unavailable. Relative UV/MS areas are not molar abundance or chemical purity.

The Disulfide Mapping Results page includes a non-native evidence table, overlay selection for required non-native complexes, four count/area donuts, and cross-experiment summaries and bond evidence. Detailed Excel includes per-complex, per-UV-peak and per-bond audit tables. Plot help is selectable text via More. Settings persist in .bpfproject, calculations remain cached and exports are on demand. No additional libraries or RAW import needed.
