"""Import native .resultsbpf and compact experiment ZIP (RAW payload ignored)."""
from __future__ import annotations
from pathlib import Path
import re
import pandas as pd
from bpf_postprocess.model import as_table, derive_sample_name, guess_preparation
from bpf_postprocess.importers.pmf_binary import load_core, extract_components
from bpf_postprocess.importers.annotation_parser import parse_identification
from bpf_postprocess.processing.id_types import UNAVAILABLE_ID_TYPE
from bpf_postprocess.importers.peptide_metrics import peptide_mass, internal_cleavages, candidate_disulfide_sites


def read_resultsbpf(source: str | Path, name: str | None = None) -> tuple[pd.DataFrame, dict, list[str]]:
    path = Path(source)
    info, pmf, pmf_name = load_core(path)
    raw_rows, raw_runs, audit = extract_components(pmf, info)
    if not raw_rows:
        raise ValueError("PMF reader found no valid components; unsupported layout?")
    experiment = info.get("ExperimentName") or path.stem
    sample = derive_sample_name(experiment)
    source_file = name or path.name
    protein_chains = [
        {"number": x.get("ProteinChainNumber", i),
         "name": x.get("ProteinChainName", ""),
         "sequence": x.get("ProteinChainSequence", "")}
        for i, x in enumerate(
            ((info.get("Method") or {}).get("ProteinDigestParameters") or {}).get("ListOfProteinAliasInfo") or [], start=1)
    ]
    digest = (info.get("Method") or {}).get("ProteinDigestParameters") or {}
    rows = []
    for r in raw_rows:
        annotations = parse_identification(r["Identification"], protein_chains)
        theo = peptide_mass(r["Identification"], annotations)
        mass_label = re.search(r'=\s*(\d+(?:\.\d+)?)([ma])',r["Identification"])
        # Average-mass assignments and unavailable observed monoisotopic peaks
        # cannot be cross-checked; avoid exporting a modified mono mass as if
        # it were the assigned Thermo mass for those records.
        if r["Mono Mass Exp. (Da)"] <= 0 and not re.fullmatch(r'(?:None|nonspecific|\d+ss)',annotations['modification']):
            theo = None
        # Disagreement by >100 ppm can indicate unsupported ion chemistry or
        # the wrong interpretation of a label. Do not silently guess a mass.
        if theo and r["Mono Mass Exp. (Da)"] > 0 and abs(r["Mono Mass Exp. (Da)"]-theo)/theo > 100e-6:
            theo = None
        missed = internal_cleavages(annotations, digest)
        rows.append({
            "experiment": experiment, "sample": sample, "sample_group": "",
            "raw_file": r["RAW File"], "condition": r["Condition"],
            "preparation": guess_preparation(r["RAW File"]), "replicate": "",
            "component_no": r["Component No."], "identified": r["Identified"],
            "identification": r["Identification"],
            "peptide_sequence": annotations["peptide_sequence"],
            "modification": annotations["modification"], "site": annotations["site"],
            "positions": annotations["positions"], "protein": annotations["protein"],
            "rt_min": r["RT (min)"], "mz": r["M/Z"], "charge": r["Charge"],
            "mono_mass_da": r["Mono Mass Exp. (Da)"], "ms_area": r["MS Area"],
            "confidence_pct": r["Conf. Score (%)"],
            "avg_mass_da": r.get("Avg Mass Exp. (Da)"), "asr": r.get("ASR"),
            "rt_start_min": r.get("RT Start"), "rt_stop_min": r.get("RT Stop"),
            "mono_mass_theo_da": theo,
            "delta_ppm": (r["Mono Mass Exp. (Da)"]-theo)/theo*1e6 if theo and r["Mono Mass Exp. (Da)"] > 0 else None,
            "theoretical_mass_origin": "calculated_from_sequence_and_modifications" if theo else "unavailable",
            "delta_ppm_origin": "calculated_from_derived_mass" if theo and r["Mono Mass Exp. (Da)"]>0 else "unavailable",
            "candidate_disulfide_sites": candidate_disulfide_sites(r["Identification"], annotations),
            "bf_id_mass_da": float(mass_label[1]) if mass_label else None,
            "bf_id_mass_type": {"m":"monoisotopic label", "a":"average label"}.get(mass_label[2],"") if mass_label else "",
            "missed_cleavages": missed,
            "missed_cleavages_origin": "calculated_internal_C_terminal_sites" if missed is not None else "unavailable",
            "id_type": r.get("ID Type") or UNAVAILABLE_ID_TYPE,
            "id_type_origin": "pmf_run_asr_validated_layout" if r.get("ID Type") else "unavailable",
            "id_type_overall": "", "integration_type": "",
            "source_file": source_file, "source_type": "resultsbpf",
            "annotation_origin": annotations["annotation_origin"],
            "import_note": "PMF native run ASR/average mass/RT bounds where validated; theoretical mass, ppm and missed cleavages calculated, not native; Best ASR reconstructed from RAW ASR; integration type unavailable; sites may be partial",
        })
    metadata = {
        "experiment": experiment,
        "method": (info.get("Method") or {}).get("MethodName", ""),
        "enzyme": digest.get("EnzymeName", ""),
        "digest_specificity_cterm": digest.get("SpecificityCTerm", ""),
        "digest_specificity_nterm": digest.get("SpecificityNTerm", ""),
        "digest_simple_cterm": bool(digest.get("SpecificityCTerm") and not any(digest.get(k) for k in ("SpecificityNTerm", "CleaveBeforeAminoAcid", "NoCleaveSites"))),
        "protein_chains": [
            {"name": x.get("ProteinChainName"), "sequence": x.get("ProteinChainSequence")}
            for x in (((info.get("Method") or {}).get("ProteinDigestParameters") or {}).get("ListOfProteinAliasInfo") or [])
        ],
        "pmf_name": pmf_name,
        "raw_runs": [{"raw_file": x["raw_file"], "condition": x["condition"]} for x in raw_runs],
        "audit": audit,
        "source_file": source_file,
    }
    warnings = [
        "EXPERIMENTAL PMF READER: independently cross-check against Thermo CSV for new proteins, "
        "BioPharma Finder versions, and quantitative/regulated use.",
        "PMF Sequence and Mod are derived from ID text and protein reference; disulfide sites/connectivity "
        "cannot be recovered reliably from these annotations. Check against CSV for method validation.",
        "PMF native run ASR, ID Type and average mass decoded for validated record layout. "
        "Best ASR is reconstructed as minimum positive run ASR (validated on two experiments); integration type and native theoretical mass/ppm remain unavailable. Derived masses and cleavage counts are labeled; unsupported chemistry stays blank.",
    ]
    if len(set(audit["unique_components_per_run"])) > 1:
        warnings.append("Different component counts between runs: check PMF compatibility")
    result = as_table(rows)
    # Overall ID type is derived from the complete set of run-specific types.
    def overall(values):
        types=set(values)
        if UNAVAILABLE_ID_TYPE in types: return ""
        if {"MS2", "Full"} <= types: return "Both"
        if "MS2" in types: return "MS2"
        if "Full" in types: return "Full"
        return "NoID" if types == {"NoID"} else ""
    result["id_type_overall"] = result.groupby("component_no")["id_type"].transform(overall)
    def best(values):
        if values.isna().any(): return float('nan')
        positive=values[values>0]
        return float(positive.min()) if len(positive) else 0.0
    result['best_asr'] = result.groupby('component_no')['asr'].transform(best)
    result['best_asr_origin'] = result['best_asr'].notna().map({True:'derived_min_positive_run_asr',False:'unavailable'})
    return result, metadata, warnings
