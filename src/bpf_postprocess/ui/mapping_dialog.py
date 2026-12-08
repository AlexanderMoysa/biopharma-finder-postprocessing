"""Streamlit modal for selected-only, per-RAW sequence coverage maps."""
from __future__ import annotations
from bpf_postprocess.ui.methodology import help_for
from bpf_postprocess.ui.performance import cached
from bpf_postprocess.ui.performance import lazy_download

import hashlib
import pickle
import re

import pandas as pd
import streamlit as st

from bpf_postprocess.processing.coverage import ProteinChain, reference_chains, calculate_coverage, default_mapping_proteins
from bpf_postprocess.reports.coverage_map import coverage_figure_bytes, report_tables, mapping_package, bf_summary_table
from bpf_postprocess.processing.coverage_display import display_regions
from bpf_postprocess.processing.combined_coverage import combine_residue_coverage
from bpf_postprocess.reports.exports import csv_bytes, excel_bytes
from bpf_postprocess.ui.table_columns import show_table
from bpf_postprocess.ui.project_panel import remember_on_exit


@st.dialog("Sequence Coverage Map · selected peptides only", width="large")
@remember_on_exit
def open_mapping_dialog(
    selected_rows: pd.DataFrame,
    all_imported_rows: pd.DataFrame,
    experiment_metadata: pd.DataFrame,
    selected_runs: list[str],
) -> None:
    """Open map for ONE filtered RAW, with optional batch export of filtered RAWs.

    selected_rows is the already component- and peptide-filtered dataframe, not
    the original dataset. all_imported_rows are allowed to seed the *reference
    sequence only*, never the mapped peptides or coverage numerator.
    """
    st.caption("Each map uses only the **applied peptide selection** and filters, "
               "restricted to the chosen RAW file. Other detected peptides are **not** added. "
               "If you changed checkboxes, click Apply peptide selection before Mapping.")
    # The RAW selector is independent of reference/comparator selection.
    # selected_runs comes from COMPONENT-scoped, globally filtered run metadata;
    # selected_rows is the stricter already-applied peptide/component selection.
    # Therefore a RAW with zero selected peptides remains selectable, with ZERO
    # coverage (never an automatic fallback to all imported peptides).
    available=list(dict.fromkeys(selected_runs))
    scoped=selected_rows.copy()
    if not available:
        st.warning("No RAW files remain under the current global filters/component selection.")
        return
    epoch=st.session_state.get('comparison_session_epoch',0)
    selector_key=hashlib.sha1('|'.join(available).encode()).hexdigest()[:12]
    run=st.selectbox("Choose RAW file (Reduced and Non-reduced mapped independently)",available,
                     key=f'mapping_run_{epoch}_{selector_key}')
    exp=run.split(' / ',1)[0]
    this_run=scoped.loc[(scoped['experiment'].astype(str)+' / '+scoped['raw_file'].astype(str))==run].copy()
    st.caption(f"Applied, identified component rows for this RAW: "
               f"**{int(this_run['identified'].sum())}**. No other RAW data contributes to coverage. "
               "RAW selection is independent of the reference/comparison picker.")

    reference=cached(reference_chains, exp,all_imported_rows,experiment_metadata)
    if not reference:
        st.error("No protein reference could be recovered. Import a native PMF containing protein "
                 "sequences, or a BioPharma Finder CSV with positional peptide identifications.")
        return
    st.markdown("**Proteins to map**")
    protein_key = f"map_proteins_{epoch}_{exp}"
    widget_key = protein_key + "_widget"
    numbers = [c.number for c in reference]
    target_numbers = default_mapping_proteins(reference)
    labels = {c.number: f"{c.number}:{c.name} ({len(c.sequence)} aa)" for c in reference}
    if protein_key not in st.session_state:
        st.session_state[protein_key] = target_numbers
    else:
        current = st.session_state[protein_key]
        if any(n not in numbers for n in current):
            st.session_state[protein_key] = [n for n in current if n in numbers]
    if widget_key not in st.session_state or any(n not in numbers for n in st.session_state[widget_key]):
        st.session_state[widget_key] = st.session_state[protein_key]
    a,b,c = st.columns(3)
    if a.button("Select all", key=f"map_proteins_all_{epoch}_{exp}"):
        st.session_state[widget_key] = numbers
    if b.button("Select targets", key=f"map_proteins_targets_{epoch}_{exp}"):
        st.session_state[widget_key] = target_numbers
    if c.button("Clear", key=f"map_proteins_clear_{epoch}_{exp}"):
        st.session_state[widget_key] = []
    selected_proteins = st.multiselect("Proteins to map", numbers,
        format_func=lambda n: labels[n], key=widget_key,
        help="Known digestion enzymes and auxiliary proteins are initially excluded by name. All proteins can be selected manually.")
    st.session_state[protein_key] = list(selected_proteins)
    st.caption("Only selected proteins are shown and used for normalization. Linked complexes retain coverage on selected partner chains; peak count and area belong to the first chain in the original BF identification.")
    if not selected_proteins:
        st.info("No proteins selected. Select one or more proteins to generate a map.")
        return
    st.markdown("**Protein reference sequences (including hidden linked partners)**")
    st.caption("Native PMF: full reference from ExperimentSummary. CSV: reconstructed from "
               "identification positions across imported files, **not** used as coverage evidence. "
               "For CSV, confirm complete chain termini before interpreting percent coverage.")
    editable_chains=[]
    for chain in reference:
        input_key=f"map_seq_{epoch}_{exp}_{chain.number}"
        seq=st.text_input(f"{chain.number}:{chain.name} — sequence", value=chain.sequence,
                          key=input_key,help="Enter full sequence (one-letter AA codes) if the inferred reference is incomplete")
        valid=bool(re.fullmatch('[A-Za-z]+',re.sub(r'\s+','',seq)))
        confirmed=st.checkbox(f"Full-length sequence verified for {chain.name}",
                              value=chain.verified,key=f"map_confirm_{epoch}_{exp}_{chain.number}",
                              help="PMF sequences are already verified against experiment metadata; "
                                   "CSV sequences are inferred and require manual confirmation")
        if not valid:
            st.warning(f"Chain {chain.name} has missing (?) or invalid residues. "
                       "Map uses its current reference, but percent coverage is provisional.")
        editable_chains.append(ProteinChain(chain.number,chain.name,
            re.sub(r'\s+','',seq).upper(),
            source=chain.source if not confirmed else 'User-confirmed full-length reference',
            verified=confirmed and valid))
    st.markdown("**Mapping parameters**")
    pa,pb,pc=st.columns(3)
    min_area=pa.number_input("Minimum selected-peptide MS Area",min_value=0.0,value=0.0,key="map_setting_min_area",
                             help="Uses summed MS Area of selected component/charge-state records in this RAW")
    min_conf=pb.number_input("Minimum confidence (%)",min_value=0.0,max_value=100.0,value=0.0,step=1.0,key="map_setting_min_conf",
                             help="0 includes MS-only and unknown-confidence identifications; upper confidence filter only if positive")
    max_mass=pc.number_input("Maximum peptide mass (Da)",min_value=0.0,value=0.0,step=500.0,key="map_setting_max_mass",
                             help="0 disables an additional mapping mass filter")
    pd_,pe,pf=st.columns(3)
    min_signal=pd_.number_input("Minimum relative MS signal (%)",min_value=0.0,max_value=100.0,value=0.0,step=0.5,key="map_setting_min_signal",
                                help="Our signal-based approximation, not Thermo's Recovery")
    min_overlap=pe.number_input("Minimum overlap signal (%)",min_value=0.0,max_value=100.0,value=0.0,step=0.5,key="map_setting_min_overlap",
                                help="Our local overlap-area proxy, not Thermo's recovery algorithm")
    residues_per_row=int(pf.number_input("Residues per row",min_value=10,max_value=200,value=50,step=5,key="map_setting_residues"))
    settings=dict(minimum_ms_area=min_area,minimum_confidence_pct=min_conf,
                  maximum_peptide_mass_da=max_mass,minimum_relative_signal_pct=min_signal,
                  minimum_overlap_signal_pct=min_overlap)
    try:
        report=cached(calculate_coverage, scoped,run,editable_chains,selected_protein_numbers=selected_proteins,**settings)
    except ValueError as exc:
        st.error(f"Cannot generate this sequence coverage map: {exc}")
        return
    if report.peptides.empty:
        st.warning("No **selected**, positive-area peptide passed the current mapping thresholds. "
                   "No excluded/unselected peptides have been substituted.")
    for warning in dict.fromkeys(report.warnings):
        st.warning(warning)
    st.markdown("**Coverage summary — current RAW**")
    show_table(bf_summary_table(report),table_id="mapping_summary",width="stretch",hide_index=True)
    st.caption("Summary MS peaks and the full measured area are assigned once to the first protein in the BF identification. "
               "The linked peptide still contributes to every selected partner region. "
               "Abundance uses separately selected quantitative signals for supported runs; non-reduced is experimental; "
               "otherwise N/A. Detailed colors retain the original MS-area proxy.")
    view_label=st.radio(
        "Coverage map display",
        ["BF-style compact (one bar per peptide region)",
         "Detailed (all selected peptide identifications)"],
        horizontal=True, key=f"map_view_{epoch}_{run}",
        help="Both modes use only the applied selections from this RAW. The compact view "
             "groups eligible forms and charge states by the same chain interval for display; "
             "reported component counts and integrated areas remain unchanged.",
    )
    view_mode='compact' if view_label.startswith('BF-style') else 'detailed'
    if view_mode=='compact':
        if report.quantitation is not None and report.quantitation.available:
            st.caption("Reconstructed BF Recovery: eligible regional area divided by the chain self-weighted mean. "
                       "RT is from the strongest eligible component. Counts/coverage include all mapped selections; "
                       "adduct and gas-phase annotations remain in the detailed view. Linked-peptide quantitation is a research reconstruction.")
        else:
            st.caption("Fallback: regional MS Area / strongest interval in the same chain (not BF Recovery). "
                       "Molar abundance unavailable for this run.")
    help_for(st,"coverage")
    st.image(cached(coverage_figure_bytes, report,'png',residues_per_row,view_mode=view_mode),width='stretch')
    if view_mode=='compact':
        st.markdown("**Compact peptide regions — one representative per sequence interval**")
        show_table(display_regions(report),table_id="mapping_regions",width="stretch",hide_index=True,height=220)
    st.markdown("**All selected peptide segments used for calculation**")
    show_table(report.segments,table_id="mapping_segments",width="stretch",hide_index=True,height=220)
    image_cols=st.columns(3)
    for col,ext,mime in zip(image_cols,('png','svg','pdf'),('image/png','image/svg+xml','application/pdf')):
        with col:
            lazy_download(st, f"⬇ Mapping {ext.upper()}",
                               data=lambda: cached(coverage_figure_bytes, report,ext,residues_per_row,view_mode=view_mode),
                               file_name=f"sequence_coverage_{view_mode}_{report.raw_file}.{ext}",mime=mime,
                               key=f'map_{ext}_{view_mode}_{epoch}_{run}')
    dl1,dl2=st.columns(2)
    with dl1:
        selected_table=(display_regions(report) if view_mode=='compact'
                        else report.segments)
        lazy_download(st, "⬇ Visible map regions CSV",data=lambda: cached(csv_bytes, selected_table),
                           file_name=f"coverage_{view_mode}_{report.raw_file}.csv",mime="text/csv")
    with dl2:
        lazy_download(st, "⬇ Complete Mapping Excel",data=lambda: cached(excel_bytes, report_tables(report)),
                           file_name=f"sequence_coverage_{report.raw_file}.xlsx",
                           mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
    with st.expander("Combined coverage: qualitative union of selected RAW files", expanded=False):
        st.caption("Our additional analysis (not the BF default view). Union of covered residues only; "
                   "no pooling of peak counts, MS Area, Recovery or Abundance. Same experiment and protein scope.")
        union_candidates = [candidate for candidate in available if candidate.split(' / ',1)[0] == exp]
        union_runs = st.multiselect("RAW files for combined coverage", union_candidates,
            default=union_candidates, key=f"map_union_runs_{epoch}_{selector_key}_{exp}")
        if st.checkbox("Show combined coverage", key=f"map_union_enabled_{epoch}_{exp}"):
            if not union_runs:
                st.info("Select at least one RAW file for the union.")
            else:
                try:
                    union_reports = [cached(calculate_coverage, scoped, candidate, editable_chains,
                        selected_protein_numbers=selected_proteins, **settings) for candidate in union_runs]
                    union_summary, union_residues = cached(combine_residue_coverage, union_reports)
                except ValueError as exc:
                    st.error(str(exc))
                else:
                    show_table(union_summary,table_id="mapping_union_summary", width="stretch", hide_index=True)
                    show_table(union_residues,table_id="mapping_union_residues", width="stretch", hide_index=True, height=220)
                    lazy_download(st, "Download combined coverage Excel", data=lambda: cached(excel_bytes, {
                        "CombinedCoverage": union_summary, "Residues": union_residues}),
                        file_name="combined_sequence_coverage.xlsx",
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
    with st.expander("Batch export: RAW files available under global filters",expanded=False):
        # Keep selection state per experiment. Other experiments use their own
        # saved selection (if present), otherwise the target-name default.
        batch_plans = {}
        for candidate in available:
            candidate_exp = candidate.split(' / ',1)[0]
            if candidate_exp in batch_plans:
                continue
            refs = editable_chains if candidate_exp == exp else cached(reference_chains, candidate_exp,all_imported_rows,experiment_metadata)
            if candidate_exp != exp:
                refs = [ProteinChain(c.number, c.name,
                    st.session_state.get(f"map_seq_{epoch}_{candidate_exp}_{c.number}",c.sequence),
                    c.source, st.session_state.get(f"map_confirm_{epoch}_{candidate_exp}_{c.number}",c.verified)) for c in refs]
            chosen = selected_proteins if candidate_exp == exp else st.session_state.get(
                f"map_proteins_{epoch}_{candidate_exp}",default_mapping_proteins(refs))
            chosen = [c.number for c in refs if c.number in chosen]
            batch_plans[candidate_exp] = (refs, chosen)
        format_choice=st.radio('Batch image formats', ['PNG, SVG and PDF (complete)', 'PNG only (faster)'],
                               horizontal=True,key='map_setting_batch_formats')
        formats=('png',) if format_choice.startswith('PNG only') else ('png','svg','pdf')
        selection_signature=hashlib.sha256(pickle.dumps((available,scoped,batch_plans,settings,
                                                         residues_per_row,epoch,formats),protocol=5)).hexdigest()
        if st.session_state.get("prepared_mapping_signature") != selection_signature:
            st.session_state.pop("prepared_selected_mapping_zip",None)
            st.session_state.pop("prepared_mapping_summary",None)
            st.session_state["prepared_mapping_signature"] = selection_signature
        st.caption(f"{len(available)} RAW files · {len(available)*2*len(formats)} maps · compact and detailed · "
                   "CSV tables and one Excel workbook per RAW. Only applied selections and current mapping parameters are used.")
        if st.button("Prepare ZIP for selected RAW files",key="prepare_mapping_zip"):
            st.session_state.pop("prepared_selected_mapping_zip",None)
            st.session_state.pop("prepared_mapping_summary",None)
            bar=st.progress(0.,text='Preparing sequence coverage reports…')
            batch=[]; skipped=[]
            try:
                for i,candidate in enumerate(available):
                    bar.progress(.25*i/len(available),text=f'Coverage {i+1}/{len(available)} · {candidate}')
                    candidate_exp=candidate.split(' / ',1)[0]
                    refs, chosen = batch_plans[candidate_exp]
                    if not refs or not chosen:
                        skipped.append(f'{candidate}: missing reference or no proteins selected')
                        continue
                    try:
                        batch.append(cached(calculate_coverage, scoped,candidate,refs,selected_protein_numbers=chosen,**settings))
                    except ValueError as exc:
                        skipped.append(f'{candidate}: {exc}')
                    except Exception as exc:
                        raise RuntimeError(f'{candidate}: coverage calculation failed: {exc}') from exc
                if not batch:
                    for item in skipped: st.warning('Skipped '+item)
                    st.error('No RAW reports could be prepared. Check protein references and the selected files.')
                else:
                    def update(done,total,label):
                        bar.progress(.25+.75*done/total,text=label)
                    payload=mapping_package(batch,residues_per_row=residues_per_row,formats=formats,progress=update)
                    st.session_state["prepared_selected_mapping_zip"] = payload
                    st.session_state["prepared_mapping_summary"] = (len(batch),len(available),skipped)
            except Exception as exc:
                st.error(f'Cannot prepare mapping ZIP: {exc}')
            finally:
                bar.empty()
        if st.session_state.get("prepared_selected_mapping_zip"):
            payload=st.session_state["prepared_selected_mapping_zip"]
            exported,requested,skipped=st.session_state.get("prepared_mapping_summary",(len(available),len(available),[]))
            message=f'ZIP ready · {exported}/{requested} RAW files · {len(payload)/1024**2:.2f} MiB'
            if skipped:
                st.warning(message+' · incomplete export; skipped RAWs: '+'; '.join(skipped))
            else:
                st.success(message)
            st.download_button("⬇ Download selected RAW maps ZIP",
                               data=payload,
                               file_name="selected_raw_sequence_coverage_maps.zip",mime="application/zip",
                               key="download_mapping_batch_zip", on_click='ignore')
    st.caption("Only selected peptide components in the chosen RAW are used. Reconstructed BF quantitation "
               "is checked against four selections of one reduced insulin run and a separate 6 h reduced/non-reduced pair, not across all methods. "
               "RT and lane placement remain approximate. See BFQuantitationAudit in the Excel export.")
