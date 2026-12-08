"""Local Streamlit interface; all analyses consume the selected component rows."""
from __future__ import annotations
import hashlib
import sys
import tempfile
from pathlib import Path

SRC = Path(__file__).resolve().parents[2]
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pandas as pd
import plotly.express as px
import streamlit as st

from bpf_postprocess.ui.methodology import chart
from bpf_postprocess.ui.import_notes import render_import_notes
from bpf_postprocess.ui.performance import cached, lazy_download, begin, plotly_html_bytes
from bpf_postprocess.model import make_runs
from bpf_postprocess.project import compact_ms_source, reopen_sources
from bpf_postprocess.ui.project_panel import (project_panel, local_paths, replace_sources,
    remember_settings, restore_settings_for_run, widget_options)
from bpf_postprocess.processing.filters import filter_components
from bpf_postprocess.processing.id_types import displayed_id_types, id_type_summary, UNAVAILABLE_ID_TYPE
from bpf_postprocess.processing.selection import component_keys, selected_rows, update_exclusions
from bpf_postprocess.processing.peptide_selection import (
    apply_peptide_exclusions, filter_peptide_table, peptide_inventory, update_peptide_exclusions,
)
from bpf_postprocess.processing.comparison import compare_runs, long_peptide_areas
from bpf_postprocess.processing.multisample import reference_comparison, replicate_statistics
from bpf_postprocess.processing.detailed_comparison import (
    run_catalog, compatible_run_ids, select_comparison_runs,
    annotated_area_matrix, detailed_reference_comparison, detailed_component_records,
    run_labeled_reference_matrix,
)
from bpf_postprocess.processing.modifications import modification_areas
from bpf_postprocess.processing.relative_modifications import DEFAULT_PTMS, modification_fractions
from bpf_postprocess.processing.unidentified import unidentified_summary
from bpf_postprocess.ui.mapping_dialog import open_mapping_dialog
from bpf_postprocess.ui.uv_mapping_dialog import (
    MAPPING_VIEW_KEY, open_uv_mapping_dialog, open_uv_mapping_page, set_mapping_view,
)
from bpf_postprocess.ui.table_columns import show_table, edit_table
from bpf_postprocess.ui.uv_import_panel import uv_import_panel
from bpf_postprocess.ui.disulfide_page import disulfide_page, open_disulfide
from bpf_postprocess.ui.section_styles import section_css, section_title
from bpf_postprocess.ui.mapping_button import MAPPING_BUTTON_LABEL, mapping_button_css
from bpf_postprocess.reports.exports import (
    csv_bytes, excel_bytes, static_bar_figure_bytes, heatmap_figure_bytes, simple_bar_figure_bytes,
)

st.set_page_config(page_title="BioPharma Finder Post-processing", layout="wide", page_icon="🧪")
st.title("BioPharma Finder · Peptide Mapping")
st.caption("v0.4.34 · Local analysis · multiple experiments and RAW runs")
st.markdown(section_css(), unsafe_allow_html=True)
st.markdown(mapping_button_css(), unsafe_allow_html=True)


def downloads(table: pd.DataFrame, base: str, *, title: str | None = None) -> None:
    """Explicit download controls beside every table (not browser-grid toolbar)."""
    a,b = st.columns([1,1])
    with a:
        lazy_download(st, "⬇ Download CSV" if title is None else f"⬇ {title} CSV",
                           data=lambda: cached(csv_bytes, table), file_name=f"{base}.csv", mime="text/csv",
                           key=f"csv_{base}")
    with b:
        lazy_download(st, "⬇ Download Excel" if title is None else f"⬇ {title} Excel",
                           data=lambda: cached(excel_bytes, {base[:31]: table}), file_name=f"{base}.xlsx",
                           mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                           key=f"xlsx_{base}")


def peptide_table_editor(table: pd.DataFrame, editor_id: str, *, height: int = 350) -> None:
    """Display synchronized peptide checkboxes without dropping deselected rows.

    All editor instances use a single exclusion set. Every peptide is a full BF
    identification; deselecting it affects *all* RAW runs and all report tabs.
    Each editor has its own widget key, refreshed after an Apply/Select All action.
    """
    if table.empty or "feature" not in table:
        st.info("No identified peptides are available in the current selection.")
        return
    if table["feature"].duplicated().any():
        raise ValueError("Peptide selection table must contain one row per identification")
    excluded_features = st.session_state.setdefault("excluded_peptide_features", set())
    labels = table["feature"].astype(str).str.strip()
    visible = table.copy().reset_index(drop=True)
    visible.insert(0, "Selected", ~labels.reset_index(drop=True).isin(excluded_features))
    signature = hashlib.sha1((
        str(st.session_state.get("comparison_session_epoch",0)) + "|" +
        str(st.session_state.get("peptide_select_version",0)) + "|" +
        "\x1f".join(labels.tolist())
    ).encode()).hexdigest()[:16]
    editor = edit_table(
        visible, table_id=f"peptides_{editor_id}", required=("Selected",), hide_index=True, width="stretch", height=height,
        disabled=[column for column in visible if column != "Selected"],
        column_config={"Selected": st.column_config.CheckboxColumn(
            "Use in analysis", required=True,
            help="Affects the full peptide identification across all RAW runs and tabs")},
        key=f"peptide_editor_{editor_id}_{signature}",
    )
    st.caption(f"Selected {int(visible['Selected'].sum())} of {len(visible)} peptides. "
               "Uncheck or recheck rows and click Apply selection. "
               "Changes are shared with all other tabs, plots and report exports.")
    a,b,c = st.columns(3)
    if a.button("Apply peptide selection", type="primary", key=f"apply_peptides_{editor_id}"):
        st.session_state["excluded_peptide_features"] = update_peptide_exclusions(
            visible["feature"], editor["Selected"], excluded_features
        )
        st.session_state["peptide_select_version"] = st.session_state.get("peptide_select_version",0)+1
        st.rerun()
    if b.button("Select all visible", key=f"all_peptides_{editor_id}"):
        excluded_features.difference_update(labels.tolist())
        st.session_state["peptide_select_version"] = st.session_state.get("peptide_select_version",0)+1
        st.rerun()
    if c.button("Deselect all visible", key=f"no_peptides_{editor_id}"):
        excluded_features.update(labels.tolist())
        st.session_state["peptide_select_version"] = st.session_state.get("peptide_select_version",0)+1
        st.rerun()


def unidentified_component_editor(source: pd.DataFrame) -> None:
    """Unidentified signals cannot be selected as peptides, only as components."""
    candidates = source.loc[~source["identified"]].copy().reset_index(drop=True)
    if candidates.empty:
        st.info("No unidentified components match the current filters.")
        return
    excluded_components = st.session_state.setdefault("excluded_component_keys",set())
    keys = component_keys(candidates)
    grid = candidates.copy()
    grid.insert(0,"Selected",~keys.isin(excluded_components))
    front = ["Selected","experiment","sample","raw_file","component_no","id_type","ms_area",
             "rt_min","mz","charge","mono_mass_da","confidence_pct"]
    grid = grid[[c for c in front if c in grid] + [c for c in grid if c not in front]]
    signature = hashlib.sha1((
        str(st.session_state.get("comparison_session_epoch",0)) + "|" +
        str(st.session_state.get("select_version",0)) + "|" +
        "\x1f".join(keys.tolist())
    ).encode()).hexdigest()[:16]
    edit = edit_table(
        grid, table_id="unidentified_editor", required=("Selected",), hide_index=True, width="stretch", height=340,
        disabled=[c for c in grid if c!="Selected"],
        column_config={"Selected":st.column_config.CheckboxColumn("Use in analysis",required=True)},
        key=f"unknown_component_editor_{signature}",
    )
    st.caption("Unknown signals are not identified peptides. Selection is per RAW/component; "
               "changes update Component Explorer and the exported unknown summary.")
    a,b,c=st.columns(3)
    if a.button("Apply unknown selection",type="primary",key="unknown_apply"):
        st.session_state["excluded_component_keys"] = update_exclusions(
            candidates,edit["Selected"],excluded_components
        )
        st.session_state["select_version"] = st.session_state.get("select_version",0)+1
        st.rerun()
    if b.button("Select all visible",key="unknown_all"):
        excluded_components.difference_update(keys.tolist())
        st.session_state["select_version"] = st.session_state.get("select_version",0)+1
        st.rerun()
    if c.button("Deselect all visible",key="unknown_none"):
        excluded_components.update(keys.tolist())
        st.session_state["select_version"] = st.session_state.get("select_version",0)+1
        st.rerun()


# Restore before any widget or workspace dispatch, including on Back to analysis.
restore_settings_for_run(st.session_state)
with st.container(key="section_project"):
    project_panel()
begin()

# Full-page workspaces must not execute the hidden main page. The last
# rendered UV scope is session-local and belongs to the exact imported dataset.
# Project reopen clears this transient scope; main rebuilds it once from the
# restored filters and applied labels before displaying the UV workspace.
uv_mapping_view = st.session_state.get(MAPPING_VIEW_KEY, 'main')
if "dataset" not in st.session_state:
    uv_mapping_view = 'main'
    set_mapping_view('main')
ss_open = bool(st.session_state.get('ss_workspace_open')) and 'dataset' in st.session_state
uv_mapping_page_slot = st.container()
if ss_open:
    dataset = st.session_state['dataset']
    with uv_mapping_page_slot:
        disulfide_page(dataset)
    remember_settings(st.session_state)

    st.stop()
context = st.session_state.get('_perf_uv_context')
if uv_mapping_view == 'page' and context is not None and context[0] is st.session_state.get('dataset'):
    dataset, analysis_selected, comparison_catalog = context
    with uv_mapping_page_slot:
        with st.container(key="section_uv_mapping"):
            open_uv_mapping_page(analysis_selected, comparison_catalog, dataset)
    remember_settings(st.session_state)

    st.stop()
if uv_mapping_view == 'page':
    # One-time restoration of the saved analysis scope, not every UI event.
    st.markdown('<style>.st-key-bpf_main_analysis {display:none!important;}</style>', unsafe_allow_html=True)
with st.container(key="bpf_main_analysis"):
    with st.container(key="section_import"):
        show_import = 'dataset' not in st.session_state or st.checkbox(
            "Show import / UV alignment tools", key="analysis_show_import_tools",
            help="Open to import new sources, review UV matching or edit RT alignment. Close when finished to avoid unnecessary graph and table preparation.")
        if show_import:
            with st.expander("Import experiments · MS and UV data", expanded="dataset" not in st.session_state):
                st.markdown("**1 · BioPharma Finder data**")
                uploaded = st.file_uploader("BioPharma Finder CSV, .resultsbpf or compact PMF ZIP",
                                            type=["csv", "resultsbpf", "zip"], accept_multiple_files=True,
                                                key=f"ms_upload_{st.session_state.get('_project_import_generation',0)}",
                                            help="Upload BF CSV alone, PMF/resultsbpf alone, or BOTH matching files for one "
                                                 "experiment. Matching PMF + CSV are validated and enriched without duplicate rows.")
                st.info("Files are processed locally. For complete BioPharma Finder metadata, upload "
                        "both the matching .resultsbpf (or compact PMF ZIP) and its original CSV. "
                        "The app verifies each component and keeps precise PMF signals plus CSV annotations. "
                        "No files are uploaded to GitHub.")
                local_ms=st.text_area("Or import MS files by local path (one per line)", key="_project_ui_ms_paths",
                    help="Local Streamlit server paths; actual full paths are saved in the project.")
                if st.button("Import selected files", type="primary", disabled=not uploaded and not local_ms.strip()):
                    with st.spinner("Reading components and RAW runs..."):
                        try:
                            with tempfile.TemporaryDirectory(prefix="bf_app_") as tmp:
                                paths=[]
                                origins=[]
                                for i,obj in enumerate(uploaded):
                                    path=Path(tmp) / f"upload_{i}" / Path(obj.name).name
                                    path.parent.mkdir(parents=True,exist_ok=True)
                                    with path.open("wb") as fp:
                                        while chunk := obj.read(1024*1024):
                                            fp.write(chunk)
                                    obj.seek(0)
                                    paths.append(path)
                                    origins.append(None)
                                for path in local_paths(local_ms,"ms"):
                                    paths.append(path); origins.append(str(path))
                                sources=[compact_ms_source(path,origin) for path,origin in zip(paths,origins)]
                                dataset,_=reopen_sources(sources)
                            replace_sources(st.session_state,"ms",sources)
                            # New experiment inputs should not inherit filters for the previous run set.
                            for k in ("filter_samples","filter_preparation","filter_raw_runs","comparison_reference_run","analysis_feature_plot","group_feature"):
                                st.session_state.pop(k,None)
                                st.session_state.get("_project_widget_memory",{}).pop(k,None)
                            st.session_state.pop("_project_option_catalog",None)
                            st.session_state["dataset"]=dataset
                            # Keep import tools visible until the user finishes UV import.
                            if "analysis_show_import_tools" not in st.session_state:
                                st.session_state["analysis_show_import_tools"]=True
                            st.session_state.pop("_perf_uv_context",None)
                            st.session_state.pop("_perf_cache",None)
                            st.session_state.pop("uv_comparison_manual",None)
                            st.session_state.pop("ss_analysis_signature",None)
                            st.session_state["run_labels"]=dataset.runs[[
                                "experiment","raw_file","sample","sample_group","preparation","replicate"
                            ]].copy().fillna("")
                            st.session_state["excluded_component_keys"]=set()
                            st.session_state["excluded_peptide_features"]=set()
                            st.session_state["peptide_select_version"]=0
                            st.session_state["select_version"]=0
                            st.session_state["comparison_session_epoch"] = st.session_state.get("comparison_session_epoch",0)+1
                            st.success(f"Imported {len(dataset.experiments)} experiment(s), {len(dataset.runs)} RAW run(s)")
                        except Exception as exc:
                            st.error(f"Import failed: {exc}")

                st.divider()
                uv_import_panel(st.session_state.get("dataset"))

    if "dataset" not in st.session_state:

        st.write("Upload one or more experiments above. A BioPharma Finder file may contain several RAW runs.")
        st.stop()

    dataset=st.session_state["dataset"]
    source_csv_tables = getattr(dataset, "source_csv_tables", {})
    render_import_notes(st, dataset.warnings)

    with st.container(key="section_runs"):
        with st.expander("1 · Experiment / RAW run labels", expanded=True):
            st.write("Assign **Sample**, **Group** (e.g. DS, DP, stressed, control), **Preparation** and **Replicate**. "
                     "Use the same Sample ID for injections you intend to treat as technical replicates.")
            edited_labels=edit_table(
                st.session_state["run_labels"], table_id="run_labels", required=("experiment","raw_file"), hide_index=True, width="stretch",
                disabled=["experiment","raw_file"], key="run_editor",
                column_config={
                    "experiment":st.column_config.TextColumn("Experiment"),
                    "raw_file":st.column_config.TextColumn("RAW file"),
                    "sample":st.column_config.TextColumn("Sample ID",required=True),
                    "sample_group":st.column_config.TextColumn("Group (optional)"),
                    "preparation":st.column_config.SelectboxColumn("Preparation",options=["Unspecified","Non-reduced","Reduced","Other"],required=True),
                    "replicate":st.column_config.TextColumn("Replicate (optional)")
                }
            )
            st.caption("Only applied RAW labels are used for analysis and filters. Click Apply RAW run labels before switching workspaces.")
            if st.button("Apply RAW run labels"):
                st.session_state["run_labels"]=edited_labels.copy()
                st.session_state.pop("_perf_uv_context",None)
                st.rerun()

        # The editor is transient. Its unapplied draft must not change the
        # filter option catalog or the analytical scope sent to another page.
        raw=dataset.data.drop(columns=["sample","sample_group","preparation","replicate"],errors="ignore").merge(
            st.session_state["run_labels"], on=["experiment","raw_file"], how="left", validate="many_to_one"
        )
        # Normalize older Streamlit sessions and PMF imports: missing ID Type does not
        # mean NoID. The original BF CSV supplies validated run-specific categories.
        raw["id_type"] = displayed_id_types(raw["id_type"])
        if raw["id_type"].eq(UNAVAILABLE_ID_TYPE).any():
            unavailable = int(raw["id_type"].eq(UNAVAILABLE_ID_TYPE).sum())
            st.warning(
                f"ID Type is unavailable for {unavailable:,} component-run records. "
                "Some native records have an unrecognized layout. For MS2/Full/NoID "
                "classification, import the original BioPharma Finder CSV export. "
                "Unavailable is not the same as NoID."
            )
        show_table(make_runs(raw), table_id="runs",hide_index=True,width="stretch")
        with st.expander("Download RAW run overview"):
            downloads(make_runs(raw),"run_overview")

    st.sidebar.header("Component filters")
    if st.sidebar.button("Reset component filters", key="reset_component_filters",
                         help="Restore all samples, RAW runs and ID types. Applied component and peptide exclusions are not changed."):
        from bpf_postprocess.ui.project_panel import reset_component_filters
        reset_component_filters(st.session_state)
        st.rerun()
    samples=sorted(raw["sample"].dropna().astype(str).unique().tolist())
    widget_options(st.session_state,"filter_samples",samples,multiple=True,select_new_if_all=True)
    selected_samples=st.sidebar.multiselect("Samples",samples,default=samples,key="filter_samples")
    preps=sorted(raw["preparation"].dropna().astype(str).unique().tolist())
    widget_options(st.session_state,"filter_preparation",preps,multiple=True,select_new_if_all=True)
    selected_preps=st.sidebar.multiselect("Preparation",preps,default=preps,key="filter_preparation")
    run_pairs=raw[["experiment","raw_file"]].drop_duplicates().copy()
    run_pairs["label"]=run_pairs["experiment"]+" / "+run_pairs["raw_file"]
    run_choices=run_pairs["label"].tolist()
    widget_options(st.session_state,"filter_raw_runs",run_choices,multiple=True,select_new_if_all=True)
    chosen_runs=st.sidebar.multiselect("RAW runs",run_choices,default=run_choices,key="filter_raw_runs")
    id_filter_source=raw
    raw=raw[(raw["experiment"]+" / "+raw["raw_file"]).isin(chosen_runs)].copy()
    which_id=st.sidebar.radio("Identification",["All","Identified","Unidentified"],key="filter_identification")
    peptide_q=st.sidebar.text_input("Peptide sequence / identification contains",key="filter_peptide_query")
    mod_q=st.sidebar.text_input("Modification contains",key="filter_modification_query")
    min_conf=st.sidebar.slider("Minimum confidence (%)",min_value=0.0,max_value=100.0,value=0.0,step=0.5,key="filter_confidence",
                               help="At 0 no confidence filter. Above 0, unidentified and missing-confidence records are excluded.")
    min_area=st.sidebar.number_input("Minimum MS Area",min_value=0.0,value=0.0,key="filter_ms_area")
    # Stable independent selectors: preserve unavailable and unexpected source categories.
    from bpf_postprocess.ui.id_filters import id_type_selector
    selected_id_types = id_type_selector(id_filter_source, "id_type", "ID Type (per RAW)", ["Full", "MS2", "NoID"])
    selected_id_types_overall = id_type_selector(id_filter_source, "id_type_overall", "ID Type (overall BF experiment)", ["Full", "MS2", "Both", "NoID"])
    if UNAVAILABLE_ID_TYPE in selected_id_types or UNAVAILABLE_ID_TYPE in selected_id_types_overall:
        st.sidebar.caption("Unavailable is not NoID; missing source values are kept separately.")
    filtered=cached(filter_components, raw,samples=selected_samples,preparations=selected_preps, identified=which_id,
                               peptide_query=peptide_q,modification_query=mod_q,min_area=min_area,
                               min_confidence_pct=min_conf,id_types=selected_id_types,id_types_overall=selected_id_types_overall).reset_index(drop=True)

    with st.container(key="section_components"):
        section_title("2 · Component explorer", "components")
        excluded=st.session_state.setdefault("excluded_component_keys",set())
        selectable=filtered.copy()
        selectable.insert(0,"Selected",~component_keys(selectable).isin(excluded))
        selected_count=int(selectable["Selected"].sum())
        a,b,c,d=st.columns(4)
        a.metric("Experiments", filtered["experiment"].nunique())
        b.metric("RAW runs", filtered[["experiment","raw_file"]].drop_duplicates().shape[0])
        c.metric("Visible components",f"{len(filtered):,}")
        d.metric("Selected components",f"{selected_count:,}")
        st.caption("All visible components start selected. Uncheck rows you want to exclude, then click **Apply selection**. "
                   "The selection is remembered when you change filters. Unidentified components have no peptide sequence or confidence score.")

        # The version and visible keys change the editor key to prevent cached checkboxes
        # from overwriting a deliberate Select/Deselect All or Apply action.
        signature=hashlib.sha1((str(st.session_state.get('select_version',0))+"|"+
                                 "|".join(component_keys(filtered).tolist())).encode()).hexdigest()[:16]
        preferred_cols = [
            "Selected", "experiment", "sample", "raw_file", "preparation", "component_no",
            "identified", "id_type", "id_type_overall", "confidence_pct", "best_asr",
            "peptide_sequence", "modification", "site", "positions", "protein", "identification",
            "ms_area", "rt_min", "mz", "charge", "mono_mass_da", "avg_mass_da", "mono_mass_theo_da",
            "delta_ppm", "missed_cleavages", "asr", "rt_start_min", "rt_stop_min", "integration_type", "bf_ratio_label", "bf_ratio",
            "bf_max_condition", "bf_min_condition", "bf_max_ms_area", "bf_avg_ms_area_condition",
            "bf_cv_pct_condition", "comment", "bf_csv_source_file"
        ]
        selectable=selectable[[c for c in preferred_cols if c in selectable.columns] +
                              [c for c in selectable.columns if c not in preferred_cols]]
        if st.checkbox("Show component selection table", value=True, key="analysis_show_components",
                       help="Hide the large editor when working with comparison tables. Applied component exclusions are retained."):
            editor=edit_table(selectable,table_id="component_explorer",required=("Selected",),hide_index=True,width="stretch",height=390,
                                  disabled=[c for c in selectable.columns if c!="Selected"],
                                  column_config={"Selected":st.column_config.CheckboxColumn("Use in analysis",required=True)},
                                  key=f"components_{signature}")
            act_a,act_b,act_c=st.columns(3)
            if act_a.button("Apply selection",type="primary"):
                st.session_state["excluded_component_keys"]=update_exclusions(filtered,editor["Selected"],excluded)
                st.session_state["select_version"]=st.session_state.get("select_version",0)+1
                st.rerun()
            if act_b.button("Select all visible"):
                excluded.difference_update(component_keys(filtered).tolist())
                st.session_state["select_version"]=st.session_state.get("select_version",0)+1
                st.rerun()
            if act_c.button("Deselect all visible"):
                excluded.update(component_keys(filtered).tolist())
                st.session_state["select_version"]=st.session_state.get("select_version",0)+1
                st.rerun()

        selected=selected_rows(filtered,excluded)
        if filtered.empty and not dataset.data.empty:
            st.warning(f"No components match the current filters. {len(dataset.data):,} imported component records are still available. "
                       "Use Reset component filters in the sidebar to restore visibility without re-importing files.")
        st.caption(f"**Applied component selection:** {len(selected):,} of {len(filtered):,} visible rows. "
                   "You can also deselect whole peptide identifications within each analysis tab; "
                   "those exclusions are shared across tabs and report downloads.")
        with st.expander("Download Component Explorer tables",expanded=True):
            downloads(filtered,"component_explorer_visible",title="Visible components")
            downloads(selected,"component_explorer_selected",title="Selected components")

        # Audit view: all columns/rows exactly as originally exported by BioPharma
        # Finder, NOT recalculated from PMF and NOT affected by peptide checkboxes.
        if source_csv_tables and st.checkbox("Show original BF CSV audit", key="analysis_show_source_audit"):
            with st.expander("Original BioPharma Finder CSV · all source columns (audit)", expanded=True):
                st.caption("Preserves all original BF CSV columns, including condition ratios and %CV. "
                           "This is the original unfiltered export, not an analytical selection.")
                source_exp = st.selectbox("Original BF CSV experiment", list(source_csv_tables),
                                          key="bf_source_table_choice")
                original_bf = source_csv_tables[source_exp]
                st.caption(f"Original export: {len(original_bf):,} component rows × "
                           f"{len(original_bf.columns)} source columns")
                show_table(original_bf, table_id="source_audit", hide_index=True, width="stretch", height=350)
                downloads(original_bf, "original_bf_csv_view", title="Original BF CSV")

    # Component Explorer selection and peptide-level exclusion are separate.
    # Peptide selection is one shared set across all analysis tabs and RAW runs.
    excluded_peptides = st.session_state.setdefault("excluded_peptide_features",set())
    analysis_selected = apply_peptide_exclusions(selected,excluded_peptides)

    # RAW selection remains based on component-selected rows so that deselected
    # peptides can be reselected without losing their RAW runs from the picker.
    comparison_catalog = cached(run_catalog, selected)
    st.session_state['_perf_uv_context']=(dataset, analysis_selected, comparison_catalog)
    if uv_mapping_view == 'page':
        with uv_mapping_page_slot:
            with st.container(key="section_uv_mapping"):
                open_uv_mapping_page(analysis_selected, comparison_catalog, dataset)
        remember_settings(st.session_state)

        st.stop()
    module = st.radio("Analysis section", ["Peptide comparison", "Multi-sample & replicates", "Modifications", "Unidentified", "Export report"],
                      horizontal=True, key="analysis_active_module")
    need_comparison = module in ("Peptide comparison", "Multi-sample & replicates", "Export report")
    peptide_candidates = cached(peptide_inventory, selected) if module in ("Modifications", "Export report") else None
    comparison_reference = None
    comparison_targets = []
    selected_run_ids = []
    comparison_data = selected.iloc[0:0].copy()
    comparison_matrix = pd.DataFrame(columns=["feature"])
    comparison_wide = pd.DataFrame(columns=["feature", "peptide_sequence", "modification", "site", "positions", "protein"])
    comparison_wide_candidates = comparison_wide.copy()
    comparison_labeled_candidates = comparison_wide.copy()
    comparison_details = pd.DataFrame()
    comparison_summary = pd.DataFrame()
    comparison_labeled = pd.DataFrame()
    comparison_areas = pd.DataFrame()

    with st.container(key="section_compare"):
        with st.expander("3 · Choose RAW files for peptide comparison", expanded=True):
            st.write("Select **one reference RAW** and any number of **comparison RAW files**. "
                     "Only runs with the same preparation are eligible. "
                     "This selection controls the two comparison tabs and their exports, "
                     "without removing runs from Component Explorer or Modification Analysis.")
            if comparison_catalog.empty:
                st.info("No selected components are available. Check your filters or component selection.")
            else:
                run_options = comparison_catalog["run"].tolist()
                widget_options(st.session_state,"comparison_reference_run",run_options)
                comparison_reference = st.selectbox("Reference RAW run", run_options, key="comparison_reference_run")
                ref_prep = comparison_catalog.loc[
                    comparison_catalog["run"] == comparison_reference, "preparation"
                ].iloc[0]
                possible_comparisons = compatible_run_ids(comparison_catalog, comparison_reference)
                # Key depends on reference/available runs; switching the reference resets
                # the picker rather than keeping stale, incompatible RAW selections.
                picker_signature = hashlib.sha1((
                    str(st.session_state.get("comparison_session_epoch", 0)) + "|" +
                    comparison_reference + "|" + "|".join(possible_comparisons)
                ).encode()).hexdigest()[:12]
                comparison_targets = st.multiselect(
                    "Comparison RAW runs (select or deselect manually)",
                    options=possible_comparisons, default=possible_comparisons,
                    key=f"comparison_targets_{picker_signature}",
                )
                st.caption(f"Reference preparation: **{ref_prep}**. "
                           "Only RAW files with exactly this preparation are shown in the comparator picker.")
                if ref_prep == "Unspecified":
                    st.warning("Reference preparation is Unspecified. Assign Reduced or Non-reduced "
                               "in section 1 to reliably avoid comparing different preparation types.")
                if not comparison_targets:
                    st.info("Choose at least one comparison RAW file for fold-change tables and heatmaps.")
                selected_run_ids = [comparison_reference, *comparison_targets]
                show_table(comparison_catalog.loc[comparison_catalog["run"].isin(selected_run_ids)], table_id="comparison_runs",
                             width="stretch", hide_index=True)
                # Select run scope BEFORE peptide exclusion. Even if all identified
                # features in a RAW are unchecked, keep the RAW available for reselecting.
                if need_comparison:
                    comparison_data_candidates = select_comparison_runs(selected, comparison_reference, comparison_targets)
                    comparison_data = apply_peptide_exclusions(comparison_data_candidates, excluded_peptides)
                    comparison_matrix = cached(compare_runs, comparison_data, run_ids=selected_run_ids)
                    if not comparison_matrix.empty:
                        existing_columns = [c for c in selected_run_ids if c in comparison_matrix.columns]
                        comparison_matrix = comparison_matrix[["feature", *existing_columns]]
                    if module in ("Peptide comparison", "Export report"):
                        comparison_wide_candidates = cached(annotated_area_matrix, selected, comparison_reference, comparison_targets)
                    if module in ("Multi-sample & replicates", "Export report"):
                        comparison_labeled_candidates = cached(run_labeled_reference_matrix, selected, comparison_reference, comparison_targets)
                    if module in ("Peptide comparison", "Export report"):
                        comparison_details_candidates = cached(detailed_component_records, selected, comparison_reference, comparison_targets)
                    else: comparison_details_candidates = pd.DataFrame()
                    if module in ("Multi-sample & replicates", "Export report"):
                        comparison_summary_candidates = cached(detailed_reference_comparison, selected, comparison_reference, comparison_targets)
                    else: comparison_summary_candidates = pd.DataFrame()
                    # Derived tables use the same BF identification exclusion key, without
                    # deleting candidate rows needed to re-select peptides in any tab.
                    comparison_wide = filter_peptide_table(comparison_wide_candidates, excluded_peptides)
                    comparison_labeled = filter_peptide_table(comparison_labeled_candidates, excluded_peptides)
                    comparison_details = filter_peptide_table(comparison_details_candidates, excluded_peptides)
                    comparison_summary = filter_peptide_table(comparison_summary_candidates, excluded_peptides)
                    comparison_areas = cached(long_peptide_areas, comparison_data)

    if module in ("Modifications", "Export report"):
        mods=cached(modification_areas, analysis_selected)
    if module in ("Unidentified", "Export report"):
        unknown=cached(unidentified_summary, analysis_selected)

    if module == "Peptide comparison":
        st.write("**Only your chosen RAW runs** are shown below. Rows are matched using the full "
                 "BF peptide identification. MS areas are summed for duplicate components/charge "
                 "states; displayed RT is from the largest-area component per run. "
                 "All individual RT, m/z and charge measurements are preserved in the detailed table.")
        with st.container(border=True, key="peptide_comparison_panel"):
            section_title("Peptide selection and mapping", "mapping")
            st.write("**Select peptides directly in this table** (all checked initially). "
                     "Selection applies to every RAW and is shared across analysis tabs.")
            peptide_table_editor(comparison_wide_candidates,"peptide_comparison",height=370)
            downloads(comparison_wide, "comparison_annotated_matrix", title="Annotated comparison")
            st.caption("Mapping reads only the **applied** peptide checkboxes, component selection and "
                       "filters. Click Apply peptide selection first if you have just changed any checkboxes.")
            if st.button(MAPPING_BUTTON_LABEL, key="mapping_open_peptide_comparison",
                         disabled=comparison_catalog.empty):
                open_mapping_dialog(analysis_selected, dataset.data, dataset.experiments, comparison_catalog["run"].tolist())
            st.button("Merging UV and MS data", key="uv_mapping_open_peptide_comparison",
                      disabled=comparison_catalog.empty, on_click=set_mapping_view, args=("page",))
            st.button("Disulfide Mapping", key="ss_open_peptide_comparison", on_click=open_disulfide)
        st.write("**Every individual identified component**, including ID Type (RAW and overall), RT, sequence, "
                 "modification, site, confidence, charge, m/z and source run.")
        show_table(comparison_details, table_id="comparison_details", width="stretch", hide_index=True, height=320)
        downloads(comparison_details, "comparison_all_peptide_components", title="Individual components")
        if not comparison_areas.empty:
            features = sorted(comparison_areas["feature"].dropna().unique().tolist())
            widget_options(st.session_state,"analysis_feature_plot",features)
            feature = st.selectbox("Peptide / identification to plot", features,key="analysis_feature_plot")
            plot_data = comparison_areas.loc[comparison_areas["feature"] == feature].copy()
            fig = px.bar(plot_data, x="raw_file", y="ms_area", color="sample",
                         hover_data=["experiment", "preparation", "component_count"],
                         title=feature, labels={"ms_area": "MS Area", "raw_file": "RAW run"})
            chart(st,fig,"peptide_area",width="stretch")
            downloads(plot_data, "selected_peptide_areas")
            lazy_download(st, "⬇ Figure PNG", lambda: cached(static_bar_figure_bytes, plot_data, feature, "png"),
                               "peptide_comparison.png", "image/png")
            lazy_download(st, "⬇ Figure SVG", lambda: cached(static_bar_figure_bytes, plot_data, feature, "svg"),
                               "peptide_comparison.svg", "image/svg+xml")
            lazy_download(st, "⬇ Interactive HTML", lambda: cached(plotly_html_bytes, fig),
                               "peptide_comparison.html", "text/html")

    elif module == "Multi-sample & replicates":
        st.write("**Reference and comparison RAW files are selected in section 3 above.** "
                 "The table includes peptide sequence, modification, site, positions, protein, "
                 "reference/comparison areas, RT, m/z, charge, confidence and fold change. "
                 "RT/mz/charge/confidence refer to the dominant-area component in each run; "
                 "the detailed per-component table is downloadable above. "
                 "Fold change is not normalized for injection or digestion efficiency.")
        level = st.radio("Comparison level", ["Individual RAW files", "Sample means", "Group means"], horizontal=True, key="rep_cmp_level_ms")
        if level == "Individual RAW files":
            st.write("**Wide comparison — one row per peptide.** Every MS Area, RT, "
                     "Delta, Fold and Change (%) column is labeled with its RAW file; "
                     "the reference is marked **[REFERENCE]**. "
                     "Each additional RAW adds its own columns without mixing samples.")
        else:
            st.write("**Replicate-level comparison — one row per peptide.** Group means weight each independent Sample ID equally; Sample means average RAW injections. See the mean, SD, RSD and observed/expected n below.")
        if comparison_reference is None or not comparison_targets:
            st.info("Select a reference and one or more comparison RAW runs in section 3.")
        with st.container(border=True, key="multiplesample_comparison_panel"):
            section_title("Multi-sample comparison", "comparison")
            st.write("**Choose peptides to include**; all checked initially. "
                     "Excluded peptides can be rechecked here at any time.")
            if level == "Individual RAW files":
                peptide_table_editor(comparison_labeled_candidates,"multi_sample",height=390)
                downloads(comparison_labeled, "reference_comparison_by_raw", title="RAW-labeled comparison")
            else:
                from bpf_postprocess.ui.cleavage_panel import reveal
                if reveal("Individual RAW comparison · edit peptide selection", "ms_rep_raw_editor"):
                    peptide_table_editor(comparison_labeled_candidates,"multi_sample",height=390)
                    downloads(comparison_labeled, "reference_comparison_by_raw", title="RAW-labeled comparison")
            st.caption("Maps use **only applied selections** and build one protein coverage map "
                       "per chosen RAW. No unselected peptides contribute.")
            if st.button(MAPPING_BUTTON_LABEL, key="mapping_open_multi_sample",
                         disabled=comparison_catalog.empty):
                open_mapping_dialog(analysis_selected, dataset.data, dataset.experiments, comparison_catalog["run"].tolist())
            st.button("Merging UV and MS data", key="uv_mapping_open_multi_sample",
                      disabled=comparison_catalog.empty, on_click=set_mapping_view, args=("page",))
            st.button("Disulfide Mapping", key="ss_open_multi_sample", on_click=open_disulfide)
        if level != "Individual RAW files":
            st.markdown("**Replicate-level comparison**")
            from bpf_postprocess.processing.replicate_comparison import ms_observations
            from bpf_postprocess.ui.replicate_panel import render_replicate_panel
            quantitation = st.radio("Quantitation", ["Relative MS Area (%)", "Absolute MS Area"], horizontal=True, key="rep_cmp_quantity_ms")
            if selected_run_ids:
                obs = cached(ms_observations, comparison_data)
                obs = obs.assign(value=obs.relative_ms_area_pct) if quantitation == "Relative MS Area (%)" else obs
                st.caption("Relative MS Area uses each RAW's sum of selected identified finite nonnegative MS areas. It is not molar abundance. Applied peptide exclusions change this denominator.")
                render_replicate_panel(obs, comparison_catalog.loc[comparison_catalog.run.isin(selected_run_ids)], level, quantitation, "ms", comparison_reference)
        if level == "Individual RAW files":
            with st.expander("Detailed long-format table (one peptide × comparison RAW)"):
                st.caption("The reference_run and comparison_run columns explicitly identify both files "
                           "for every row; useful for sorting, statistics and software import.")
                show_table(comparison_summary, table_id="comparison_summary", width="stretch", hide_index=True, height=320)
                downloads(comparison_summary, "selected_reference_comparison", title="Long reference comparison")
            columns = [c for c in comparison_matrix.columns if c != "feature"]
            if not comparison_matrix.empty and len(columns) >= 2:
                st.write("**Heatmap** — log10(MS Area + 1) for the selected RAW runs only. "
                         "Missing identifications remain missing, not zero.")
                heatmap = comparison_matrix.set_index("feature")[columns]
                heatmap = heatmap.loc[heatmap.notna().sum(axis=1).sort_values(ascending=False).index]
                import numpy as np
                heatmap_log = np.log10(heatmap.clip(lower=0) + 1)
                heat = px.imshow(heatmap_log, aspect="auto", color_continuous_scale="Viridis",
                                 labels={"x": "RAW run", "y": "Identification", "color": "log10(Area+1)"})
                heat.update_layout(height=min(1100, max(350, 22 * len(heatmap_log))))
                chart(st,heat,"area_heatmap",width="stretch")
                lazy_download(st, "⬇ Heatmap HTML", lambda: cached(plotly_html_bytes, heat),
                                   "area_heatmap.html", "text/html")
                ha, hb = st.columns(2)
                with ha:
                    lazy_download(st, "⬇ Heatmap PNG", lambda: cached(heatmap_figure_bytes, comparison_matrix, "png"),
                                       "area_heatmap.png", "image/png")
                with hb:
                    lazy_download(st, "⬇ Heatmap SVG", lambda: cached(heatmap_figure_bytes, comparison_matrix, "svg"),
                                       "area_heatmap.svg", "image/svg+xml")
                downloads(comparison_matrix, "selected_heatmap_source_areas", title="Heatmap data")
            st.write("**Replicate statistics (run-weighted)** — based only on your selected RAW runs; "
                     "n=1 has undefined SD and RSD%.")
            group_by = st.radio("Group replicates by", ["sample", "sample_group"],
                                format_func=lambda x: "Sample ID" if x == "sample" else "Group (DS/DP/stressed/control)",
                                horizontal=True,key="analysis_group_by")
            stats = cached(replicate_statistics, comparison_data, by=group_by)
            show_table(stats, table_id="replicate_statistics", width="stretch", hide_index=True, height=300)
            downloads(stats, "selected_replicate_stats", title="Replicate statistics")
            if not comparison_areas.empty:
                chosen_feature = st.selectbox("Peptide for grouped comparison",
                                              sorted(comparison_areas["feature"].unique()), key="group_feature")
                group_data = comparison_areas.loc[comparison_areas["feature"] == chosen_feature].copy()
                groupfig = px.bar(group_data, x="sample", y="ms_area", color="preparation", barmode="group",
                                  hover_data=["raw_file", "experiment"], title=chosen_feature)
                chart(st,groupfig,"peptide_area",width="stretch")
                lazy_download(st, "⬇ Grouped plot PNG", lambda: cached(simple_bar_figure_bytes, 
                    group_data, "raw_file", "ms_area", "Grouped peptide areas", "png"),
                    "grouped_peptide_areas.png", "image/png")
                lazy_download(st, "⬇ Grouped plot HTML", lambda: cached(plotly_html_bytes, groupfig),
                                   "grouped_peptide_areas.html", "text/html")

    elif module == "Modifications":
        st.write("BF modification labels and MS Area per RAW run. The native PMF reader derives most labels and "
                 "peptide sequences from identification text, but does **not** reconstruct disulfide sites or connectivity.")
        if selected["source_type"].eq("resultsbpf").any():
            with st.expander("Modification annotation provenance", expanded=False):
                st.write("PMF modification fields are inferred, not decoded from dedicated PMF metadata. "
                         "Site-specific disulfide assignments require the BF CSV export or further parser validation.")
        st.write("**Choose peptide identifications for modification analysis**. "
                 "A checkbox removes that peptide from the modification-area and "
                 "relative-fraction calculations across all RAW runs.")
        peptide_table_editor(peptide_candidates,"modifications",height=330)
        st.write("**Modification MS Area summary (selected peptides)** — ID types are aggregated per RAW.")
        show_table(mods, table_id="modifications",width="stretch",hide_index=True,height=270)
        downloads(mods,"modification_areas",title="Modification areas")
        st.divider()
        st.write("**Relative modified-peptide MS Area (%)** — comparison of selected PTMs against unmodified "
                 "forms of the **same sequence/position-resolved peptide backbone**. This is not molar occupancy. "
                 "Gas-phase fragments, salts/adducts and unrelated species are excluded unless explicitly selected.")
        possible=sorted(set(analysis_selected.loc[analysis_selected["identified"],"modification"].fillna("").astype(str))-{ "", "None" })
        widget_options(st.session_state,"analysis_ptm_targets",possible,multiple=True)
        targets=st.multiselect("PTM labels to include in denominator and show as modified",
                               possible,default=[x for x in DEFAULT_PTMS if x in possible],key="analysis_ptm_targets")
        fractions=cached(modification_fractions, analysis_selected,targets)
        show_table(fractions, table_id="modification_fractions",width="stretch",hide_index=True,height=280)
        downloads(fractions,"relative_modification_ms_area",title="Relative modification")
        st.caption("If no unmodified reference identification exists for a backbone/run, the percentage is blank; "
                   "a missing peptide is not assigned 0% or 100% occupancy.")
        if not fractions.empty:
            ptm_to_plot = st.selectbox(
                "Modification chart", sorted(fractions["modification"].dropna().unique()),key="analysis_ptm_chart"
            )
            # Use the *modification fraction* table here, not the peptide-area
            # table from the previous tab. Undefined ratios must not become 0%.
            fraction_plot_data = fractions.loc[
                fractions["modification"] == ptm_to_plot
            ].copy()
            fraction_plot_data["modified_ms_area_pct"] = pd.to_numeric(
                fraction_plot_data["modified_ms_area_pct"], errors="coerce"
            )
            fraction_plot_data = fraction_plot_data.dropna(
                subset=["modified_ms_area_pct"]
            )
            if fraction_plot_data.empty:
                st.info(
                    "No quantifiable MS-area percentages for this modification. "
                    "The matching unmodified peptide may be absent or its denominator may be zero."
                )
            else:
                fig_mod = px.bar(
                    fraction_plot_data,
                    x="raw_file",
                    y="modified_ms_area_pct",
                    color="backbone",
                    barmode="group",
                    hover_data=["sample", "preparation"],
                    labels={"modified_ms_area_pct": "Modified MS Area (%)"},
                )
                chart(st,fig_mod,"ptm",width="stretch")

    elif module == "Unidentified":
        st.write("Unknown components have no peptide identification, so they are selected "
                 "**individually** (experiment + RAW + component number), not by peptide ID.")
        unidentified_component_editor(filtered)
        st.write("**Selected unidentified component summary** — NoID for CSV, Unavailable for undecoded PMF.")
        show_table(unknown, table_id="unknown_summary",width="stretch",hide_index=True)
        downloads(unknown,"unidentified_summary",title="Unknown summary")
        unknown_rows=analysis_selected.loc[~analysis_selected["identified"]].copy()
        downloads(unknown_rows,"unidentified_components",title="Selected unknown components")

    elif module == "Export report":
        st.write("**Review peptide selection before export.** All peptides are selected by default; "
                 "changes made here apply to all analytical tabs and the report.")
        peptide_table_editor(peptide_candidates,"export_report",height=310)
        st.write("**ID Type distribution** (selected component records; filterable with Confidence and MS Area).")
        show_table(id_type_summary(analysis_selected), table_id="id_summary", width="stretch", hide_index=True, height=220)
        downloads(id_type_summary(analysis_selected), "id_type_summary", title="ID Type summary")
        st.write("Export selected component data and derived tables as one Excel workbook. "
                 "When CSV exports were uploaded, the workbook also contains all original "
                 "BF source columns in separate experiment-specific audit sheets. "
                 "Raw MS files are never included. The analytical sheets contain only selected "
                 "peptides and components. **VisibleComponents** and **PeptideSelection** are "
                 "audit sheets that deliberately retain excluded rows or their checkbox state "
                 "so the selection can be reviewed.")
        export_selection=peptide_candidates.copy()
        if not export_selection.empty:
            export_selection.insert(0,"Selected",~export_selection["feature"].isin(excluded_peptides))
        tables={"SelectedComponents":analysis_selected,"VisibleComponents":filtered,
                "IDTypeSummary":id_type_summary(analysis_selected),
                "PeptideSelection":export_selection,
                "ComparisonRuns":comparison_catalog.loc[comparison_catalog["run"].isin(
                    [comparison_reference, *comparison_targets]
                )] if comparison_reference is not None else comparison_catalog,
                "DetailedPeptides":comparison_details,
                "AnnotatedMatrix":comparison_wide,"LabeledComparison":comparison_labeled,
                "ReferenceComparison":comparison_summary,
                "PeptideAreas":comparison_areas,"PeptideMatrix":comparison_matrix,
                "Modifications":mods,"Unidentified":unknown,"Runs":make_runs(analysis_selected)}
        # Source audit sheets deliberately preserve all raw BF CSV rows/columns,
        # regardless of active filters/checkboxes. Their names start with BF_ .
        for bf_experiment, bf_table in source_csv_tables.items():
            tables[f"BF_{bf_experiment}"] = bf_table
        lazy_download(st, "⬇ Download full Excel report",lambda: cached(excel_bytes, tables),
                           file_name="biopharma_postprocessing_report.xlsx",
                           mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
        downloads(analysis_selected,"report_selected_components",title="Report components")


# A requested compact modal is opened once; the main page remains available.
if uv_mapping_view == 'dialog':
    set_mapping_view('main')
    open_uv_mapping_dialog(analysis_selected, comparison_catalog, dataset)

remember_settings(st.session_state)

