import os
import html
import re
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt

from rdkit import Chem
from rdkit.Chem import Draw

from database_quality import (
    available_reference_column,
    coverage_table,
    database_quality_summary,
    reference_mask,
)
from database_comparison import comparison_export, comparison_table
from database_filters import (
    TARGET_CHALCOGENS,
    apply_advanced_filters,
    chalcogen_presence_mask,
    numeric_bounds,
)
from provenance_export import (
    citation_ready_record,
    doi_url,
    extract_doi,
    first_meaningful,
    record_doi,
    record_reference_value,
)
from query_manifest import (
    build_query_manifest,
    load_query_manifest,
    query_manifest_json,
    replay_configuration,
)
from public_labels import public_collection_label, sanitize_public_dataframe
from release_metadata import DATABASE_VERSION, SCIENTIFIC_CORE_VERSION
import streamlit.components.v1 as components

from use_cases import PRESETS, apply_preset
from structures_3d import (
    STRUCTURE_BUNDLES,
    coordinate_attribution,
    load_all_structure_blocks,
    structure_block_for,
    structure_viewer_html,
)
from structure_search import (
    MORGAN_N_BITS,
    MORGAN_RADIUS,
    SIMILARITY_METRIC,
    structure_search,
)


try:  # optional molecule editor; the SMILES box keeps working without it
    from streamlit_ketcher import st_ketcher
except Exception:  # pragma: no cover - depends on the deployment environment
    st_ketcher = None


def _file_signature(paths):
    """Size and modification time of the data files, so that cached data are reloaded when a file changes."""
    return tuple((str(p), os.path.getsize(p), os.path.getmtime(p)) for p in paths if os.path.exists(p))


@st.cache_data(show_spinner=False)
def _load_structure_blocks(signature):
    return load_all_structure_blocks()


def _structure_blocks():
    return _load_structure_blocks(_file_signature(STRUCTURE_BUNDLES))


FULL_DATABASE_PATHS = [
    "data/chalcogen_database_v1_master.csv.gz",
    "data/chalcogen_database_v1_master.csv",
]


def load_curated_database():
    return _load_curated_database(_file_signature(FULL_DATABASE_PATHS))


@st.cache_data(show_spinner=False)
def _load_curated_database(signature):
    for path in FULL_DATABASE_PATHS:
        if os.path.exists(path):
            compression = "gzip" if path.endswith(".gz") else "infer"
            return pd.read_csv(path, compression=compression), False, path

    return pd.DataFrame(), True, None


def _role_column(df):
    """Collection role column: Collection_Role from Database v1.4 on, Split_Role in older releases."""
    return "Collection_Role" if "Collection_Role" in df.columns else "Split_Role"


def _safe_unique(df, column):
    if column not in df.columns:
        return []
    return sorted([str(v) for v in df[column].dropna().unique()])


def _display_value(value, decimals=None):
    if value is None or pd.isna(value) or str(value).strip().lower() in {"", "nan", "none"}:
        return "—"
    if decimals is not None:
        try:
            return f"{float(value):.{decimals}f}"
        except (TypeError, ValueError):
            pass
    return str(value)


def _display_role(value):
    text = _display_value(value)
    if text == "Development/Training":
        return "Development"
    if text in ("Comparison Series", "External Validation"):
        return "External"
    if text == "Experimental Benchmark":
        return "Polymer"
    if text == "Literature Benchmark":
        return "Literature"
    return text


def _display_scope(value):
    mapping = {
        "Core_SSeTe": "Core S/Se/Te",
        "Control_NonSSeTe": "Non-core control",
        "O_Control": "O-only control",
    }
    return mapping.get(_display_value(value), _display_value(value))


def _display_collection(row):
    role = _display_role(row.get("Collection_Role", row.get("Split_Role")))
    if role == "Development":
        return "Development collection"
    if role == "External":
        return "External collection"
    if role == "Polymer":
        return "Polymer collection"
    if role == "Literature":
        return "Literature collection"
    return role


def _display_record_id(value):
    text = _display_value(value)
    if text.startswith("EROL_"):
        return text.replace("EROL_", "DEV_", 1)
    if text.startswith("HAKAN_"):
        return text.replace("HAKAN_", "EXT_", 1)
    return text


PUBLIC_APP_URL = "https://chalmoldb.streamlit.app"


def _linked_record_id():
    """Public record ID from a ?record=DEV_0001 / EXT_0148 / POL_0001 / LIT_0001 deep link, or None."""
    value = st.query_params.get("record")
    if not value:
        return None
    value = str(value).strip().upper()
    return value if re.fullmatch(r"(DEV|EXT|POL|LIT)_\d{4}", value) else None


def record_link(public_id):
    return f"{PUBLIC_APP_URL}/?page=database&record={public_id}"


def _record_label(row):
    record_id = _display_record_id(row.get("Record_ID", "Record"))
    system = row.get("System_Code")
    molecule = row.get("Molecule_Name")
    suffix = system if pd.notna(system) and str(system).strip() else molecule
    return f"{record_id} — {suffix}" if pd.notna(suffix) and str(suffix).strip() else record_id


def _field_line(label, value):
    return f"**{label}:** {_display_value(value)}"


def _display_count(value):
    if value is None or pd.isna(value):
        return "—"
    try:
        return str(int(float(value)))
    except (TypeError, ValueError):
        return _display_value(value)


def _display_method(value):
    text = _display_value(value)
    if text == "—":
        return text
    lowered = text.lower()
    if "source sdf quantum-chemical properties" in lowered:
        return "Quantum-chemical calculation (exact level not stated)"
    return text


def eg_definition(row):
    """What the Eg value of a record means, in one sentence."""
    if pd.isna(pd.to_numeric(row.get("Eg_eV"), errors="coerce")):
        if str(row.get("Record_ID", "")).startswith("POL_"):
            return "no DFT value for this polymer; Exp. Eg is the optical gap measured in the source article"
        return "no value in the source (see the curation note)"
    if str(row.get("Method", "")).startswith("CCSD(T)"):
        return ("fundamental gap from CCSD(T) ionization potential and electron affinity (IP − EA), "
                "as reported in the source; no orbital energies")
    if str(row.get("Record_ID", "")).startswith("POL_"):
        return ("HOMO–LUMO gap of the methyl-truncated oligomer computed for this polymer, as reported in the "
                "source; Exp. Eg is the experimental optical gap of the polymer")
    if str(row.get("Oligomer_n")).strip().lower() == "polymer":
        return ("polymer band gap extrapolated from the oligomer series to infinite chain length, "
                "as reported in the source; no HOMO/LUMO values")
    return "HOMO–LUMO gap (LUMO − HOMO) of the calculated structure, as reported in the source"


def level_of_theory(row):
    method = _display_method(row.get("Method"))
    basis = row.get("Basis_Set")
    level = f"{method}/{basis}" if pd.notna(basis) and str(basis).strip() else str(method)
    conditions = row.get("Solvent_or_Conditions")
    status = row.get("Solvent_or_Conditions_Status")
    if pd.notna(conditions) and str(conditions).strip():
        conditions = str(conditions)
        level += f", solvation {conditions}" if conditions == "not stated in source" else f", {conditions}"
    elif pd.notna(status) and str(status).strip() == "not stated in source":
        level += ", solvation not stated in source"
    return level


def eg_context_html(row):
    return (
        '<div class="eg-context">'
        f"<div><b>Eg:</b> {html.escape(eg_definition(row))}.</div>"
        f"<div><b>Level of theory:</b> {html.escape(level_of_theory(row))}. "
        "Compare Eg values within one level of theory and set of conditions; values from different levels "
        "are not directly comparable.</div></div>"
    )


def _render_record_detail(row):
    record_id = _display_record_id(row.get("Record_ID"))
    collection = _display_collection(row)
    chalcogen = _display_value(row.get("Chalcogen_Type"))
    smiles = row.get("Canonical_SMILES")
    reference_column, reference_value = record_reference_value(row)
    reference_link = doi_url(record_doi(row, reference_value))

    st.markdown(
        f"""
        <div class="record-heading">
          <div class="record-id">{html.escape(str(record_id))}</div>
          <div class="record-meta">{html.escape(str(collection))} · {html.escape(str(chalcogen))}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    with st.container(border=True):
        left, right = st.columns([0.88, 2.35], gap="large")

        with left:
            if pd.notna(smiles) and str(smiles).strip():
                mol = Chem.MolFromSmiles(str(smiles))
                if mol is not None:
                    st.image(Draw.MolToImage(mol, size=(360, 245)), use_container_width=True)
                else:
                    st.info("The standardized structure could not be rendered.")

                st.markdown('<div class="detail-label">Canonical SMILES</div>', unsafe_allow_html=True)
                st.code(str(smiles), language=None)
            else:
                st.info("Exact standardized structure is not available for this record.")

        with right:
            molecule_system = first_meaningful(row.get("Molecule_Name"), row.get("System_Code"))
            identity_html = f"""
            <div class="detail-section">
              <div class="detail-section-title">Identity</div>
              <div class="detail-field-grid detail-field-grid-3">
                <div class="detail-field"><span>Database ID</span><strong>{html.escape(str(_display_value(record_id)))}</strong></div>
                <div class="detail-field"><span>Molecule / system</span><strong>{html.escape(str(_display_value(molecule_system)))}</strong></div>
                <div class="detail-field"><span>InChIKey</span><strong>{html.escape(str(_display_value(row.get("InChIKey"))))}</strong></div>
              </div>
            </div>
            """
            st.markdown(identity_html, unsafe_allow_html=True)

            st.markdown('<div class="detail-section-title detail-metric-title">Electronic properties</div>', unsafe_allow_html=True)
            e1, e2, e3, e4 = st.columns(4)
            e1.metric("HOMO (eV)", _display_value(row.get("HOMO_eV"), 3))
            e2.metric("LUMO (eV)", _display_value(row.get("LUMO_eV"), 3))
            e3.metric("Eg (eV)", _display_value(row.get("Eg_eV"), 3))
            e4.metric("Exp. Eg (eV)", _display_value(row.get("Experimental_Eg_eV"), 3))
            extra = [(label, row.get(col)) for label, col in (
                ("Exp. HOMO (eV)", "Experimental_HOMO_eV"), ("Exp. LUMO, derived (eV)", "Experimental_LUMO_Derived_eV"),
                ("TD-DFT S1 (eV)", "TDDFT_S1_eV")) if pd.notna(pd.to_numeric(row.get(col), errors="coerce"))]
            if extra:
                for col, (label, value) in zip(st.columns(4), extra):
                    col.metric(label, _display_value(value, 3))
            st.markdown(eg_context_html(row), unsafe_allow_html=True)

            donor_acceptor = " / ".join(
                [
                    str(v)
                    for v in [row.get("Donor_ID"), row.get("Acceptor_ID")]
                    if pd.notna(v) and str(v).strip()
                ]
            ) or "—"

            reference_text = _display_value(reference_value)
            if reference_link:
                reference_html = (
                    f'<a href="{html.escape(reference_link)}" target="_blank" '
                    f'rel="noopener noreferrer">{html.escape(reference_text)}</a>'
                )
            else:
                reference_html = html.escape(str(reference_text))

            detail_html = f"""
            <div class="detail-bottom-grid">
              <div class="detail-subcard">
                <div class="detail-section-title">Chalcogen environment</div>
                <div class="compact-fields">
                  <div><span>S count</span><strong>{html.escape(_display_count(row.get("S_Count")))}</strong></div>
                  <div><span>Se count</span><strong>{html.escape(_display_count(row.get("Se_Count")))}</strong></div>
                  <div><span>Te count</span><strong>{html.escape(_display_count(row.get("Te_Count")))}</strong></div>
                  <div><span>Type</span><strong>{html.escape(str(_display_value(row.get("Chalcogen_Type"))))}</strong></div>
                </div>
              </div>
              <div class="detail-subcard">
                <div class="detail-section-title">Provenance</div>
                <div class="compact-fields provenance-fields">
                  <div><span>Collection source</span><strong>{html.escape(str(public_collection_label(row.get("Collection_Role", row.get("Split_Role")), row.get("Dataset_Owner"))))}</strong></div>
                  <div><span>Donor / Acceptor</span><strong>{html.escape(donor_acceptor)}</strong></div>
                  <div><span>Method</span><strong>{html.escape(str(_display_method(row.get("Method"))))}</strong></div>
                  <div><span>Basis set</span><strong>{html.escape(str(_display_value(row.get("Basis_Set"))))}</strong></div>
                  <div><span>Reference / DOI</span><strong>{reference_html}</strong></div>
                </div>
              </div>
            </div>
            """
            st.markdown(detail_html, unsafe_allow_html=True)

            with st.expander("Additional record metadata", expanded=False):
                row_df = row.to_frame().T
                reference_column = available_reference_column(row_df)
                metadata = {
                    "Collection": collection,
                    "Collection source": public_collection_label(row.get("Collection_Role", row.get("Split_Role")), row.get("Dataset_Owner")),
                    "Scope": _display_scope(row.get("Scope_Flag")),
                    "Unit type": row.get("Unit_Type"),
                    "Oligomer n": row.get("Oligomer_n"),
                    "Conditions": (row.get("Solvent_or_Conditions")
                                   if pd.notna(row.get("Solvent_or_Conditions"))
                                   else row.get("Solvent_or_Conditions_Status")),
                    "Oligomer termination": row.get("Oligomer_Termination"),
                    "Same-level Eg range (eV)": row.get("Same_Level_Eg_Range_eV"),
                    "Exp. LUMO basis": row.get("Experimental_LUMO_Basis"),
                    "Structure availability": row.get("Structure_Availability"),
                    "Curation status": row.get("Curation_Status"),
                    "Curation note": row.get("Curation_Note"),
                    "Repeat unit SMILES": row.get("Repeat_Unit_SMILES"),
                    "Source monomer SMILES": row.get("Source_Monomer_SMILES"),
                    "Experimental Eg source": row.get("Experimental_Eg_Source"),
                    "Repeated structure": row.get("Duplicate_Flag"),
                    "Source method description": row.get("Method"),
                    "Reference / DOI": row.get(reference_column) if reference_column else None,
                }
                st.dataframe(
                    pd.DataFrame(
                        [{"Field": key, "Value": _display_value(value)} for key, value in metadata.items()]
                    ),
                    use_container_width=True,
                    hide_index=True,
                )

            st.caption("Permanent link to this record")
            st.code(record_link(record_id), language=None)

            citation_df = citation_ready_record(
                row=row,
                public_record_id=record_id,
            )
            st.download_button(
                "Download citation-ready record CSV",
                citation_df.to_csv(index=False).encode("utf-8"),
                f"{record_id}_citation_record.csv",
                "text/csv",
                key=f"citation_record_{record_id}",
            )

            sdf_block = structure_block_for(row.get("Record_ID"), _structure_blocks())
            if sdf_block:
                if st.toggle("Show interactive 3D structure", key=f"structure_3d_view_{record_id}"):
                    viewer_html = structure_viewer_html(sdf_block)
                    if viewer_html:
                        components.html(viewer_html, height=380)
                        st.caption("Drag to rotate, scroll to zoom. Hydrogens shown; coordinates as in the SDF file.")
                    else:
                        st.info("The 3D viewer is not available in this environment; download the SDF file instead.")
                st.download_button(
                    "Download 3D structure (SDF)",
                    sdf_block.encode("utf-8"),
                    f"{record_id}_3D.sdf",
                    "chemical/x-mdl-sdfile",
                    key=f"structure_3d_{record_id}",
                )
                attribution = coordinate_attribution(sdf_block)
                if attribution:
                    st.caption(attribution)


def _public_table(df):
    preferred_columns = [
        "Record_ID", "Molecule_Name", "System_Code", "Unit_Type", "Chalcogen_Type",
        "Structure Similarity", "Eg_eV", "HOMO_eV", "LUMO_eV",
    ]
    existing = [c for c in preferred_columns if c in df.columns]
    table = df[existing].copy()

    table = table.rename(columns={
        "Record_ID": "Database ID",
        "Molecule_Name": "Molecule / system",
        "System_Code": "System",
        "Unit_Type": "Unit type",
        "Chalcogen_Type": "Chalcogen",
        "Structure Similarity": "Similarity",
        "Eg_eV": "Eg (eV)",
        "HOMO_eV": "HOMO (eV)",
        "LUMO_eV": "LUMO (eV)",
    })

    if "Database ID" in table.columns:
        table["Database ID"] = table["Database ID"].map(_display_record_id)

    if "Molecule / system" in table.columns and "System" in table.columns:
        table["Molecule / system"] = table["Molecule / system"].where(
            table["Molecule / system"].notna(), table["System"]
        )
        table = table.drop(columns=["System"])
    elif "System" in table.columns and "Molecule / system" not in table.columns:
        table = table.rename(columns={"System": "Molecule / system"})

    # Oligomer series (monomer ... polymer) share a system code; without the unit
    # type they read as duplicate systems. Shown only when the results contain it.
    if "Unit type" in table.columns and not table["Unit type"].notna().any():
        table = table.drop(columns=["Unit type"])

    for column in table.columns:
        if column in {"Eg (eV)", "HOMO (eV)", "LUMO (eV)", "Similarity"}:
            table[column] = table[column].map(lambda value: _display_value(value, 3))
        else:
            table[column] = table[column].map(_display_value)

    return table


def _apply_search(df, query):
    if not query:
        return df

    searchable = [
        c for c in [
            "Record_ID", "Molecule_Name", "Donor_ID", "Acceptor_ID",
            "System_Code", "InChIKey", "Canonical_SMILES",
            "Method", "Basis_Set", "Curation_Status",
            "DOI_or_Reference", "DOI", "Reference", "Source_Reference", "Citation",
        ]
        if c in df.columns
    ]

    mask = pd.Series(False, index=df.index)
    for column in searchable:
        mask = mask | df[column].astype(str).str.contains(
            query, case=False, na=False, regex=False
        )

    if "Record_ID" in df.columns:
        public_ids = df["Record_ID"].map(_display_record_id)
        mask = mask | public_ids.str.contains(
            query, case=False, na=False, regex=False
        )

    return df[mask]


def _render_comparison_structure(row, title):
    st.markdown(f"**{title}**")
    record_id = _display_record_id(row.get("Record_ID"))
    molecule_system = row.get("Molecule_Name")
    if pd.isna(molecule_system) or not str(molecule_system).strip():
        molecule_system = row.get("System_Code")

    st.caption(
        f"{record_id} · {_display_value(molecule_system)} · "
        f"{_display_value(row.get('Chalcogen_Type'))}"
    )

    smiles = row.get("Canonical_SMILES")
    if pd.notna(smiles) and str(smiles).strip():
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is not None:
            st.image(
                Draw.MolToImage(mol, size=(360, 235)),
                use_container_width=True,
            )
        st.code(str(smiles), language=None)
    else:
        st.info("Exact standardized structure is not available for this record.")

    p1, p2, p3 = st.columns(3)
    p1.metric("HOMO (eV)", _display_value(row.get("HOMO_eV"), 3))
    p2.metric("LUMO (eV)", _display_value(row.get("LUMO_eV"), 3))
    p3.metric("Eg (eV)", _display_value(row.get("Eg_eV"), 3))

    st.caption(
        f"Experimental Eg: {_display_value(row.get('Experimental_Eg_eV'))} · "
        f"Method: {_display_method(row.get('Method'))} · "
        f"Basis: {_display_value(row.get('Basis_Set'))}"
    )


def _render_record_comparison(filtered):
    if len(filtered) < 2:
        return

    record_lookup = {
        _record_label(row): row
        for _, row in filtered.iterrows()
    }
    labels = list(record_lookup.keys())

    with st.expander("Compare records", expanded=False):
        st.caption(
            "Compare two curated records descriptively. Property differences do not "
            "establish causal structure-property relationships."
        )
        with st.form("database_compare_form"):
            c1, c2 = st.columns(2)
            with c1:
                reference_label = st.selectbox(
                    "Reference record",
                    labels,
                    key="database_compare_reference",
                )
            with c2:
                candidate_options = [
                    label for label in labels if label != reference_label
                ]
                candidate_label = st.selectbox(
                    "Candidate record",
                    candidate_options,
                    key="database_compare_candidate",
                )
            submitted = st.form_submit_button("Compare selected records")

        if not submitted:
            st.caption("Choose two records and press Compare selected records.")
            return

        reference_row = record_lookup[reference_label]
        candidate_row = record_lookup[candidate_label]

        st.session_state["database_compare_last_reference"] = reference_label
        st.session_state["database_compare_last_candidate"] = candidate_label

        left, right = st.columns(2, gap="large")
        with left:
            _render_comparison_structure(
                reference_row,
                f"Reference · {_display_record_id(reference_row.get('Record_ID'))}",
            )
        with right:
            _render_comparison_structure(
                candidate_row,
                f"Candidate · {_display_record_id(candidate_row.get('Record_ID'))}",
            )

        st.markdown(
            '<div class="section-rule-title">Property and provenance comparison</div>',
            unsafe_allow_html=True,
        )
        comparison_df = comparison_table(reference_row, candidate_row)
        if not comparison_df.empty:
            st.dataframe(
                comparison_df,
                use_container_width=True,
                hide_index=True,
            )

        reference_column = available_reference_column(filtered)
        export_df = comparison_export(
            reference_row=reference_row,
            candidate_row=candidate_row,
            reference_public_id=_display_record_id(reference_row.get("Record_ID")),
            candidate_public_id=_display_record_id(candidate_row.get("Record_ID")),
            reference_column=reference_column,
        )
        st.download_button(
            "Download comparison CSV",
            export_df.to_csv(index=False).encode("utf-8"),
            (
                f"{_display_record_id(reference_row.get('Record_ID'))}_vs_"
                f"{_display_record_id(candidate_row.get('Record_ID'))}_comparison.csv"
            ),
            "text/csv",
            key="download_database_comparison",
        )


def _render_results(filtered, is_preview):
    st.markdown(
        f'<div class="result-count">{len(filtered):,} matching record{"" if len(filtered) == 1 else "s"}</div>',
        unsafe_allow_html=True,
    )

    st.dataframe(
        _public_table(filtered),
        use_container_width=True,
        hide_index=True,
        height=420,
    )

    if filtered.empty:
        st.info("No records match the current search and filters.")
        return

    _render_record_comparison(filtered)

    st.divider()
    st.markdown('<div class="section-rule-title">Inspect a record</div>', unsafe_allow_html=True)
    record_lookup = {
        _record_label(row): row
        for _, row in filtered.iterrows()
    }
    labels = list(record_lookup.keys())
    selected = st.selectbox(
        "Record",
        labels,
        label_visibility="collapsed",
    )
    row = record_lookup[selected]
    _render_record_detail(row)

    if not is_preview:
        st.divider()
        st.download_button(
            "Download filtered records",
            sanitize_public_dataframe(filtered).to_csv(index=False).encode("utf-8"),
            "chalcogen_database_filtered.csv",
            "text/csv",
        )


def _style_axes(ax, ylabel="Records"):
    ax.set_facecolor("#FFFFFF")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#CBD6DF")
    ax.spines["bottom"].set_color("#CBD6DF")
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.tick_params(axis="both", colors="#35516A", labelsize=8.5)
    ax.set_ylabel(ylabel, color="#50677B", fontsize=8.5, labelpad=7)
    ax.grid(axis="y", color="#DCE5EC", linestyle=":", linewidth=0.55, alpha=0.8)
    ax.set_axisbelow(True)


def _render_statistics(df):
    st.markdown('<div class="section-rule-title">Distribution overview</div>', unsafe_allow_html=True)
    st.caption(f"Descriptive overview of Database v{DATABASE_VERSION}.")

    stat1, stat2 = st.columns(2, gap="medium")

    with stat1:
        if _role_column(df) in df.columns:
            with st.container(border=True):
                role = df[_role_column(df)].map(_display_role).value_counts()
                fig, ax = plt.subplots(figsize=(5.2, 2.55))
                fig.patch.set_facecolor("#FFFFFF")
                x = list(range(len(role)))
                role_colors = ["#1F4E79", "#5DA9E9", "#8FB8DE", "#B7D3EA"]
                bars = ax.bar(
                    x,
                    role.values,
                    color=[role_colors[i % len(role_colors)] for i in range(len(role))],
                    edgecolor="#315C7D",
                    linewidth=0.65,
                    width=0.68,
                )
                for bar in bars:
                    ax.text(
                        bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + max(role.values) * 0.022,
                        f"{int(bar.get_height()):,}",
                        ha="center",
                        va="bottom",
                        fontsize=8.5,
                        color="#334155",
                    )
                ax.set_xticks(x)
                ax.set_xticklabels(role.index)
                ax.set_title("Collection composition", loc="left", fontsize=10, fontweight="semibold", color="#163A5B", pad=8)
                ax.margins(y=0.12)
                _style_axes(ax)
                fig.tight_layout(pad=0.9)
                st.pyplot(fig, use_container_width=True)
                plt.close(fig)

    with stat2:
        if all(c in df.columns for c in ["S_Count", "Se_Count", "Te_Count"]):
            def _element_presence(element, count_column):
                # Shared with the advanced filter so statistics and filtering agree.
                return int(chalcogen_presence_mask(df, element).sum())

            with st.container(border=True):
                counts = pd.Series({
                    "S": _element_presence("S", "S_Count"),
                    "Se": _element_presence("Se", "Se_Count"),
                    "Te": _element_presence("Te", "Te_Count"),
                })
                fig, ax = plt.subplots(figsize=(5.2, 2.55))
                fig.patch.set_facecolor("#FFFFFF")
                x = list(range(len(counts)))
                element_colors = ["#D6A400", "#0F766E", "#6B4C8A"]
                bars = ax.bar(
                    x,
                    counts.values,
                    color=element_colors,
                    edgecolor="#315C7D",
                    linewidth=0.65,
                    width=0.68,
                )
                for bar in bars:
                    ax.text(
                        bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + max(counts.values) * 0.022,
                        f"{int(bar.get_height()):,}",
                        ha="center",
                        va="bottom",
                        fontsize=8.5,
                        color="#334155",
                    )
                ax.set_xticks(x)
                ax.set_xticklabels(counts.index)
                ax.set_title("Chalcogen coverage", loc="left", fontsize=10, fontweight="semibold", color="#163A5B", pad=8)
                ax.margins(y=0.12)
                _style_axes(ax)
                fig.tight_layout(pad=0.9)
                st.pyplot(fig, use_container_width=True)
                plt.close(fig)

    if "Eg_eV" in df.columns:
        eg = pd.to_numeric(df["Eg_eV"], errors="coerce").dropna()
        if not eg.empty:
            with st.container(border=True):
                fig, ax = plt.subplots(figsize=(10.6, 2.95))
                fig.patch.set_facecolor("#FFFFFF")
                ax.hist(
                    eg,
                    bins=16,
                    color="#5DA9E9",
                    edgecolor="#315C7D",
                    linewidth=0.65,
                )
                ax.set_xlabel("Eg (eV)", color="#50677B", fontsize=8.5)
                ax.set_title("Eg distribution", loc="left", fontsize=10, fontweight="semibold", color="#163A5B", pad=8)
                _style_axes(ax)
                fig.tight_layout(pad=0.9)
                st.pyplot(fig, use_container_width=True)
                plt.close(fig)



def _valid_choice(value, options, fallback="All"):
    return value if value in options else fallback


def _clamp(value, lower, upper):
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        numeric = float(lower)
    return min(max(numeric, float(lower)), float(upper))


def _apply_replay_manifest_to_session(manifest, df):
    """Map a validated query manifest onto Streamlit widget state safely."""
    config = replay_configuration(manifest)
    filters = config.get("filters") or {}

    st.session_state["database_text_query"] = config.get("text_query", "")
    st.session_state["database_structure_query"] = config.get("structure_query", "")

    mode = config.get("structure_mode", "Exact")
    st.session_state["database_structure_mode"] = (
        mode if mode in {"Exact", "Substructure", "Similarity"} else "Exact"
    )
    st.session_state["database_structure_threshold"] = _clamp(
        config.get("minimum_similarity", 0.40), 0.0, 1.0
    )
    st.session_state["database_structure_top_n"] = int(
        _clamp(config.get("maximum_results", 50), 1, 250)
    )

    split_options = ["All"] + _safe_unique(df, _role_column(df))
    scope_options = ["All"] + _safe_unique(df, "Scope_Flag")
    chalcogen_options = ["All"] + _safe_unique(df, "Chalcogen_Type")

    st.session_state["browse_collection"] = _valid_choice(
        filters.get("collection", "All"), split_options
    )
    st.session_state["browse_scope"] = _valid_choice(
        filters.get("scope", "All"), scope_options
    )
    st.session_state["browse_chalcogen"] = _valid_choice(
        filters.get("chalcogen", "All"), chalcogen_options
    )
    st.session_state["browse_eg"] = _valid_choice(
        filters.get("eg", "All"), ["All", "Available", "Missing"]
    )
    st.session_state["browse_reference"] = _valid_choice(
        filters.get("reference_or_doi", "All"), ["All", "Available", "Missing"]
    )

    numeric_ranges = filters.get("advanced_numeric_ranges") or {}
    for column in ("HOMO_eV", "LUMO_eV", "Eg_eV"):
        lower_bound, upper_bound = numeric_bounds(df, column)
        enabled = column in numeric_ranges and lower_bound is not None
        st.session_state[f"advanced_enable_{column}"] = enabled
        if lower_bound is None:
            continue
        bounds = numeric_ranges.get(column, [lower_bound, upper_bound])
        if not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
            bounds = [lower_bound, upper_bound]
        low = _clamp(bounds[0], lower_bound, upper_bound)
        high = _clamp(bounds[1], lower_bound, upper_bound)
        st.session_state[f"advanced_min_{column}"] = min(low, high)
        st.session_state[f"advanced_max_{column}"] = max(low, high)

    minimum_counts = filters.get("advanced_minimum_counts") or {}
    for column in ("S_Count", "Se_Count", "Te_Count"):
        _, max_count = numeric_bounds(df, column)
        enabled = column in minimum_counts and max_count is not None
        st.session_state[f"advanced_enable_{column}"] = enabled
        if max_count is None:
            continue
        value = int(_clamp(minimum_counts.get(column, 0), 0, max(0, int(max_count))))
        st.session_state[f"advanced_min_{column}"] = value

    required = filters.get("advanced_required_chalcogens") or []
    st.session_state["advanced_required_chalcogens"] = [
        element for element in required if element in TARGET_CHALCOGENS
    ]

    categorical = filters.get("advanced_categorical") or {}
    categorical_specs = {
        "Method": "advanced_method",
        "Basis_Set": "advanced_basis",
        "Curation_Status": "advanced_curation_status",
    }
    for column, state_key in categorical_specs.items():
        options = ["All"] + _safe_unique(df, column)
        st.session_state[state_key] = _valid_choice(
            categorical.get(column, "All"), options
        )

    manifest_db = str(config.get("manifest_database_version") or "")
    manifest_core = str(config.get("manifest_scientific_core_version") or "")
    warning_parts = []
    if manifest_db and manifest_db != str(DATABASE_VERSION):
        warning_parts.append(
            f"database v{manifest_db} → current v{DATABASE_VERSION}"
        )
    if manifest_core and manifest_core != str(SCIENTIFIC_CORE_VERSION):
        warning_parts.append(
            f"scientific core {manifest_core} → current {SCIENTIFIC_CORE_VERSION}"
        )

    if warning_parts:
        st.session_state["query_replay_notice"] = (
            "Query restored with release differences: " + "; ".join(warning_parts) + "."
        )
    else:
        st.session_state["query_replay_notice"] = "Query restored from manifest."


def display_database_browser():
    st.markdown(
        """
        <style>
        div[data-testid="stTextInput"] input {
            background: #FFFFFF !important;
            border: 1px solid #D9DEE7 !important;
            box-shadow: none !important;
        }
        div[data-testid="stTextInput"] input:focus {
            border-color: #1F4E79 !important;
            box-shadow: 0 0 0 1px #1F4E79 !important;
        }
        .result-count {
            color: #163A5B;
            font-size: .88rem;
            font-weight: 600;
            margin: .15rem 0 .45rem 0;
        }
        .record-heading {
            margin: .2rem 0 .65rem 0;
        }
        .record-id {
            color: #172033;
            font-size: 1.14rem;
            font-weight: 750;
            letter-spacing: -.01em;
        }
        .record-meta {
            color: #6B7280;
            font-size: .82rem;
            margin-top: .18rem;
        }
        .detail-label {
            color: #6B7280;
            font-size: .76rem;
            font-weight: 600;
            margin: .15rem 0 .35rem 0;
        }
        .detail-section {
            padding-bottom: .85rem;
            border-bottom: 1px solid #E5EAF0;
            margin-bottom: .85rem;
        }
        .detail-section-title {
            color: #163A5B;
            font-size: .92rem;
            font-weight: 750;
            letter-spacing: -.01em;
            margin-bottom: .58rem;
        }
        .detail-metric-title {
            margin-top: .05rem;
            margin-bottom: .45rem;
        }
        .eg-context {
            color: #50677B;
            font-size: .82rem;
            line-height: 1.45;
            background: #F5F8FB;
            border-left: 3px solid #9FB4C8;
            border-radius: 6px;
            padding: .5rem .75rem;
            margin: -.2rem 0 .9rem 0;
        }
        .eg-context b {
            color: #163A5B;
            font-weight: 650;
        }
        .detail-field-grid {
            display: grid;
            gap: .75rem;
        }
        .detail-field-grid-3 {
            grid-template-columns: repeat(3, minmax(0, 1fr));
        }
        .detail-field {
            min-width: 0;
        }
        .detail-field span,
        .compact-fields span {
            display: block;
            color: #788493;
            font-size: .72rem;
            margin-bottom: .13rem;
            word-spacing: .12em;
        }
        .detail-field strong,
        .compact-fields strong {
            display: block;
            color: #172033;
            font-size: .82rem;
            font-weight: 650;
            line-height: 1.38;
            overflow-wrap: anywhere;
        }
        .detail-bottom-grid {
            display: grid;
            grid-template-columns: .9fr 1.1fr;
            gap: .75rem;
            margin-top: .85rem;
        }
        .detail-subcard {
            border: 1px solid #E2E9EF;
            border-radius: 8px;
            background: #FBFCFD;
            padding: .8rem .9rem;
        }
        .compact-fields {
            display: grid;
            grid-template-columns: repeat(2, minmax(0, 1fr));
            gap: .58rem .8rem;
        }
        .provenance-fields {
            grid-template-columns: 1fr;
        }
        div[data-testid="stCode"] pre {
            white-space: pre !important;
            overflow-x: auto !important;
            font-size: .78rem !important;
        }
        @media (max-width: 760px) {
            .detail-field-grid-3,
            .detail-bottom-grid,
            .compact-fields {
                grid-template-columns: 1fr;
            }
        }
        </style>
        """,
        unsafe_allow_html=True,
    )
    st.markdown(
        """
        <div class="page-intro">
          <div class="page-eyebrow">Curated records</div>
          <div class="page-title">Database</div>
          <div class="page-description">Browse curated records and inspect molecular identity, electronic properties, chalcogen context and record-level provenance.</div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    df, is_preview, source_path = load_curated_database()
    if df.empty:
        st.warning("The curated database file is not available in this build.")
        return

    preset = str(st.query_params.get("preset", "") or "")
    if preset and st.session_state.get("database_applied_preset") != preset:
        if apply_preset(preset, st.session_state, numeric_bounds(df, "Eg_eV")):
            st.session_state["database_applied_preset"] = preset
            st.session_state["query_replay_notice"] = f"Example loaded: {PRESETS[preset]['title']}."

    total = len(df)
    core = int(
        (df["Scope_Flag"].astype(str) == "Core_SSeTe").sum()
    ) if "Scope_Flag" in df.columns else 0
    unique = int(
        df["InChIKey"].dropna().astype(str).replace("", pd.NA).dropna().nunique()
    ) if "InChIKey" in df.columns else 0
    eg_count = int(df["Eg_eV"].notna().sum()) if "Eg_eV" in df.columns else 0

    st.caption(
        f"{total:,} records · {core:,} core S/Se/Te · "
        f"{unique:,} unique standardized structures · {eg_count:,} Eg values"
    )

    if is_preview:
        st.info("A preview dataset is loaded in this build.")

    replay_notice = st.session_state.pop("query_replay_notice", None)
    if replay_notice:
        if "release differences" in replay_notice:
            st.warning(replay_notice)
        else:
            st.success(replay_notice)

    with st.expander("Replay saved query", expanded=False):
        st.caption(
            "Upload a ChalMolDB query manifest to restore its text, structure and "
            "filter configuration. The query is re-run against the current database release."
        )
        replay_file = st.file_uploader(
            "Query manifest JSON",
            type=["json"],
            key="database_query_replay_upload",
        )
        replay_button = st.button(
            "Restore query",
            disabled=replay_file is None,
            key="database_query_replay_apply",
        )
        if replay_button and replay_file is not None:
            try:
                manifest = load_query_manifest(replay_file.getvalue())
                _apply_replay_manifest_to_session(manifest, df)
                st.rerun()
            except (UnicodeDecodeError, ValueError) as error:
                st.error(str(error))

    structure_query = ""
    structure_mode = "Exact"
    minimum_similarity = 0.40
    structure_top_n = 50

    with st.expander("Structure search", expanded=False):
        st.caption(
            "Search standardized curated structures by exact identity, graph substructure "
            "or Morgan/Tanimoto fingerprint similarity."
        )
        if st_ketcher is not None and st.toggle(
            "Draw structure", value=False, key="database_draw_structure",
            help="Draw a query in the Ketcher editor and press Apply; the SMILES field is filled automatically.",
        ):
            drawn = st_ketcher(
                st.session_state.get("database_structure_query", ""),
                height=420,
                key="database_ketcher",
            )
            if drawn and drawn != st.session_state.get("database_last_drawn_smiles"):
                st.session_state["database_last_drawn_smiles"] = drawn
                st.session_state["database_structure_query"] = drawn

        structure_query = st.text_input(
            "Query SMILES",
            placeholder="e.g. c1ccsc1",
            key="database_structure_query",
        ).strip()

        sc1, sc2 = st.columns([1, 1])
        with sc1:
            structure_mode = st.selectbox(
                "Search mode",
                ["Exact", "Substructure", "Similarity"],
                key="database_structure_mode",
            )
        with sc2:
            if structure_mode == "Similarity":
                structure_top_n = st.number_input(
                    "Maximum results",
                    min_value=1,
                    max_value=250,
                    value=50,
                    step=1,
                    key="database_structure_top_n",
                )

        if structure_mode == "Similarity":
            minimum_similarity = st.slider(
                "Minimum Tanimoto similarity",
                min_value=0.0,
                max_value=1.0,
                value=0.40,
                step=0.05,
                key="database_structure_threshold",
            )
            st.caption(
                f"Morgan fingerprint · radius {MORGAN_RADIUS} · "
                f"{MORGAN_N_BITS} bits · {SIMILARITY_METRIC}. "
                "Structural similarity does not imply equivalent electronic properties."
            )

    linked_record = _linked_record_id()
    if linked_record and st.session_state.get("database_linked_record") != linked_record:
        st.session_state["database_linked_record"] = linked_record
        st.session_state["database_text_query"] = linked_record

    query = st.text_input(
        "Search",
        placeholder="ID, molecule/system, structure, method, source or reference",
        key="database_text_query",
    ).strip()

    f1, f2, f3, f4, f5 = st.columns(5)

    split_options = ["All"] + _safe_unique(df, _role_column(df))
    scope_options = ["All"] + _safe_unique(df, "Scope_Flag")
    chalcogen_options = ["All"] + _safe_unique(df, "Chalcogen_Type")

    with f1:
        split_value = st.selectbox(
            "Collection",
            split_options,
            format_func=lambda value: "All" if value == "All" else _display_role(value),
            key="browse_collection",
        )
    with f2:
        scope_value = st.selectbox(
            "Scope",
            scope_options,
            format_func=lambda value: "All" if value == "All" else _display_scope(value),
            key="browse_scope",
        )
    with f3:
        chalcogen_value = st.selectbox(
            "Chalcogen",
            chalcogen_options,
            key="browse_chalcogen",
        )
    with f4:
        eg_value = st.selectbox(
            "Eg",
            ["All", "Available", "Missing"],
            key="browse_eg",
        )
    with f5:
        reference_column = available_reference_column(df)
        if reference_column:
            reference_value = st.selectbox(
                "Reference / DOI",
                ["All", "Available", "Missing"],
                key="browse_reference",
                help=f"Filtering uses the {reference_column} field in this database build.",
            )
        else:
            st.selectbox(
                "Reference / DOI",
                ["Not included in this release"],
                disabled=True,
                key="browse_reference_unavailable",
                help="No dedicated reference/DOI field is present in this database release.",
            )
            reference_value = "All"

    numeric_ranges = {}
    minimum_counts = {}
    required_chalcogens = []
    categorical_filters = {}

    with st.expander("Advanced filters", expanded=False):
        st.caption(
            "Optional property, composition and provenance filters. "
            "Missing values do not match an actively enabled numeric filter."
        )

        st.markdown("**Electronic-property ranges**")
        property_specs = [
            ("HOMO", "HOMO_eV", "eV"),
            ("LUMO", "LUMO_eV", "eV"),
            ("Eg", "Eg_eV", "eV"),
        ]
        for label, column, unit in property_specs:
            lower_bound, upper_bound = numeric_bounds(df, column)
            if lower_bound is None:
                continue
            enabled = st.checkbox(
                f"Filter {label}",
                value=False,
                key=f"advanced_enable_{column}",
            )
            r1, r2 = st.columns(2)
            with r1:
                lower = st.number_input(
                    f"{label} minimum ({unit})",
                    min_value=float(lower_bound),
                    max_value=float(upper_bound),
                    value=float(lower_bound),
                    step=0.05,
                    disabled=not enabled,
                    key=f"advanced_min_{column}",
                )
            with r2:
                upper = st.number_input(
                    f"{label} maximum ({unit})",
                    min_value=float(lower_bound),
                    max_value=float(upper_bound),
                    value=float(upper_bound),
                    step=0.05,
                    disabled=not enabled,
                    key=f"advanced_max_{column}",
                )
            if enabled:
                numeric_ranges[column] = (
                    min(float(lower), float(upper)),
                    max(float(lower), float(upper)),
                )

        st.markdown("**Chalcogen content**")
        required_chalcogens = st.multiselect(
            "Must contain",
            list(TARGET_CHALCOGENS),
            key="advanced_required_chalcogens",
            help=(
                "Keeps records that contain every selected element. Uses atom counts for "
                "structure-complete records and donor/acceptor chalcogen metadata for "
                "records without an exact structure."
            ),
        )

        st.markdown("**Minimum chalcogen atom counts**")
        st.caption(
            "Atom counts are available only for structure-complete records; "
            "records without counts do not match an enabled count filter."
        )
        count_columns = [("S", "S_Count"), ("Se", "Se_Count"), ("Te", "Te_Count")]
        cc1, cc2, cc3 = st.columns(3)
        for container, (label, column) in zip((cc1, cc2, cc3), count_columns):
            _, max_count = numeric_bounds(df, column)
            if max_count is None:
                continue
            with container:
                enabled = st.checkbox(
                    f"Filter {label} count",
                    value=False,
                    key=f"advanced_enable_{column}",
                )
                minimum = st.number_input(
                    f"Minimum {label}",
                    min_value=0,
                    max_value=max(0, int(max_count)),
                    value=0,
                    step=1,
                    disabled=not enabled,
                    key=f"advanced_min_{column}",
                )
                if enabled:
                    minimum_counts[column] = int(minimum)

        st.markdown("**Provenance and computational metadata**")
        a1, a2 = st.columns(2)
        with a1:
            method_value = st.selectbox(
                "Method",
                ["All"] + _safe_unique(df, "Method"),
                key="advanced_method",
            )
        with a2:
            basis_value = st.selectbox(
                "Basis set",
                ["All"] + _safe_unique(df, "Basis_Set"),
                key="advanced_basis",
            )
            curation_value = st.selectbox(
                "Curation status",
                ["All"] + _safe_unique(df, "Curation_Status"),
                key="advanced_curation_status",
            )

        categorical_filters = {
            "Method": method_value,
            "Basis_Set": basis_value,
            "Curation_Status": curation_value,
        }

    filtered = _apply_search(df, query)
    standardized_query_smiles = None

    if split_value != "All" and _role_column(filtered) in filtered.columns:
        filtered = filtered[filtered[_role_column(filtered)].astype(str) == split_value]

    if scope_value != "All" and "Scope_Flag" in filtered.columns:
        filtered = filtered[filtered["Scope_Flag"].astype(str) == scope_value]

    if chalcogen_value != "All" and "Chalcogen_Type" in filtered.columns:
        filtered = filtered[filtered["Chalcogen_Type"].astype(str) == chalcogen_value]

    if eg_value == "Available" and "Eg_eV" in filtered.columns:
        filtered = filtered[filtered["Eg_eV"].notna()]
    elif eg_value == "Missing" and "Eg_eV" in filtered.columns:
        filtered = filtered[filtered["Eg_eV"].isna()]

    if reference_value != "All":
        ref_mask = reference_mask(filtered)
        filtered = filtered[ref_mask] if reference_value == "Available" else filtered[~ref_mask]

    filtered = apply_advanced_filters(
        filtered,
        numeric_ranges=numeric_ranges,
        minimum_counts=minimum_counts,
        categorical_filters=categorical_filters,
        required_chalcogens=required_chalcogens,
    )

    if structure_query:
        try:
            filtered, standardized_query = structure_search(
                filtered,
                query_smiles=structure_query,
                mode=structure_mode,
                minimum_similarity=minimum_similarity,
                top_n=int(structure_top_n),
            )
            standardized_query_smiles = standardized_query["canonical_smiles"]
            st.caption(
                f"Structure query · {structure_mode} · standardized as "
                f"{standardized_query_smiles} · {len(filtered):,} records"
            )
        except ValueError as error:
            st.error(str(error))
            filtered = filtered.iloc[0:0].copy()

    query_manifest = build_query_manifest(
        text_query=query,
        structure_query=structure_query,
        standardized_structure_query=standardized_query_smiles,
        structure_mode=structure_mode,
        minimum_similarity=minimum_similarity,
        maximum_results=int(structure_top_n),
        fingerprint_method="Morgan",
        fingerprint_radius=MORGAN_RADIUS,
        fingerprint_bits=MORGAN_N_BITS,
        similarity_metric=SIMILARITY_METRIC,
        filters={
            "collection": split_value,
            "scope": scope_value,
            "chalcogen": chalcogen_value,
            "eg": eg_value,
            "reference_or_doi": reference_value,
            "advanced_numeric_ranges": numeric_ranges,
            "advanced_minimum_counts": minimum_counts,
            "advanced_categorical": categorical_filters,
            # Optional key; omitted when unused so existing manifests keep their checksum.
            **(
                {"advanced_required_chalcogens": list(required_chalcogens)}
                if required_chalcogens
                else {}
            ),
        },
        result_record_ids=(
            filtered["Record_ID"].tolist()
            if "Record_ID" in filtered.columns
            else filtered.index.astype(str).tolist()
        ),
    )

    with st.expander("Query reproducibility", expanded=False):
        st.caption(
            "Machine-readable search configuration, release versions and SHA-256 "
            "checksums for the current result set."
        )
        q1, q2 = st.columns(2)
        q1.metric("Result records", f"{len(filtered):,}")
        q2.caption(
            f"Query checksum · {query_manifest['query_checksum_sha256'][:16]}…\n\n"
            f"Result-set checksum · {query_manifest['result_record_ids_sha256'][:16]}…"
        )
        st.download_button(
            "Download query manifest JSON",
            query_manifest_json(query_manifest).encode("utf-8"),
            "chalmoldb_query_manifest.json",
            "application/json",
            key="download_query_manifest",
        )

    _render_results(filtered, is_preview)

    with st.expander("Curation notes", expanded=False):
        st.markdown(
            "- Development records contain exact standardized molecular structures.\n"
            "- External records are retained at the level supported by the source.\n"
            "- Missing structures and properties are left explicit.\n"
            "- Repeated standardized structures are retained to preserve record-level provenance."
        )

    if is_preview and source_path:
        st.caption(f"Preview source: {source_path}")


def display_database_statistics():
    """Render a concise, publication-friendly overview of the current database release."""
    st.markdown(
        """
        <div class="page-intro">
          <div class="page-eyebrow">Database overview</div>
          <div class="page-title">Statistics</div>
          <div class="page-description">A concise snapshot of database size, molecular identity, chalcogen coverage, provenance and electronic-property availability.</div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    df, is_preview, source_path = load_curated_database()
    if df.empty:
        st.warning("The curated database file is not available in this build.")
        return

    total = len(df)
    core = int(
        (df["Scope_Flag"].astype(str) == "Core_SSeTe").sum()
    ) if "Scope_Flag" in df.columns else 0

    structure_ids = (
        df["InChIKey"].dropna().astype(str).replace("", pd.NA).dropna()
        if "InChIKey" in df.columns
        else pd.Series(dtype="object")
    )
    unique = int(structure_ids.nunique())
    repeated_groups = int((structure_ids.value_counts() > 1).sum())
    repeated_by_collection = {}
    if _role_column(df) in df.columns and "InChIKey" in df.columns:
        role = df[_role_column(df)].astype(str)
        for label, mask in (("development", role.eq("Development/Training")),
                            ("external", role.isin(["Comparison Series", "External Validation"])),
                            ("polymer", role.eq("Experimental Benchmark")),
                            ("literature", role.eq("Literature Benchmark"))):
            keys = df.loc[mask, "InChIKey"].dropna().astype(str).replace("", pd.NA).dropna()
            repeated_by_collection[label] = int((keys.value_counts() > 1).sum())

    eg_count = int(
        pd.to_numeric(df["Eg_eV"], errors="coerce").notna().sum()
    ) if "Eg_eV" in df.columns else 0

    reference_column = available_reference_column(df)
    reference_count = int(reference_mask(df).sum()) if reference_column else 0
    doi_count = int(
        df.apply(
            lambda row: record_doi(
                row, row.get(reference_column) if reference_column else None
            ) is not None,
            axis=1,
        ).sum()
    ) if len(df) else 0

    st.markdown(
        '<div class="section-rule-title">Release snapshot</div>',
        unsafe_allow_html=True,
    )
    k1, k2, k3 = st.columns(3)
    k1.metric("Total records", f"{total:,}")
    k2.metric("Unique standardized structures", f"{unique:,}")
    k3.metric("Core S/Se/Te records", f"{core:,}")

    k4, k5, k6 = st.columns(3)
    k4.metric("Records with Eg", f"{eg_count:,}")
    k5.metric("Reference-backed records", f"{reference_count:,}")
    k6.metric("Repeated structure groups", f"{repeated_groups:,}")

    repeated_note = ""
    if repeated_by_collection:
        dev_groups = repeated_by_collection["development"]
        ext_groups = repeated_by_collection["external"]
        pol_groups = repeated_by_collection["polymer"]
        lit_groups = repeated_by_collection["literature"]
        polymer_part = (
            f" and {pol_groups:,} in the polymer collection (polymers whose truncated oligomers coincide)"
            if pol_groups else ""
        )
        if lit_groups:
            polymer_part += (f", {lit_groups:,} in the literature collection (the same molecule computed with "
                             "several functionals)")
        cross = repeated_groups - dev_groups - ext_groups - pol_groups - lit_groups
        cross_part = f"; {cross:,} span more than one collection" if cross > 0 else ""
        repeated_note = (
            f" Of the {repeated_groups:,} repeated-structure groups, {dev_groups:,} are in the development "
            "collection (records that share a standardized structure in the source library), "
            f"{ext_groups:,} in the external collection, where the same oligomer is reported at more than one "
            f"level of theory or set of conditions{polymer_part}{cross_part}."
        )
    st.caption(
        "Unique-structure and repeated-group counts use standardized InChIKey identity where an exact "
        f"structure is available.{repeated_note} Reference-backed records contain a stored source/reference "
        f"value. Parsed DOI records: {doi_count:,}."
    )

    _render_statistics(df)

    st.markdown(
        '<div class="section-rule-title">Data availability</div>',
        unsafe_allow_html=True,
    )
    coverage = coverage_table(df)
    if not coverage.empty:
        st.dataframe(
            coverage,
            use_container_width=True,
            hide_index=True,
            column_config={
                "Field": st.column_config.TextColumn(width="medium"),
                "Available": st.column_config.NumberColumn(format="%d"),
                "Missing": st.column_config.NumberColumn(format="%d"),
                "Coverage (%)": st.column_config.ProgressColumn(
                    min_value=0,
                    max_value=100,
                    format="%.1f%%",
                ),
            },
        )

    quality = database_quality_summary(df)
    with st.expander("Quality-control summary", expanded=False):
        st.write(
            f"Missing record IDs: {quality['Missing Record IDs']:,} · "
            f"Duplicate record IDs: {quality['Duplicate Record IDs']:,} · "
            f"Records in repeated standardized structures: "
            f"{quality['Repeated Standardized Structures']:,}"
        )
        st.caption(
            "Repeated standardized structures are retained intentionally to preserve "
            "record-level provenance."
        )

    if is_preview:
        st.info("A preview dataset is loaded in this build.")
    if is_preview and source_path:
        st.caption(f"Preview source: {source_path}")
