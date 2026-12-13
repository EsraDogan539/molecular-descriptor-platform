"""Build ChalMolDB Database v1.4: Database v1.3 with the schema corrections of the JCIM revision.

Input:
  data/releases/chalcogen_database_v1_3.csv.gz      Database v1.3 as released (tag db-v1.3)
  data/structures_3d_*.sdf.gz                        attached source geometries
Output:
  data/chalcogen_database_v1_master.csv.gz           the table the application reads
  data/build/v1_4_import_report.json                 counts and checks
Requires RDKit and NumPy. Run from the repository root:  python scripts/build_database_v1_4.py

No property value of v1.3 changes. The corrections are (see docs/DATABASE_CHANGELOG.md):
  1. Experimental_LUMO_eV is renamed Experimental_LUMO_Derived_eV: in the source compilation the LUMO is not
     measured but derived as HOMO (cyclic voltammetry) + optical gap. Experimental_LUMO_Basis states this.
  2. Planarity_Proxy_Z_Range (range of z coordinates, not rotation invariant) is replaced by
     Backbone_Plane_RMS_A and Backbone_Plane_Max_A (deviation of the conjugated heavy atoms from their
     least-squares plane) and Mean_Interring_Torsion_deg.
  3. Placeholder text "not stated in source" is no longer stored as a value of Solvent_or_Conditions; the new field
     Solvent_or_Conditions_Status says whether conditions were reported.
  4. Oligomer_n of polymer-collection records: number of source repeat units in the computed oligomer (ratio of the
     ring counts of oligomer and source repeat unit; left empty when not an integer). Oligomer_Termination: methyl.
  5. New Collection_Role: Split_Role with "External Validation" relabelled "Comparison Series" (the external collection is a set of systematic
     oligomer series, not an independent validation set); Paper_Use texts are adjusted accordingly.
  6. Model_Training_Use: the polymers added in v1.3 (POL_1324-POL_1520) are a held-out set; the phrase
     "external test set" is removed from Paper_Use, so this field keeps that information explicit.
  7. Same_Level_Eg_Range_eV: range of the calculated Eg among records with the same standardized structure and
     the same method, basis set and conditions; ranges above 0.10 eV are noted in Curation_Note.
  8. Deprecated aliases for code written against v1.3, appended at the end of the table and removed in v2.0:
     Experimental_LUMO_eV (copy of Experimental_LUMO_Derived_eV) and Planarity_Proxy_Z_Range (v1.3 values).
     Split_Role itself keeps its v1.3 values and is deprecated in favour of Collection_Role.
"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from structures_3d import (STRUCTURE_BUNDLES, load_all_structure_blocks, planarity_descriptors,  # noqa: E402
                           structure_block_for)

MASTER = ROOT / "data" / "chalcogen_database_v1_master.csv.gz"
V13 = ROOT / "data" / "releases" / "chalcogen_database_v1_3.csv.gz"
REPORT = ROOT / "data" / "build" / "v1_4_import_report.json"
NOT_STATED = "not stated in source"
LUMO_BASIS = ("Derived by the source compilation as HOMO (cyclic voltammetry) + optical gap; "
              "not an independent measurement")
RANGE_NOTE = ("Calculated Eg differs by {:.2f} eV among records with the same structure and level of theory "
              "(source calculations; see Same_Level_Eg_Range_eV).")
PAPER_USE = {
    "External transferability benchmark":
        "Systematic S/Se/Te oligomer series computed at several levels of theory (comparison series)",
    "Experimental optical-gap benchmark (polymers published 2015-2026; external test set)":
        "Experimental optical-gap benchmark (polymers published 2015-2026)",
}


def oligomer_units(oligomer_smiles, monomer_smiles):
    mo, mm = Chem.MolFromSmiles(str(oligomer_smiles)), Chem.MolFromSmiles(str(monomer_smiles))
    if mo is None or mm is None:
        return pd.NA
    rm = rdMolDescriptors.CalcNumRings(mm)
    if rm == 0:
        return pd.NA
    ratio = rdMolDescriptors.CalcNumRings(mo) / rm
    return str(int(round(ratio))) if abs(ratio - round(ratio)) < 1e-9 and round(ratio) >= 1 else pd.NA


# Columns kept only so that code written against Database v1.3 keeps working. They repeat information held
# in the corrected fields and are not described in the article; do not use them in new code.
DEPRECATED_ALIASES = {
    "Experimental_LUMO_eV": "alias of Experimental_LUMO_Derived_eV (derived as HOMO + optical gap, not measured)",
    "Planarity_Proxy_Z_Range": "v1.3 z-range of the source frame, not rotation invariant; use Backbone_Plane_RMS_A",
    "Split_Role": "kept unchanged with the v1.3 labels; the corrected role is Collection_Role",
}


def main():
    if not V13.exists():
        raise SystemExit(f"{V13} missing: archive Database v1.3 (tag db-v1.3) there first")
    df = pd.read_csv(V13, dtype=str, keep_default_na=False, na_values=[""])
    n0, cols0 = len(df), list(df.columns)
    report = {"records": n0}

    # 1. derived LUMO
    df = df.rename(columns={"Experimental_LUMO_eV": "Experimental_LUMO_Derived_eV"})
    has = df.Experimental_LUMO_Derived_eV.notna()
    resid = (pd.to_numeric(df.Experimental_LUMO_Derived_eV) - pd.to_numeric(df.Experimental_HOMO_eV)
             - pd.to_numeric(df.Experimental_Eg_eV, errors="coerce"))[has]
    assert resid.abs().max() < 1e-6, "LUMO is not HOMO + Eg for every record"
    df["Experimental_LUMO_Basis"] = pd.NA
    df.loc[has, "Experimental_LUMO_Basis"] = LUMO_BASIS
    report["derived_LUMO_records"] = int(has.sum())

    # 2. planarity
    blocks = load_all_structure_blocks([ROOT / p for p in STRUCTURE_BUNDLES])
    new_geo = {k: [] for k in ("Backbone_Plane_RMS_A", "Backbone_Plane_Max_A", "Mean_Interring_Torsion_deg")}
    for rid, zr in zip(df.Record_ID, df.Planarity_Proxy_Z_Range):
        block = structure_block_for(rid, blocks) if pd.notna(zr) else None
        p = planarity_descriptors(block) if block else None
        for k in new_geo:
            new_geo[k].append(p[k] if p else pd.NA)
    legacy_z_range = df.Planarity_Proxy_Z_Range.copy()
    pos = df.columns.get_loc("Planarity_Proxy_Z_Range")
    report["planarity_records_before"] = int(df.Planarity_Proxy_Z_Range.notna().sum())
    df = df.drop(columns="Planarity_Proxy_Z_Range")
    for i, (k, v) in enumerate(new_geo.items()):
        df.insert(pos + i, k, v)
    report["planarity_records_after"] = int(df.Backbone_Plane_RMS_A.notna().sum())

    # 3. conditions placeholder
    stated = df.Solvent_or_Conditions.notna() & df.Solvent_or_Conditions.ne(NOT_STATED)
    df.insert(df.columns.get_loc("Solvent_or_Conditions") + 1, "Solvent_or_Conditions_Status",
              np.where(stated, "reported in source", NOT_STATED))
    report["conditions_placeholders_removed"] = int(df.Solvent_or_Conditions.eq(NOT_STATED).sum())
    df.loc[df.Solvent_or_Conditions.eq(NOT_STATED), "Solvent_or_Conditions"] = pd.NA

    # 4. oligomer length of polymer records
    pol = df.Record_ID.str.startswith("POL_")
    df.loc[pol, "Oligomer_n"] = [oligomer_units(o, m) for o, m in
                                 zip(df.loc[pol, "Canonical_SMILES"], df.loc[pol, "Source_Monomer_SMILES"])]
    df.insert(df.columns.get_loc("Oligomer_n") + 1, "Oligomer_Termination", pd.NA)
    df.loc[pol, "Oligomer_Termination"] = "methyl end groups (source convention)"
    report["polymer_oligomer_n"] = df.loc[pol, "Oligomer_n"].value_counts(dropna=False).to_dict()

    # 5. collection role
    # Split_Role keeps its v1.3 labels (deprecated, so that existing code keeps working); the corrected role is
    # the new Collection_Role, used by the app, the exports and the article.
    role = df.Split_Role.replace({"External Validation": "Comparison Series"})
    df.insert(df.columns.get_loc("Split_Role") + 1, "Collection_Role", role)
    report["collection_role_relabelled"] = int(df.Split_Role.eq("External Validation").sum())
    df["Paper_Use"] = df.Paper_Use.replace(PAPER_USE)

    # 6. held-out marker for the polymers added in v1.3
    added = df.Dataset_Name.eq("ChalMolDB_polymer_lit2015_2026")
    df["Model_Training_Use"] = pd.NA
    df.loc[added, "Model_Training_Use"] = "held out: not used to train any ChalMol model"
    report["held_out_records"] = int(added.sum())

    # 7. same-level Eg range
    eg = pd.to_numeric(df.Eg_eV, errors="coerce")
    key = (df.InChIKey.fillna("") + "|" + df.Method.fillna("") + "|" + df.Basis_Set.fillna("") + "|"
           + df.Solvent_or_Conditions.fillna(""))
    ok = df.InChIKey.notna() & eg.notna()
    grp = eg[ok].groupby(key[ok])
    rng = grp.transform(lambda s: s.max() - s.min() if len(s) > 1 else np.nan)
    df["Same_Level_Eg_Range_eV"] = pd.NA
    df.loc[rng.dropna().index, "Same_Level_Eg_Range_eV"] = rng.dropna().map(lambda x: f"{x:.3f}")
    big = rng[rng > 0.10].index
    for i in big:
        note = RANGE_NOTE.format(rng[i])
        old = df.at[i, "Curation_Note"]
        df.at[i, "Curation_Note"] = note if pd.isna(old) else f"{old} {note}"
    report["same_level_groups_flagged_records"] = int(len(big))

    # 8. deprecated aliases for code written against v1.3 (appended at the end; removed in v2.0)
    df["Experimental_LUMO_eV"] = df.Experimental_LUMO_Derived_eV
    df["Planarity_Proxy_Z_Range"] = legacy_z_range
    report["deprecated_aliases"] = list(DEPRECATED_ALIASES)

    assert len(df) == n0
    report["fields_removed"] = sorted(set(cols0) - set(df.columns))
    report["fields_added"] = sorted(set(df.columns) - set(cols0))
    df.to_csv(MASTER, index=False, compression="gzip")
    REPORT.write_text(json.dumps(report, indent=1, default=str))
    print(json.dumps(report, indent=1, default=str))


if __name__ == "__main__":
    main()
