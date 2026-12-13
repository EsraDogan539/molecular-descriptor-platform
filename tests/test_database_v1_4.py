"""Database v1.4: schema corrections of the JCIM revision; no property value of v1.3 changes."""

import numpy as np
import pandas as pd
import pytest

DB = "data/chalcogen_database_v1_master.csv.gz"
V13 = "data/releases/chalcogen_database_v1_3.csv.gz"
RENAMED = {"Experimental_LUMO_eV": "Experimental_LUMO_Derived_eV"}
CHANGED = {"Paper_Use", "Solvent_or_Conditions", "Oligomer_n", "Curation_Note"}


@pytest.fixture(scope="module")
def db():
    return pd.read_csv(DB, dtype=str, keep_default_na=False, na_values=[""])


@pytest.fixture(scope="module")
def v13():
    return pd.read_csv(V13, dtype=str, keep_default_na=False, na_values=[""]).rename(columns=RENAMED)


def test_same_records_and_values(db, v13):
    assert db.Record_ID.tolist() == v13.Record_ID.tolist()
    common = [c for c in v13.columns if c in db.columns and c not in CHANGED | {"Planarity_Proxy_Z_Range"}]
    assert set(v13.columns) <= set(db.columns) | {"Experimental_LUMO_Derived_eV"}
    diff = db[common].fillna("") != v13[common].fillna("")
    assert not diff.any().any(), diff.any()[diff.any()].index.tolist()


def test_derived_lumo_flagged(db):
    has = db.Experimental_LUMO_Derived_eV.notna()
    assert has.sum() == 1096 and db.Experimental_LUMO_Basis.notna().sum() == 1096
    resid = (pd.to_numeric(db.Experimental_LUMO_Derived_eV[has]) - pd.to_numeric(db.Experimental_HOMO_eV[has])
             - pd.to_numeric(db.Experimental_Eg_eV[has]))
    assert resid.abs().max() < 1e-9

DEPRECATED = ["Experimental_LUMO_eV", "Planarity_Proxy_Z_Range"]


def test_deprecated_aliases_keep_v13_code_working(db):
    v13 = pd.read_csv(V13, dtype=str, keep_default_na=False, na_values=[""])
    assert db.columns[-2:].tolist() == DEPRECATED
    assert db.Experimental_LUMO_eV.fillna("").equals(db.Experimental_LUMO_Derived_eV.fillna(""))
    assert db.Experimental_LUMO_eV.fillna("").equals(v13.Experimental_LUMO_eV.fillna(""))
    assert db.Planarity_Proxy_Z_Range.fillna("").equals(v13.Planarity_Proxy_Z_Range.fillna(""))
    assert db.Split_Role.equals(v13.Split_Role)  # unchanged: old filters on "External Validation" still work
    assert set(v13.columns) <= set(db.columns)


def test_planarity_rotation_invariant(db):
    from structures_3d import load_all_structure_blocks, planarity_descriptors, structure_block_for
    blocks = load_all_structure_blocks()
    assert db.Backbone_Plane_RMS_A.notna().sum() == 4211
    rid = "POL_0280"
    block = structure_block_for(rid, blocks)
    lines = block.splitlines()
    start = next(i for i, ln in enumerate(lines) if "V2000" in ln)
    n = int(lines[start][:3])
    xyz = np.array([[float(ln[10 * j:10 * (j + 1)]) for j in range(3)] for ln in lines[start + 1:start + 1 + n]])
    rot = np.linalg.qr(np.random.default_rng(0).normal(size=(3, 3)))[0]
    new = xyz @ rot.T
    for i, ln in enumerate(lines[start + 1:start + 1 + n]):
        lines[start + 1 + i] = "".join(f"{v:10.4f}" for v in new[i]) + ln[30:]
    rotated = planarity_descriptors("\n".join(lines))
    original = planarity_descriptors(block)
    assert rotated["Backbone_Plane_RMS_A"] == original["Backbone_Plane_RMS_A"]
    assert float(db.set_index("Record_ID").at[rid, "Backbone_Plane_RMS_A"]) < 0.01


def test_conditions_placeholders_removed(db):
    assert not db.Solvent_or_Conditions.eq("not stated in source").any()
    assert db.Solvent_or_Conditions_Status.eq("not stated in source").sum() == 4411
    assert (db.Solvent_or_Conditions.notna() == db.Solvent_or_Conditions_Status.eq("reported in source")).all()


def test_polymer_oligomer_n_and_roles(db):
    pol = db[db.Record_ID.str.startswith("POL_")]
    assert pol.Oligomer_n.notna().sum() == 1480 and pol.Oligomer_Termination.notna().all()
    assert not db.Collection_Role.eq("External Validation").any()
    assert db.Collection_Role.eq("Comparison Series").sum() == 400
    assert db.Split_Role.eq("External Validation").sum() == 400
    same = db.Split_Role.ne("External Validation")
    assert db.Collection_Role[same].equals(db.Split_Role[same])
    assert db.columns.get_loc("Collection_Role") == db.columns.get_loc("Split_Role") + 1


def test_same_level_range_flags(db):
    rng = pd.to_numeric(db.Same_Level_Eg_Range_eV)
    flagged = db.Curation_Note.fillna("").str.contains("same structure and level of theory")
    assert (flagged == (rng > 0.10)).all()
    assert float(db.set_index("Record_ID").at["POL_0130", "Same_Level_Eg_Range_eV"]) == pytest.approx(0.225, abs=1e-3)


def test_added_polymers_marked_held_out(db):
    held = db.Model_Training_Use.notna()
    assert held.sum() == 197
    assert db.loc[held, "Record_ID"].tolist() == [f"POL_{i:04d}" for i in range(1324, 1521)]
