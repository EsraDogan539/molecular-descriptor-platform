"""Minor revision items: unique structures per element, Oligomer_n of polymer records,
held-out calibration error for Figure 5a, metadata placeholders."""
import json, gzip
from pathlib import Path
OUT = Path(__file__).resolve().parents[2] / "benchmarks" / "results" / "revision"
OUT.mkdir(parents=True, exist_ok=True)
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
RDLogger.DisableLog("rdApp.*")
db = pd.read_csv(str(Path(__file__).resolve().parents[2] / "data/releases/chalcogen_database_v1_2.csv.gz"), low_memory=False)
db["coll"] = db.Record_ID.str[:3]
res = {}
# R2: unique standardized structures containing each element
for c in ["S_Count", "Se_Count", "Te_Count"]:
    db[c] = pd.to_numeric(db[c], errors="coerce")
u = {}
for el, c in [("S", "S_Count"), ("Se", "Se_Count"), ("Te", "Te_Count")]:
    sub = db[(db[c] > 0)]
    u[el] = {"records": int(len(sub)), "unique_InChIKeys": int(sub.InChIKey.dropna().nunique()),
             "by_collection_unique": sub.dropna(subset=["InChIKey"]).groupby("coll").InChIKey.nunique().to_dict(),
             "records_without_structure": int(sub.InChIKey.isna().sum())}
# Te records without InChIKey (extrapolated polymer records) are counted via Te_Count? check
te_all = db[db.Chalcogen_Type.astype(str).str.contains("Te") | (db.Te_Count > 0)]
u["Te_any_incl_repeat_unit_records"] = int(len(te_all))
res["unique_structures_per_element"] = u
res["total_unique_InChIKeys"] = int(db.InChIKey.dropna().nunique())

# Oligomer_n for polymer records: rings(oligomer) / rings(monomer)
pol = db[db.coll == "POL"].copy()
ns = []
for o, m in zip(pol.Canonical_SMILES, pol.Source_Monomer_SMILES):
    mo, mm = Chem.MolFromSmiles(o), Chem.MolFromSmiles(m)
    ro, rm = rdMolDescriptors.CalcNumRings(mo), rdMolDescriptors.CalcNumRings(mm)
    ns.append(ro / rm if rm else np.nan)
pol["n_est"] = ns
res["polymer_oligomer_n"] = {"integer_share": float(np.mean(np.isclose(pol.n_est, np.round(pol.n_est)))),
                             "distribution": pd.Series(np.round(pol.n_est, 2)).value_counts().head(10).to_dict()}
pol[["Record_ID", "n_est"]].to_csv("benchmarks/results/revision/polymer_oligomer_n.csv", index=False)

# Figure 5a: in-sample vs grouped held-out calibration
for c in ["Eg_eV", "Experimental_Eg_eV"]:
    pol[c] = pd.to_numeric(pol[c])
x, yv = pol.Eg_eV.to_numpy(), pol.Experimental_Eg_eV.to_numpy()
a, b = np.polyfit(x, yv, 1)
ins = float(np.mean(np.abs(a * x + b - yv)))
def se2s(s):
    m = Chem.RWMol(Chem.MolFromSmiles(s)); h = False
    for at in m.GetAtoms():
        if at.GetSymbol() == "Se": at.SetAtomicNum(16); h = True
    mm = m.GetMol(); Chem.SanitizeMol(mm); return Chem.MolToInchiKey(mm)
pol["backbone"] = [se2s(s) for s in pol.Canonical_SMILES]
from sklearn.model_selection import GroupKFold
out = {}
for gname, g in [("InChIKey", pol.InChIKey), ("Se->S backbone", pol.backbone)]:
    maes = []
    for rep in range(20):
        rng = np.random.default_rng(rep)
        uniq = np.array(g.unique(), dtype=object); rng.shuffle(uniq); fold = g.map({k: i % 5 for i, k in enumerate(uniq)}).to_numpy()
        pred = np.empty(len(x))
        for k in range(5):
            tr, te = fold != k, fold == k
            aa, bb = np.polyfit(x[tr], yv[tr], 1); pred[te] = aa * x[te] + bb
        maes.append(np.mean(np.abs(pred - yv)))
    out[gname] = [round(float(np.mean(maes)), 4), round(float(np.std(maes)), 4)]
res["fig5a"] = {"direction": "Experimental_Eg = a * DFT_gap + b (least squares, x = DFT)", "a": round(a, 3), "b": round(b, 3),
                "in_sample_MAE": round(ins, 4), "grouped_5fold_heldout_MAE_mean_sd_20repeats": out,
                "baseline_MAE_constant_mean": round(float(np.mean(np.abs(yv - yv.mean()))), 4)}

# metadata placeholders
placeholders = {}
for col in ["Solvent_or_Conditions", "Method", "Basis_Set", "Source_URL", "Reference"]:
    v = db[col].astype(str)
    placeholders[col] = v[v.str.contains("not stated|unknown|not reported|n/a", case=False)].groupby(db.coll).size().to_dict()
res["placeholders"] = placeholders
res["Oligomer_n_missing_by_coll"] = db.groupby("coll").Oligomer_n.apply(lambda s: int(s.isna().sum())).to_dict()
json.dump(res, open("benchmarks/results/revision/minor_summary.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
