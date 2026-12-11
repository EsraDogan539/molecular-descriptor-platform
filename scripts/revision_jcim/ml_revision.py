"""Revision benchmark for the modelling use case (Reviewer 1, comments 7-8; Reviewer 2, comments 1-2).

* repeated partitions (different seeds) for every grouping scheme
* donor x acceptor grid: donors and acceptors are each split into 5 groups; every one of the
  25 donor-group x acceptor-group intersections is used once as validation set, and every training
  record sharing either a held-out donor or a held-out acceptor is removed. Each record is therefore
  validated exactly once per repeat (full coverage of the D x A grid).
* controlled ablation of the chalcogen-aware layer into elemental, generic-conjugation and local
  chalcogen-environment blocks, and a new physically motivated block (atomic polarizability,
  electronegativity, covalent radius of chalcogens and their environment)
* paired differences between representations on identical partitions

Usage: python scripts/revision_jcim/ml_revision.py --repeats 5 --out benchmarks/results/revision/ml
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "benchmarks"))
import grouped_cv_donor_acceptor as G  # noqa: E402

ELEMENTAL = ["Sulfur Count", "Selenium Count", "Tellurium Count", "Target Chalcogen Count",
             "Target Chalcogen Fraction", "Contains S", "Contains Se", "Contains Te", "Mixed Chalcogen Flag"]
CONJ = ["Conjugated Bond Count", "Aromatic Bond Fraction", "Conjugated Atom Fraction", "Heteroaromatic Ring Count"]
LOCAL = ["Aromatic Chalcogen Count", "NonAromatic Chalcogen Count", "Ring Incorporated Chalcogen Count",
         "Chalcogen-C Bond Count", "Chalcogen-Heteroatom Bond Count", "Aromatic Neighbor Count"]
assert sorted(ELEMENTAL + CONJ + LOCAL) == sorted(G.CHALCOGEN_COLUMNS)

# static dipole polarizability (A^3, CRC Handbook), Pauling electronegativity, covalent radius (A)
ALPHA = {1: 0.667, 5: 3.03, 6: 1.76, 7: 1.10, 8: 0.802, 9: 0.557, 14: 5.38, 15: 3.63, 16: 2.90,
         17: 2.18, 34: 3.77, 35: 3.05, 52: 5.5, 53: 5.35}
CHI = {1: 2.20, 5: 2.04, 6: 2.55, 7: 3.04, 8: 3.44, 9: 3.98, 14: 1.90, 15: 2.19, 16: 2.58, 17: 3.16,
       34: 2.55, 35: 2.96, 52: 2.10, 53: 2.66}
RCOV = {16: 1.05, 34: 1.20, 52: 1.38}
CH = (16, 34, 52)
PHYS = ["Mol Polarizability Sum", "Mol Polarizability per Heavy Atom", "Heavy Atom Mean Electronegativity",
        "Chalcogen Polarizability Sum", "Chalcogen Polarizability Fraction", "Chalcogen Mean Electronegativity",
        "Chalcogen Mean Covalent Radius", "Chalcogen Bond Polarity Mean", "Chalcogen Bond Polarity Max",
        "Chalcogen Polarizability in N-bonded Rings", "Chalcogen Polarizability in C-only Rings",
        "Max Chalcogen Polarizability"]


def physical_descriptors(smiles):
    rows = []
    for s in smiles:
        m = Chem.AddHs(Chem.MolFromSmiles(s))
        heavy = [a for a in m.GetAtoms() if a.GetAtomicNum() > 1]
        ch = [a for a in heavy if a.GetAtomicNum() in CH]
        a_all = sum(ALPHA[a.GetAtomicNum()] for a in m.GetAtoms())
        a_ch = [ALPHA[a.GetAtomicNum()] for a in ch]
        pol = [np.mean([CHI[n.GetAtomicNum()] for n in a.GetNeighbors()]) - CHI[a.GetAtomicNum()] for a in ch]
        nb = sum(ALPHA[a.GetAtomicNum()] for a in ch if any(n.GetAtomicNum() == 7 for n in a.GetNeighbors()))
        cb = sum(ALPHA[a.GetAtomicNum()] for a in ch if all(n.GetAtomicNum() == 6 for n in a.GetNeighbors()))
        rows.append([a_all, a_all / len(heavy), np.mean([CHI[a.GetAtomicNum()] for a in heavy]),
                     sum(a_ch), sum(a_ch) / sum(ALPHA[a.GetAtomicNum()] for a in heavy),
                     np.mean([CHI[a.GetAtomicNum()] for a in ch]) if ch else 0.0,
                     np.mean([RCOV[a.GetAtomicNum()] for a in ch]) if ch else 0.0,
                     np.mean(pol) if pol else 0.0, max(pol) if pol else 0.0, nb, cb, max(a_ch) if a_ch else 0.0])
    return pd.DataFrame(rows, columns=PHYS)


REPS = {
    "General": G.GENERAL_COLUMNS,
    "Chalcogen-aware (19)": G.CHALCOGEN_COLUMNS,
    "Elemental (9)": ELEMENTAL,
    "Local environment (6)": LOCAL,
    "Physical (12)": PHYS,
    "General + elemental": G.GENERAL_COLUMNS + ELEMENTAL,
    "General + conjugation": G.GENERAL_COLUMNS + CONJ,
    "General + local": G.GENERAL_COLUMNS + LOCAL,
    "General + elemental + local": G.GENERAL_COLUMNS + ELEMENTAL + LOCAL,
    "General + physical": G.GENERAL_COLUMNS + PHYS,
    "Combined (40)": G.GENERAL_COLUMNS + G.CHALCOGEN_COLUMNS,
    "Combined + physical": G.GENERAL_COLUMNS + G.CHALCOGEN_COLUMNS + PHYS,
}


def folds(scheme, dev, dg, ag, seed, k=5):
    if scheme != "grid":
        yield from G.split_indices(dev, scheme, dg, ag, n_folds=k, seed=seed)
        return
    rng = np.random.default_rng(seed)
    dfold = dg.map(G._balanced_folds(dg, k, rng)).to_numpy()
    afold = ag.map(G._balanced_folds(ag, k, rng)).to_numpy()
    for i in range(k):
        for j in range(k):
            test = np.flatnonzero((dfold == i) & (afold == j))
            train = np.flatnonzero((dfold != i) & (afold != j))
            if len(test):
                yield train, test


def xgb():
    from xgboost import XGBRegressor
    return XGBRegressor(n_estimators=600, learning_rate=0.05, max_depth=6, subsample=0.8,
                        colsample_bytree=0.8, random_state=0, n_jobs=2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--schemes", nargs="+", default=["donor", "acceptor", "grid", "inchikey"])
    ap.add_argument("--out", default="benchmarks/results/revision/ml")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dev, _ = G.load_development_collection(REPO / "data/releases/chalcogen_database_v1_2.csv.gz")
    dg, ag, _ = G.fragment_groups(dev)
    feat = G.compute_descriptors(dev.Canonical_SMILES.tolist())
    feat = pd.concat([feat.reset_index(drop=True), physical_descriptors(dev.Canonical_SMILES)], axis=1)
    feat.to_csv(out / "features.csv.gz", index=False)
    y = dev.Eg_eV.to_numpy(float)
    frag = dev[["Donor", "Acceptor"]].astype(str)
    preds, folds_rec = [], []
    t0 = time.time()
    for scheme in a.schemes:
        for rep in range(a.repeats):
            seed = rep  # seed 0 reproduces the manuscript partitions for donor/acceptor/inchikey
            P = {name: np.full(len(y), np.nan) for name in ["Mean", "D/A one-hot", *REPS]}
            for fid, (tr, te) in enumerate(folds(scheme, dev, dg, ag, seed)):
                P["Mean"][te] = y[tr].mean()
                oh = make_pipeline(OneHotEncoder(handle_unknown="ignore"), Ridge(alpha=1.0)).fit(frag.iloc[tr], y[tr])
                P["D/A one-hot"][te] = oh.predict(frag.iloc[te])
                for name, cols in REPS.items():
                    X = feat[cols].to_numpy(float)
                    P[name][te] = xgb().fit(X[tr], y[tr]).predict(X[te])
                folds_rec.append({"scheme": scheme, "repeat": rep, "fold": fid, "n_train": len(tr), "n_val": len(te),
                                  "n_donor_groups_val": dg.iloc[te].nunique(), "n_acceptor_groups_val": ag.iloc[te].nunique(),
                                  **{f"MAE {k}": mean_absolute_error(y[te], v[te]) for k, v in P.items()}})
            cov = int(np.isfinite(P["Mean"]).sum())
            for k, v in P.items():
                ok = np.isfinite(v)
                preds.append({"scheme": scheme, "repeat": rep, "representation": k, "n_validated": int(ok.sum()),
                              "coverage": cov / len(y), "MAE": mean_absolute_error(y[ok], v[ok])})
            print(f"{scheme} rep {rep} done {time.time()-t0:.0f}s coverage {cov}", flush=True)
            pd.DataFrame(preds).to_csv(out / "repeat_mae.csv", index=False)
            pd.DataFrame(folds_rec).to_csv(out / "fold_mae.csv", index=False)
    import sklearn, xgboost, rdkit
    (out / "versions.json").write_text(json.dumps({"python": sys.version.split()[0], "numpy": np.__version__,
                                                   "pandas": pd.__version__, "scikit-learn": sklearn.__version__,
                                                   "xgboost": xgboost.__version__, "rdkit": rdkit.__version__}, indent=1))


if __name__ == "__main__":
    main()
