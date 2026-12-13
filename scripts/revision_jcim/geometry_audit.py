"""Geometry audit of identical-oligomer groups in the polymer collection (Reviewer 1, comment 3; minor 2).

For every polymer record with an attached source geometry:
  * inter-ring torsions along all single bonds that join two rings (syn/anti pattern),
  * a rotation-invariant planarity measure: RMS and max deviation of conjugated heavy atoms
    from their least-squares plane (replaces Planarity_Proxy_Z_Range).
For identical-oligomer groups, records are compared pairwise (heavy-atom RMSD after optimal
alignment with symmetry, number of inter-ring bonds with a different syn/anti orientation).
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds, rdMolAlign, rdMolTransforms

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
XYZ = HERE / "xyz"  # unzip data/sources/liu_2025_nanoscale/oligomer-xyz_opt_1096dp.zip here first
OUT = Path(__file__).resolve().parents[2] / "benchmarks" / "results" / "revision"
OUT.mkdir(parents=True, exist_ok=True)
DB_PATH = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "data/chalcogen_database_v1_master.csv.gz"
db = pd.read_csv(DB_PATH, low_memory=False)
pol = db[db.Record_ID.str.startswith("POL_")].set_index("Record_ID")


def load(rid):
    src = str(pol.loc[rid, "Source_Record_ID"])
    if not src.startswith("1096:"):
        return None
    f = XYZ / f"donor-{src.split(':')[1]}_opt.xyz"
    if not f.exists():
        return None
    lines = f.read_text().strip("\n").splitlines()
    n = int(lines[0].split()[0])
    atoms = [ln.split() for ln in lines[2:2 + n]]
    raw = Chem.MolFromXYZBlock(f"{n}\n\n" + "\n".join(" ".join(a[:4]) for a in atoms) + "\n")
    rdDetermineBonds.DetermineConnectivity(raw)
    tmpl = Chem.AddHs(Chem.MolFromSmiles(pol.loc[rid, "Canonical_SMILES"]))
    try:
        m = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
        Chem.SanitizeMol(m)
        m = Chem.RemoveHs(m)
        if Chem.MolToInchiKey(m) != pol.loc[rid, "InChIKey"]:
            return None
        return m
    except Exception:
        return None


def torsions(m):
    ri = m.GetRingInfo()
    conf = m.GetConformer()
    res = []
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if not (a.IsInRing() and c.IsInRing()):
            continue
        na = [n for n in a.GetNeighbors() if n.GetIdx() != c.GetIdx() and n.GetAtomicNum() > 1]
        nc = [n for n in c.GetNeighbors() if n.GetIdx() != a.GetIdx() and n.GetAtomicNum() > 1]
        if not na or not nc:
            continue
        # reference neighbours: the heteroatom if present, otherwise the heaviest/lowest index
        na.sort(key=lambda x: (-x.GetAtomicNum(), x.GetIdx()))
        nc.sort(key=lambda x: (-x.GetAtomicNum(), x.GetIdx()))
        phi = rdMolTransforms.GetDihedralDeg(conf, na[0].GetIdx(), a.GetIdx(), c.GetIdx(), nc[0].GetIdx())
        res.append((tuple(sorted((a.GetIdx(), c.GetIdx()))), phi))
    return res


def planarity(m):
    idx = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1 and
           any(b.GetIsConjugated() for b in a.GetBonds())]
    X = m.GetConformer().GetPositions()[idx]
    X = X - X.mean(0)
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    d = X @ vt[2]
    return float(np.sqrt(np.mean(d ** 2))), float(np.max(np.abs(d)))


rows, mols, tors = [], {}, {}
for rid in pol.index:
    m = load(rid)
    if m is None:
        continue
    mols[rid] = m
    t = torsions(m)
    tors[rid] = t
    rms, mx = planarity(m)
    ang = np.array([abs(p) for _, p in t]) if t else np.array([np.nan])
    dev = np.minimum(ang, 180 - ang)
    rows.append({"Record_ID": rid, "plane_rms_A": rms, "plane_max_A": mx,
                 "n_interring": len(t), "mean_interring_twist_deg": float(np.nanmean(dev)),
                 "max_interring_twist_deg": float(np.nanmax(dev)),
                 "z_range_A": pol.loc[rid, "Planarity_Proxy_Z_Range"]})
geo = pd.DataFrame(rows).set_index("Record_ID")
geo.round(4).to_csv(OUT / "geometry_planarity.csv")

# identical groups
pol["Eg_eV"] = pd.to_numeric(pol.Eg_eV)
comp = []
for k, g in pol.groupby("InChIKey"):
    ids = [r for r in g.index if r in mols]
    for a, b in combinations(ids, 2):
        ma, mb = mols[a], mols[b]
        try:
            rmsd = rdMolAlign.GetBestRMS(Chem.Mol(ma), Chem.Mol(mb), maxMatches=2000)
        except Exception:
            rmsd = np.nan
        # map atoms by substructure match to compare torsion orientation
        match = mb.GetSubstructMatch(ma)
        tbm = dict(tors[b])
        flips = 0
        maxdiff = 0.0
        for (i, j), pa in tors[a]:
            key = tuple(sorted((match[i], match[j]))) if match else None
            if key in tbm:
                pb = tbm[key]
                # same reference atoms are not guaranteed after mapping; compare |phi| class
                sa, sb = abs(pa) < 90, abs(pb) < 90
                flips += int(sa != sb)
                maxdiff = max(maxdiff, abs(min(abs(pa), 180 - abs(pa)) - min(abs(pb), 180 - abs(pb))))
        comp.append({"InChIKey": k, "A": a, "B": b, "dEg_dft": pol.loc[a, "Eg_eV"] - pol.loc[b, "Eg_eV"],
                     "heavy_rmsd_A": rmsd, "syn_anti_flips": flips, "max_twist_diff_deg": maxdiff,
                     "planeA": geo.loc[a, "plane_rms_A"], "planeB": geo.loc[b, "plane_rms_A"],
                     "twistA": geo.loc[a, "mean_interring_twist_deg"], "twistB": geo.loc[b, "mean_interring_twist_deg"]})
C = pd.DataFrame(comp)
C["abs_dEg"] = C.dEg_dft.abs()
C.round(4).to_csv(OUT / "identical_group_geometry_pairs.csv", index=False)
from scipy.stats import spearmanr
C["abs_dtwist"] = (C.twistA - C.twistB).abs()
PLANAR = 0.01  # A, plane RMS below which a geometry counts as exactly planar
one_planar = (C[["planeA", "planeB"]].min(axis=1) < PLANAR) & (C[["planeA", "planeB"]].max(axis=1) >= PLANAR)
summ = {
    "database": DB_PATH.name,
    "records_with_geometry": int(len(geo)),
    "spearman_absdEg_vs_absdtwist": round(float(spearmanr(C.abs_dEg, C.abs_dtwist, nan_policy='omit')[0]), 3),
    "n_absdEg_gt_0.10_one_planar_one_not": int((one_planar & (C.abs_dEg > 0.10)).sum()),
    "share_geometries_planar_rms_lt_0.01": round(float((geo.plane_rms_A < PLANAR).mean()), 4),
    "pairwise_comparisons": int(len(C)),
    "spearman_absdEg_vs_rmsd": round(float(spearmanr(C.abs_dEg, C.heavy_rmsd_A, nan_policy='omit')[0]), 3),
    "spearman_absdEg_vs_flips": round(float(spearmanr(C.abs_dEg, C.syn_anti_flips)[0]), 3),
    "share_flip_when_absdEg_gt_0.10": round(float((C[C.abs_dEg > 0.10].syn_anti_flips > 0).mean()), 3),
    "share_flip_when_absdEg_lt_0.02": round(float((C[C.abs_dEg < 0.02].syn_anti_flips > 0).mean()), 3),
    "n_absdEg_gt_0.10": int((C.abs_dEg > 0.10).sum()),
    "POL_0130_vs_POL_0280": C[(C.A.isin(["POL_0130", "POL_0280"])) & (C.B.isin(["POL_0130", "POL_0280"]))].round(3).to_dict("records"),
    "planarity_vs_zrange_spearman": round(float(spearmanr(geo.plane_rms_A, geo.z_range_A, nan_policy='omit')[0]), 3),
    "geo_0130": geo.loc["POL_0130"].round(3).to_dict() if "POL_0130" in geo.index else None,
    "geo_0280": geo.loc["POL_0280"].round(3).to_dict() if "POL_0280" in geo.index else None,
    "geo_0133": geo.loc["POL_0133"].round(3).to_dict() if "POL_0133" in geo.index else None,
}
(OUT / "geometry_summary.json").write_text(json.dumps(summ, indent=1, default=str))
print(json.dumps(summ, indent=1, default=str))
