"""Revision analyses of the S->Se polymer pairs (Reviewer 1, comments 1-5).

Reads the archived ChalMolDB v1.2 release and writes:
  benchmarks/results/revision/<release>/pairs_full.csv            all pairs, full precision, with family / site / matching annotations
  benchmarks/results/revision/<release>/identical_groups.csv      variability of DFT and experimental gaps inside identical-oligomer groups
  benchmarks/results/revision/<release>/pairs_summary.json        all summary statistics quoted in the response letter
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
REPO = Path(__file__).resolve().parents[2]
DB_PATH = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "data/releases/chalcogen_database_v1_2.csv.gz"
OUT = Path(__file__).resolve().parents[2] / "benchmarks" / "results" / "revision"
OUT = OUT / DB_PATH.name.replace(".csv.gz", "")
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261211)
NBOOT = 20000

db = pd.read_csv(DB_PATH, low_memory=False)
if "Experimental_LUMO_Derived_eV" in db.columns:  # v1.4: drop the deprecated alias, use the renamed field
    db = db.drop(columns=["Experimental_LUMO_eV"], errors="ignore").rename(columns={"Experimental_LUMO_Derived_eV": "Experimental_LUMO_eV"})
pol = db[db.Record_ID.str.startswith("POL_")].copy()
for c in ["Eg_eV", "HOMO_eV", "LUMO_eV", "Experimental_Eg_eV", "Experimental_HOMO_eV",
          "Experimental_LUMO_eV", "TDDFT_S1_eV", "Se_Count"]:
    pol[c] = pd.to_numeric(pol[c], errors="coerce")
pol = pol.set_index("Record_ID", drop=False)


def se_to_s(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    rw = Chem.RWMol(m)
    hit = False
    for a in rw.GetAtoms():
        if a.GetSymbol() == "Se":
            a.SetAtomicNum(16)
            hit = True
    if not hit:
        return None
    mm = rw.GetMol()
    Chem.SanitizeMol(mm)
    return Chem.MolToInchiKey(mm)


def key(smiles):
    m = Chem.MolFromSmiles(smiles)
    return Chem.MolToInchiKey(m) if m is not None else None


def se_sites(smiles):
    """Classify every Se atom: selenadiazole (Se-N), fused selenophene, or isolated selenophene."""
    m = Chem.MolFromSmiles(smiles)
    ri = m.GetRingInfo()
    out = []
    for a in m.GetAtoms():
        if a.GetSymbol() != "Se":
            continue
        if any(n.GetSymbol() == "N" for n in a.GetNeighbors()):
            out.append("selenadiazole")
            continue
        allr = list(ri.AtomRings())
        rings = [i for i, r in enumerate(allr) if a.GetIdx() in r]
        fused = False
        for i in rings:
            for j, other in enumerate(allr):
                if j != i and len(set(allr[i]) & set(other)) >= 2:
                    fused = True
        out.append("fused selenophene" if fused else "selenophene")
    return out


def source_tag(s):
    s = str(s)
    if "source ref." in s:
        return s.split("source ref.")[-1].strip()
    return s.split(" ")[0]


pol["S_backbone"] = [se_to_s(s) if n > 0 else k for s, n, k in
                     zip(pol.Canonical_SMILES, pol.Se_Count.fillna(0), pol.InChIKey)]
pol["Monomer_key"] = [key(s) for s in pol.Source_Monomer_SMILES]
pol["Monomer_key_SeToS"] = [se_to_s(s) if "Se" in str(s) else k
                            for s, k in zip(pol.Source_Monomer_SMILES, pol.Monomer_key)]
pol["Source_tag"] = [source_tag(s) for s in pol.Experimental_Eg_Source]

# ---- pairs -------------------------------------------------------------------------------
by_key = pol.groupby("InChIKey").groups
rows = []
for _, r in pol[pol.Se_Count > 0].iterrows():
    k = r.S_backbone
    if k not in by_key:
        continue
    for sid in by_key[k]:
        s = pol.loc[sid]
        sites = se_sites(r.Canonical_SMILES)
        mono_sites = se_sites(r.Source_Monomer_SMILES)
        rows.append({
            "Se_record": r.Record_ID, "Se_name": r.Molecule_Name, "S_record": s.Record_ID,
            "S_name": s.Molecule_Name, "family": k,
            "Se_oligomer_key": r.InChIKey,
            "dEg_exp": r.Experimental_Eg_eV - s.Experimental_Eg_eV,
            "dEg_dft": r.Eg_eV - s.Eg_eV,
            "dHOMO_dft": r.HOMO_eV - s.HOMO_eV, "dLUMO_dft": r.LUMO_eV - s.LUMO_eV,
            "dHOMO_exp": r.Experimental_HOMO_eV - s.Experimental_HOMO_eV,
            "dLUMO_exp_derived": r.Experimental_LUMO_eV - s.Experimental_LUMO_eV,
            "n_Se_oligomer": len(sites), "n_Se_repeat_unit": len(mono_sites),
            "Se_sites": ";".join(sorted(set(mono_sites))),
            "full_repeat_unit_match": r.Monomer_key_SeToS == s.Monomer_key,
            "same_source": r.Source_tag == s.Source_tag,
            "Se_source": r.Source_tag, "S_source": s.Source_tag,
        })
P = pd.DataFrame(rows)
fam_ids = {k: f"F{i+1:02d}" for i, k in enumerate(P.groupby("family").dEg_exp.size()
                                                     .sort_values(ascending=False).index)}
P["family_id"] = P.family.map(fam_ids)
P = P.sort_values(["family_id", "Se_record", "S_record"])
P.round(5).to_csv(OUT / "pairs_full.csv", index=False)
print("pairs:", len(P))


# ---- helpers ------------------------------------------------------------------------------
def frac_neg(x, tol=0.0):
    x = np.asarray(x, float)
    return float(np.mean(x < -tol))


def cluster_boot(df, col, stat="mean", groups="family_id"):
    g = {k: v[col].to_numpy(float) for k, v in df.groupby(groups)}
    keys = list(g)
    vals = []
    for _ in range(NBOOT):
        pick = RNG.choice(len(keys), len(keys), replace=True)
        x = np.concatenate([g[keys[i]] for i in pick])
        vals.append(x.mean() if stat == "mean" else np.mean(x < 0))
    return [round(float(np.percentile(vals, 2.5)), 3), round(float(np.percentile(vals, 97.5)), 3)]


def family_level(df, col):
    f = df.groupby("family_id")[col].mean()
    boot = [f.sample(len(f), replace=True, random_state=int(RNG.integers(1e9))).mean() for _ in range(NBOOT)]
    return {"n_families": int(len(f)), "mean_of_family_means": round(float(f.mean()), 3),
            "median_of_family_means": round(float(f.median()), 3),
            "ci95": [round(float(np.percentile(boot, 2.5)), 3), round(float(np.percentile(boot, 97.5)), 3)],
            "families_negative": int((f < 0).sum()), "families_positive": int((f > 0).sum()),
            "families_zero": int((f == 0).sum())}


def sign_test(k, n):
    from scipy.stats import binomtest
    return round(float(binomtest(k, n, 0.5).pvalue), 4)


def mixed(df, col):
    import statsmodels.formula.api as smf
    d = df[["family_id", "Se_record", "S_record", col]].dropna().rename(columns={col: "y"})
    d["one"] = 1
    md = smf.mixedlm("y ~ 1", d, groups="family_id",
                     vc_formula={"Se": "0 + C(Se_record)", "S": "0 + C(S_record)"}, re_formula="1")
    r = md.fit(reml=True, method="lbfgs")
    ci = r.conf_int().loc["Intercept"].tolist()
    return {"intercept": round(float(r.params["Intercept"]), 3), "se": round(float(r.bse["Intercept"]), 3),
            "ci95": [round(ci[0], 3), round(ci[1], 3)], "converged": bool(r.converged)}


def describe_pairs(df, label):
    e, t = df.dEg_exp.to_numpy(), df.dEg_dft.to_numpy()
    out = {"label": label, "n_pairs": int(len(df)), "n_Se_records": int(df.Se_record.nunique()),
           "n_S_records": int(df.S_record.nunique()), "n_families": int(df.family_id.nunique())}
    if len(df) == 0:
        return out
    out.update({
        "exp_mean": round(float(e.mean()), 3), "exp_median": round(float(np.median(e)), 3),
        "exp_share_lower": round(frac_neg(e), 3),
        "dft_mean": round(float(t.mean()), 3), "dft_share_lower": round(frac_neg(t), 3),
    })
    if df.family_id.nunique() > 2:
        out["exp_mean_cluster_ci95"] = cluster_boot(df, "dEg_exp")
        out["exp_family_level"] = family_level(df, "dEg_exp")
    return out


S = {}
S["counts"] = {
    "pairs": len(P), "Se_records": int(P.Se_record.nunique()), "S_records": int(P.S_record.nunique()),
    "families_S_backbone": int(P.family_id.nunique()),
    "Se_oligomer_structures": int(P.Se_oligomer_key.nunique()),
    "max_reuse_Se_record": int(P.Se_record.value_counts().max()),
    "max_reuse_S_record": int(P.S_record.value_counts().max()),
    "pairs_per_family": P.family_id.value_counts().sort_index().to_dict(),
    "largest_family_share_of_pairs": round(float(P.family_id.value_counts().max() / len(P)), 3),
}
S["sites"] = {
    "site_classes": P.drop_duplicates("Se_record").Se_sites.value_counts().to_dict(),
    "n_Se_per_repeat_unit": P.drop_duplicates("Se_record").n_Se_repeat_unit.value_counts().sort_index().to_dict(),
}

# R1-1 derived LUMO
ok = pol.Experimental_HOMO_eV.notna() & pol.Experimental_LUMO_eV.notna()
resid = (pol.Experimental_LUMO_eV - pol.Experimental_HOMO_eV - pol.Experimental_Eg_eV)[ok]
pp = P.dropna(subset=["dHOMO_exp"])
S["R1_1_lumo_derived"] = {
    "records_with_exp_HOMO_LUMO": int(ok.sum()),
    "max_abs_residual_LUMO_minus_HOMO_minus_Eg": float(resid.abs().max()),
    "pairs_with_levels": int(len(pp)),
    "pairs_identity_dLUMO_minus_dHOMO_eq_dEg": int(np.isclose(pp.dLUMO_exp_derived - pp.dHOMO_exp, pp.dEg_exp,
                                                              atol=1e-9).sum()),
    "dHOMO_exp_mean": round(float(pp.dHOMO_exp.mean()), 3),
    "dHOMO_exp_cluster_ci95": cluster_boot(pp, "dHOMO_exp"),
    "dHOMO_exp_share_up": round(float((pp.dHOMO_exp > 0).mean()), 3),
    "dHOMO_dft_mean_same_pairs": round(float(pp.dHOMO_dft.mean()), 3),
    "dLUMO_dft_mean_same_pairs": round(float(pp.dLUMO_dft.mean()), 3),
    "dHOMO_dft_mean_all": round(float(P.dHOMO_dft.mean()), 3),
    "dLUMO_dft_mean_all": round(float(P.dLUMO_dft.mean()), 3),
    "dHOMO_dft_cluster_ci95": cluster_boot(P, "dHOMO_dft"),
    "dLUMO_dft_cluster_ci95": cluster_boot(P, "dLUMO_dft"),
}

# R1-2 controlled subsets
S["R1_2_subsets"] = {
    "all": describe_pairs(P, "all 139 pairs"),
    "full_repeat_unit": describe_pairs(P[P.full_repeat_unit_match], "identical full repeat unit (side chains)"),
    "same_source": describe_pairs(P[P.same_source], "same source publication"),
    "full_and_same_source": describe_pairs(P[P.full_repeat_unit_match & P.same_source],
                                           "identical full repeat unit and same source"),
}
ctrl = P[P.full_repeat_unit_match & P.same_source]
ctrl.round(5).to_csv(OUT / "pairs_controlled.csv", index=False)
for site in ["selenophene", "fused selenophene", "selenadiazole"]:
    S["R1_2_subsets"][f"site_{site}"] = describe_pairs(P[P.Se_sites == site], f"Se site: {site}")

# R1-3 identical-oligomer groups
G = []
for k, g in pol.groupby("InChIKey"):
    if len(g) < 2:
        continue
    G.append({"InChIKey": k, "n": len(g), "records": ";".join(g.Record_ID),
              "dft_range": g.Eg_eV.max() - g.Eg_eV.min(), "dft_sd": g.Eg_eV.std(),
              "exp_range": g.Experimental_Eg_eV.max() - g.Experimental_Eg_eV.min(),
              "has_Se": bool((g.Se_Count > 0).any())})
G = pd.DataFrame(G).sort_values("dft_range", ascending=False)
G.round(4).to_csv(OUT / "identical_groups.csv", index=False)
# pooled within-group SD (one-way)
dev = []
for k, g in pol.groupby("InChIKey"):
    if len(g) >= 2:
        dev.extend((g.Eg_eV - g.Eg_eV.mean()).tolist())
dfree = sum(len(g) - 1 for _, g in pol.groupby("InChIKey") if len(g) >= 2)
pooled_sd = float(np.sqrt(np.sum(np.square(dev)) / dfree))
expdev = []
for k, g in pol.groupby("InChIKey"):
    if len(g) >= 2:
        expdev.extend((g.Experimental_Eg_eV - g.Experimental_Eg_eV.mean()).tolist())
S["R1_3_identical_groups"] = {
    "groups": int(len(G)), "records_in_groups": int(G.n.sum()),
    "dft_range_median": round(float(G.dft_range.median()), 3),
    "dft_range_p90": round(float(G.dft_range.quantile(0.9)), 3),
    "dft_range_max": round(float(G.dft_range.max()), 3),
    "groups_dft_range_gt_0.05": int((G.dft_range > 0.05).sum()),
    "groups_dft_range_gt_0.10": int((G.dft_range > 0.10).sum()),
    "groups_dft_range_eq_0": int((G.dft_range < 1e-6).sum()),
    "pooled_within_group_sd_dft": round(pooled_sd, 3),
    "pooled_within_group_sd_exp": round(float(np.sqrt(np.sum(np.square(expdev)) / dfree)), 3),
    "exp_range_median": round(float(G.exp_range.median()), 3),
    "POL_0130": pol.loc["POL_0130", ["Molecule_Name", "Eg_eV", "HOMO_eV", "LUMO_eV", "InChIKey"]].to_dict(),
    "POL_0280": pol.loc["POL_0280", ["Molecule_Name", "Eg_eV", "HOMO_eV", "LUMO_eV", "InChIKey"]].to_dict(),
    "POL_0133": pol.loc["POL_0133", ["Molecule_Name", "Eg_eV", "HOMO_eV", "LUMO_eV", "InChIKey"]].to_dict(),
}
# sensitivity: one DFT value per standardized oligomer (group mean)
gm = pol.groupby("InChIKey").Eg_eV.mean()
P["dEg_dft_groupmean"] = [gm[a] - gm[b] for a, b in zip(P.Se_oligomer_key, P.family)]
P["dft_noise_flag"] = [max(G.set_index("InChIKey").dft_range.get(a, 0), G.set_index("InChIKey").dft_range.get(b, 0))
                       for a, b in zip(P.Se_oligomer_key, P.family)]
S["R1_3_sensitivity_group_mean_dft"] = {
    "dft_mean": round(float(P.dEg_dft_groupmean.mean()), 3),
    "dft_share_lower": round(frac_neg(P.dEg_dft_groupmean), 3),
    "pairs_touching_group_with_dft_range_gt_0.10": int((P.dft_noise_flag > 0.10).sum()),
}
# collapse to unique structure pairs (one row per Se-oligomer x S-oligomer combination)
U = P.groupby(["Se_oligomer_key", "family", "family_id"]).agg(
    dEg_exp=("dEg_exp", "mean"), dEg_dft=("dEg_dft_groupmean", "mean"), n=("dEg_exp", "size")).reset_index()
S["unique_structure_pairs"] = {"n": int(len(U)), "exp_mean": round(float(U.dEg_exp.mean()), 3),
                               "exp_share_lower": round(frac_neg(U.dEg_exp), 3),
                               "dft_mean": round(float(U.dEg_dft.mean()), 3),
                               "dft_share_lower": round(frac_neg(U.dEg_dft), 3)}

# R1-4 dependence
S["R1_4_dependence"] = {
    "naive_exp_mean_ci95": [round(float(P.dEg_exp.mean() - 1.96 * P.dEg_exp.std() / np.sqrt(len(P))), 3),
                            round(float(P.dEg_exp.mean() + 1.96 * P.dEg_exp.std() / np.sqrt(len(P))), 3)],
    "cluster_bootstrap_exp_mean_ci95": cluster_boot(P, "dEg_exp"),
    "cluster_bootstrap_exp_share_lower_ci95": cluster_boot(P, "dEg_exp", stat="share"),
    "family_level_exp": family_level(P, "dEg_exp"),
    "family_level_dft": family_level(P, "dEg_dft"),
    "family_sign_test_p_exp": None,
    "mixed_model_exp": mixed(P, "dEg_exp"),
    "mixed_model_dft": mixed(P, "dEg_dft"),
}
fl = S["R1_4_dependence"]["family_level_exp"]
S["R1_4_dependence"]["family_sign_test_p_exp"] = sign_test(fl["families_negative"],
                                                           fl["families_negative"] + fl["families_positive"])
flc = S["R1_2_subsets"]["full_and_same_source"]["exp_family_level"]
S["R1_2_subsets"]["full_and_same_source"]["family_sign_test_p_exp"] = sign_test(
    flc["families_negative"], flc["families_negative"] + flc["families_positive"])
fam_tab = P.groupby("family_id").agg(n_pairs=("dEg_exp", "size"), n_Se=("Se_record", "nunique"),
                                     n_S=("S_record", "nunique"), exp_mean=("dEg_exp", "mean"),
                                     dft_mean=("dEg_dft", "mean"), Se_names=("Se_name", lambda s: ", ".join(sorted(set(s)))),
                                     sites=("Se_sites", "first"))
fam_tab.round(3).to_csv(OUT / "families.csv")

# R1-5 directional agreement
def contingency(df, tol, coldft="dEg_dft"):
    def cls(x):
        return np.where(x < -tol, "lower", np.where(x > tol, "higher", "negligible"))
    df = df[df[coldft].notna()]
    # differences of two-decimal source values carry floating-point noise (0.02 -> 0.020000000000000018);
    # round before classifying so that "0.02 eV or less" is negligible as stated
    ce, cd = cls(np.round(df.dEg_exp.to_numpy(), 6)), cls(np.round(df[coldft].to_numpy(), 6))
    tab = pd.crosstab(pd.Series(ce, name="exp"), pd.Series(cd, name="dft"))
    return tab


def agreement(df, coldft="dEg_dft"):
    df = df[df[coldft].notna()]  # pairs in which both polymers have DFT values
    e, t = np.round(df.dEg_exp.to_numpy(), 6), np.round(df[coldft].to_numpy(), 6)  # see contingency()
    from scipy.stats import pearsonr, spearmanr
    res = {"n_pairs_with_dft": int(len(df)),
           "same_sign_strict": round(float(np.mean(np.sign(e) == np.sign(t))), 3),
           "baseline_always_lower": round(frac_neg(e), 3),
           "pearson_r": round(float(pearsonr(e, t)[0]), 3), "pearson_p": float(pearsonr(e, t)[1]),
           "spearman_rho": round(float(spearmanr(e, t)[0]), 3),
           "mae_raw": round(float(np.mean(np.abs(e - t))), 3),
           "mae_scaled_by_slope_0.56": round(float(np.mean(np.abs(e - 0.56 * t))), 3),
           "mae_baseline_constant_mean": round(float(np.mean(np.abs(e - e.mean()))), 3),
           "mae_baseline_zero": round(float(np.mean(np.abs(e))), 3)}
    for tol in (0.02, 0.05):
        ce = np.where(e < -tol, -1, np.where(e > tol, 1, 0))
        cd = np.where(t < -tol, -1, np.where(t > tol, 1, 0))
        dec = (ce != 0) & (cd != 0)
        res[f"tol_{tol}"] = {"decisive_pairs": int(dec.sum()),
                             "agreement_decisive": round(float(np.mean(ce[dec] == cd[dec])), 3) if dec.any() else None,
                             "baseline_always_lower_decisive": round(float(np.mean(ce[dec] == -1)), 3) if dec.any() else None,
                             "three_class_agreement": round(float(np.mean(ce == cd)), 3)}
    return res


S["R1_5_agreement"] = {
    "dft_exact_zero_pairs": int((P.dEg_dft.abs() < 0.005).sum()),
    "dft_abs_lt_0.01": int((P.dEg_dft.abs() < 0.01).sum()),
    "all_pairs": agreement(P),
    "all_pairs_groupmean_dft": agreement(P, "dEg_dft_groupmean"),
    "controlled_subset": agreement(ctrl) if len(ctrl) > 5 else None,
    "contingency_strict": contingency(P, 0.0).to_dict(),
    "contingency_tol_0.02": contingency(P, 0.02).to_dict(),
    "contingency_tol_0.05": contingency(P, 0.05).to_dict(),
}
fm = P.groupby("family_id")[["dEg_exp", "dEg_dft"]].mean()
from scipy.stats import pearsonr
S["R1_5_agreement"]["family_level"] = {
    "n": int(len(fm)), "same_sign": round(float(np.mean(np.sign(fm.dEg_exp) == np.sign(fm.dEg_dft))), 3),
    "baseline_always_lower": round(float(np.mean(fm.dEg_exp < 0)), 3),
    "pearson_r": round(float(pearsonr(fm.dEg_exp, fm.dEg_dft)[0]), 3),
}
(OUT / "pairs_summary.json").write_text(json.dumps(S, indent=1, default=str))
print(json.dumps(S, indent=1, default=str))
