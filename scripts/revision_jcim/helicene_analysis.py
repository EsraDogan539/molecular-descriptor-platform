"""Helicene benchmark re-analysis (Reviewer 1, comment 6).

* common ring-number range n = 1-4 for S, Se and Te
* signed deviation of DFT HOMO-LUMO gaps from CCSD(T) IP-EA, by element
* element trend (Te - S, Se - S) per functional, n-matched
* protocol effects that can be separated with the source data:
    - geometry: Set 1 (own geometry) vs Set 2 (B3LYP geometry) for wB97XD and LC-BLYP
    - Te basis: wB97XD/LANL2DZ (Table S9/S10) vs wB97XD/def2-TZVPP (Table S13)
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

SRC = Path(__file__).resolve().parents[2] / "data/sources/kumar_2025_helicenes"
OUT = Path(__file__).resolve().parents[2] / "benchmarks" / "results" / "revision"
OUT.mkdir(parents=True, exist_ok=True)
orb = pd.read_csv(SRC / "helicene_orbital_energies_13_functionals.csv")
cc = pd.read_csv(SRC / "helicene_ccsdt_tables_s5_s8_s11.csv")
s13 = pd.read_csv(SRC / "helicene_gaps_table_s13.csv")
orb["gap"] = orb.LUMO_eV - orb.HOMO_eV
orb["setting"] = orb.functional + np.where(orb.set == "Set 2", "//B3LYP", "")
d = orb.merge(cc[["chalcogen", "n", "IP_minus_EA_eV", "IP_eV", "EA_eV"]], on=["chalcogen", "n"])
d["err"] = d.gap - d.IP_minus_EA_eV
d14 = d[d.n <= 4]

tab = d14.pivot_table(index="setting", columns="chalcogen", values="err", aggfunc="mean").round(3)
tab["Te_minus_S"] = (tab.Te - tab.S).round(3)
tab["Se_minus_S"] = (tab.Se - tab.S).round(3)
tab["MAE_all_n1_4"] = d14.groupby("setting").err.apply(lambda x: x.abs().mean()).round(3)
tab = tab.sort_values("MAE_all_n1_4")
tab.to_csv(OUT / "helicene_signed_errors_n1_4.csv")

# per-n element differences (paired by n), to show the trend is not driven by one n
paired = d14.pivot_table(index=["setting", "n"], columns="chalcogen", values="err")
paired["Te_minus_S"] = paired.Te - paired.S
trend = paired.groupby("setting").Te_minus_S.agg(["mean", "min", "max"]).round(3)

# reference gap itself, n-matched
ref = cc[cc.n <= 4].pivot(index="n", columns="chalcogen", values="IP_minus_EA_eV")
ref_diff = (ref.Te - ref.S).round(3).to_dict()
ip_ea = cc[cc.n <= 4].pivot(index="n", columns="chalcogen", values=["IP_eV", "EA_eV"]).round(3)

# protocol effects
geo = {}
for f in ["wB97XD", "LC-BLYP"]:
    a = d14[(d14.functional == f) & (d14.set == "Set 1")].set_index(["chalcogen", "n"]).gap
    b = d14[(d14.functional == f) & (d14.set == "Set 2")].set_index(["chalcogen", "n"]).gap
    diff = (a - b).dropna()
    geo[f] = {"mean_own_minus_B3LYPgeom": round(float(diff.mean()), 3),
              "max_abs": round(float(diff.abs().max()), 3),
              "by_element": diff.groupby(level=0).mean().round(3).to_dict()}
basis = {}
print(s13.head(25).to_string())
(OUT / "helicene_tables.txt").write_text(tab.to_string() + "\n\n" + trend.to_string() + "\n\n" + ip_ea.to_string())
res = {"signed_errors_n1_4": tab.reset_index().to_dict("records"), "Te_minus_S_by_n_range": trend.reset_index().to_dict("records"),
       "reference_gap_Te_minus_S_by_n": ref_diff, "geometry_protocol_effect": geo}
(OUT / "helicene_summary.json").write_text(json.dumps(res, indent=1))
print(tab.to_string()); print(trend.to_string()); print(ref_diff); print(json.dumps(geo, indent=1)); print(ip_ea)
