"""Figures of the revised ChalMolDB article (Database v1.4): Figure 1, Figure 2, Figure 5 and the TOC graphic.

Run from the repository root:  python scripts/revision_jcim/figures.py
Writes PNG (600 dpi) and TIFF files to benchmarks/results/revision/figures/.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
OUT = ROOT / "benchmarks" / "results" / "revision" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
DB = ROOT / "data" / "chalcogen_database_v1_master.csv.gz"
PAIRS = ROOT / "benchmarks" / "results" / "revision" / "chalcogen_database_v1_master" / "pairs_full.csv"
HEL = ROOT / "data" / "sources" / "kumar_2025_helicenes"
COL = {"S": "#C9A227", "Se": "#2A9D8F", "Te": "#7B5EA7"}
GREY = "#9A9A9A"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.8, "savefig.dpi": 600})
RNG = np.random.default_rng(20261211)


def save(fig, name, tif=False):
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight", pad_inches=0.03)
    if tif:
        fig.savefig(OUT / f"{name}.tif", bbox_inches="tight", pad_inches=0.03, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


db = pd.read_csv(DB, low_memory=False)
db["coll"] = db.Record_ID.str[:3].map({"ERO": "Development", "HAK": "External", "POL": "Polymer", "LIT": "Literature"})
for c in ["S_Count", "Se_Count", "Te_Count", "Eg_eV", "Experimental_Eg_eV"]:
    db[c] = pd.to_numeric(db[c], errors="coerce")
counts = db.coll.value_counts()
uniq = db.InChIKey.dropna().nunique()
dev_uniq = db.loc[db.coll == "Development", "InChIKey"].nunique()


# ---------------- Figure 1: workflow ----------------
def box(ax, x, y, w, h, title, body, lw=1.0, fc="white", fs=6.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.012",
                                fc=fc, ec="black", lw=lw))
    ax.text(x + w / 2, y + h - 0.022, title, ha="center", va="top", fontsize=7.6, fontweight="bold")
    ax.text(x + w / 2, y + h - 0.055, body, ha="center", va="top", fontsize=fs, linespacing=1.25)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="black"))


fig, ax = plt.subplots(figsize=(7.0, 5.6))
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
src = [("Development", f"{counts['Development']:,} DFT records\nD–A molecules (ref 43)"),
       ("External", f"{counts['External']:,} records\nD–A–D oligomer series\n(refs 13, 14)"),
       ("Polymer", f"{counts['Polymer']:,} polymers\n1,323 compiled (refs 39, 40)\n197 curated 2015–2026"),
       ("Literature", f"{counts['Literature']:,} records\nhelicene benchmark,\nmodel compounds")]
w, gap = 0.215, 0.03
x0 = (1 - 4 * w - 3 * gap) / 2
for i, (t, b) in enumerate(src):
    x = x0 + i * (w + gap)
    box(ax, x, 0.82, w, 0.16, t, b, fs=6.0)
    arrow(ax, x + w / 2, 0.82, 0.5 + (x + w / 2 - 0.5) * 0.45, 0.705)
steps = [("Structure standardization and identity",
          "canonical SMILES, InChI, InChIKey; geometry attached only if its graph matches;\n"
          "source record (Record_ID) kept distinct from standardized structure (InChIKey)"),
         ("Property harmonization",
          "gap definition stored per value (orbital, extrapolated, TD-DFT, CCSD(T), optical);\n"
          "measured and derived experimental values flagged; method, basis, conditions retained"),
         ("Curation and quality control",
          "value-by-value check against source tables; repeated structures flagged, not removed;\n"
          "same-level DFT ranges and planarity audited from attached geometries"),
         ("Released database (v1.4)",
          f"{len(db):,} records  |  {uniq:,} unique standardized structures (release-wide)\n"
          f"{dev_uniq:,} unique structures in the development collection"),
         ("Access",
          "web platform (search, record view, comparison, export, query manifests)\n"
          "versioned files with checksums (Zenodo, GitHub)")]
y = 0.585
for i, (t, b) in enumerate(steps):
    hh = 0.11
    box(ax, 0.12, y, 0.76, hh, t, b, lw=1.4 if i == 3 else 1.0, fc="#F2F2F2" if i == 3 else "white")
    if i < len(steps) - 1:
        arrow(ax, 0.5, y, 0.5, y - 0.025)
    y -= 0.135
save(fig, "Figure1_workflow_v1_4", tif=True)

# ---------------- Figure 2: composition ----------------
core = db.Scope_Flag.eq("Core_SSeTe").sum()
# element counts as in the platform's Statistics view (structure atom counts, else donor/acceptor chalcogen)
sys.path.insert(0, str(ROOT))
from database_filters import chalcogen_presence_mask  # noqa: E402
el = {e: int(chalcogen_presence_mask(db, e).sum()) for e in ("S", "Se", "Te")}
labels = ["Development", "External", "Polymer", "Literature", "Core\nS/Se/Te", "Control /\nnon-core",
          "S-\ncontaining", "Se-\ncontaining", "Te-\ncontaining"]
vals = [counts["Development"], counts["External"], counts["Polymer"], counts["Literature"], core, len(db) - core,
        el["S"], el["Se"], el["Te"]]
hatch = ["//", "\\\\", "--", "oo", "xx", "..", "/", "\\", "++"]
fig, ax = plt.subplots(figsize=(7.0, 3.6))
bars = ax.bar(range(9), vals, color="white", edgecolor="black", hatch=hatch, lw=1.0)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v + 60, f"{v:,}", ha="center", va="bottom", fontsize=7)
ax.axvline(3.5, color="grey", ls="--", lw=0.7)
ax.text(1.5, 5600, "Collections", ha="center", fontsize=8)
ax.text(6, 5600, "Scope and chalcogen content", ha="center", fontsize=8)
ax.set_xticks(range(9), labels, fontsize=7)
ax.set_ylim(0, 5900)
ax.set_ylabel("Number of records")
ax.yaxis.grid(True, ls=":", lw=0.6, color="#AAAAAA")
ax.set_axisbelow(True)
save(fig, "Figure2_composition_v1_4", tif=True)

# ---------------- Figure 5 ----------------
P = pd.read_csv(PAIRS)
pol12 = db[(db.coll == "Polymer") & db.Eg_eV.notna() & db.Experimental_Eg_eV.notna()].copy()
pol12["Se"] = pol12.Se_Count > 0
fig, axs = plt.subplots(2, 2, figsize=(7.0, 6.0))
(a, b), (c, d) = axs

# (a) calibration: experimental optical gap regressed on oligomer DFT gap
x, yv = pol12.Eg_eV.to_numpy(), pol12.Experimental_Eg_eV.to_numpy()
k, q = np.polyfit(x, yv, 1)
a.scatter(pol12.Eg_eV[~pol12.Se], pol12.Experimental_Eg_eV[~pol12.Se], s=4, color=GREY, alpha=0.55, lw=0,
          label=f"without Se (n = {(~pol12.Se).sum():,})")
a.scatter(pol12.Eg_eV[pol12.Se], pol12.Experimental_Eg_eV[pol12.Se], s=9, color=COL["Se"], lw=0,
          label=f"Se-containing (n = {pol12.Se.sum()})")
xx = np.array([1.3, 3.9])
a.plot(xx, k * xx + q, color="black", lw=1.1)
a.plot(xx, xx, color="black", ls=":", lw=0.8)
a.text(0.03, 0.97, f"Eg(exp) = {k:.2f} Eg(DFT) + {q:.2f} eV\nr = {np.corrcoef(x, yv)[0, 1]:.2f}; MAE 0.11 eV\n"
       "(in-sample and held-out)", transform=a.transAxes, va="top", fontsize=6.8)
a.set_xlabel("Oligomer DFT gap, B3LYP-D3/6-31G* (eV)")
a.set_ylabel("Experimental optical gap (eV)")
a.legend(loc="lower right", fontsize=6.5, frameon=False, handletextpad=0.2)
a.set_xlim(1.3, 3.95)
a.set_ylim(0.75, 3.0)


# (b) experimental shift by pair set, backbone-level mean and cluster-bootstrap CI
def fam_ci(df):
    f = df.groupby("family_id").dEg_exp.mean().to_numpy()
    bs = [RNG.choice(f, len(f)).mean() for _ in range(10000)]
    return f.mean(), np.percentile(bs, [2.5, 97.5]), len(f)


sets = [("All pairs", P), ("Same source", P[P.same_source]), ("Same full\nrepeat unit", P[P.full_repeat_unit_match]),
        ("Controlled\n(both)", P[P.full_repeat_unit_match & P.same_source])]
for i, (lab, df) in enumerate(sets):
    jit = RNG.uniform(-0.18, 0.18, len(df))
    b.scatter(i + jit, df.dEg_exp, s=6, color=COL["Se"], alpha=0.45, lw=0)
    m, ci, nf = fam_ci(df)
    b.errorbar(i + 0.32, m, yerr=[[m - ci[0]], [ci[1] - m]], fmt="o", color="black", ms=4, capsize=2.5, lw=1)
    b.text(i, 0.33, f"{len(df)} pairs\n{nf} backbones", ha="center", va="top", fontsize=6.2)
b.axhline(0, color="grey", lw=0.7)
b.set_xticks(range(4), [s[0] for s in sets], fontsize=6.8)
b.set_xlim(-0.6, 3.6)
b.set_ylabel("ΔEg, experiment (Se − S, eV)")
b.set_ylim(min(-0.28, P.dEg_exp.min() - 0.02), 0.34)
b.text(0.99, 0.02, "black: backbone-level mean, 95% CI", transform=b.transAxes, ha="right", fontsize=6.2)

# (c) DFT versus experimental shift for the 139 pairs with DFT values
Q = P.dropna(subset=["dEg_dft"])
tol = 0.02
c.axhspan(-tol, tol, color="#EEEEEE", lw=0)
c.axvspan(-tol, tol, color="#EEEEEE", lw=0)
c.scatter(Q.dEg_exp, Q.dEg_dft, s=8, color=COL["Se"], alpha=0.7, lw=0)
c.axhline(0, color="grey", lw=0.6)
c.axvline(0, color="grey", lw=0.6)
same = (np.sign(Q.dEg_exp) == np.sign(Q.dEg_dft)).mean()
base = (Q.dEg_exp < 0).mean()
r = np.corrcoef(Q.dEg_exp, Q.dEg_dft)[0, 1]
c.text(0.98, 0.04, f"{len(Q)} pairs\nsame sign: {same:.0%} (always lower: {base:.0%})\nr = {r:.2f}",
       transform=c.transAxes, ha="right", va="bottom", fontsize=6.6)
c.set_xlabel("ΔEg, experiment (Se − S, eV)")
c.set_ylabel("ΔEg, oligomer DFT (Se − S, eV)")
c.text(0.02, 0.03, "grey bands: |Δ| ≤ 0.02 eV", transform=c.transAxes, va="bottom", fontsize=6.2)

# (d) helicene benchmark
orb = pd.read_csv(HEL / "helicene_orbital_energies_13_functionals.csv")
cc = pd.read_csv(HEL / "helicene_ccsdt_tables_s5_s8_s11.csv")
orb["gap"] = orb.LUMO_eV - orb.HOMO_eV
for e in ["S", "Se", "Te"]:
    r0 = cc[cc.chalcogen == e].sort_values("n")
    d.plot(r0.n, r0.IP_minus_EA_eV, "-o", color=COL[e], ms=4, lw=1.3, label=f"{e}: CCSD(T) IP − EA")
    w1 = orb[(orb.chalcogen == e) & (orb.functional == "wB97XD") & (orb.set == "Set 2")].sort_values("n")
    d.plot(w1.n, w1.gap, "--s", color=COL[e], ms=3.5, mfc="white", lw=0.9)
    b3 = orb[(orb.chalcogen == e) & (orb.functional == "B3LYP") & (orb.set == "Set 1")].sort_values("n")
    d.plot(b3.n, b3.gap, ":^", color=COL[e], ms=3.5, mfc="white", lw=0.9)
d.plot([], [], "--s", color="black", mfc="white", ms=3.5, lw=0.9, label="ωB97XD//B3LYP orbital gap")
d.plot([], [], ":^", color="black", mfc="white", ms=3.5, lw=0.9, label="B3LYP orbital gap")
d.set_xticks([1, 2, 3, 4, 5])
d.set_xlabel("Number of rings n")
d.set_ylabel("Gap (eV)")
d.set_ylim(3.3, 12.2)
d.legend(fontsize=5.8, frameon=False, loc="upper right", ncol=2, columnspacing=0.8, handlelength=2.2)
for axx, lab in zip([a, b, c, d], "abcd"):
    axx.text(-0.16, 1.04, f"({lab})", transform=axx.transAxes, fontweight="bold", fontsize=9)
fig.tight_layout(h_pad=1.6, w_pad=2.0)
save(fig, "Figure5_gaps_v1_4", tif=True)

# ---------------- TOC graphic (3.25 x 1.75 in) ----------------
from rdkit import Chem  # noqa: E402
from rdkit.Chem.Draw import rdMolDraw2D  # noqa: E402
import io  # noqa: E402
from PIL import Image  # noqa: E402

mol = Chem.MolFromSmiles("Cc1ccc(-c2ccc(-c3ccc(C)[se]3)c3nsnc23)s1")
drw = rdMolDraw2D.MolDraw2DCairo(900, 600)
opts = drw.drawOptions()
opts.bondLineWidth = 3
opts.clearBackground = True
opts.fixedFontSize = 34
hl = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in ("S", "Se")]
cols = {i: ((0.79, 0.64, 0.15) if mol.GetAtomWithIdx(i).GetSymbol() == "S" else (0.16, 0.62, 0.56)) for i in hl}
drw.DrawMolecule(mol, highlightAtoms=hl, highlightAtomColors=cols, highlightBonds=[])
drw.FinishDrawing()
img = Image.open(io.BytesIO(drw.GetDrawingText()))

ctrl = P[P.full_repeat_unit_match & P.same_source]
m, ci, nf = fam_ci(ctrl)
fig = plt.figure(figsize=(3.25, 1.75))
fig.text(0.03, 0.93, "ChalMolDB", fontsize=11, fontweight="bold", color="#1F4E79", va="top")
fig.text(0.03, 0.75, f"{len(db):,} records · S/Se/Te\ncalculation + experiment,\nsource kept per value",
         fontsize=5.6, va="top", linespacing=1.3)
axm = fig.add_axes([0.0, 0.0, 0.5, 0.5])
axm.imshow(img)
axm.axis("off")
axp = fig.add_axes([0.62, 0.2, 0.35, 0.62])
jit = RNG.uniform(-0.15, 0.15, len(ctrl))
axp.scatter(jit, ctrl.dEg_exp, s=7, color=COL["Se"], alpha=0.75, lw=0)
axp.errorbar(0.38, m, yerr=[[m - ci[0]], [ci[1] - m]], fmt="o", color="black", ms=3.2, capsize=2, lw=0.9)
axp.axhline(0, color="grey", lw=0.6)
axp.set_xlim(-0.35, 0.6)
axp.set_xticks([])
axp.tick_params(labelsize=5)
axp.set_ylabel("ΔEg, exp. (Se − S, eV)", fontsize=5.4)
axp.set_title(f"S → Se, {len(ctrl)} controlled pairs", fontsize=5.8, pad=3)
axp.spines["bottom"].set_visible(False)
fig.savefig(OUT / "TOC_graphic_3.25x1.75in.png", dpi=600)
fig.savefig(OUT / "TOC_graphic_3.25x1.75in.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
print("written to", OUT)
