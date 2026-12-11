"""Access to the 3D structures distributed with ChalMolDB.

Development collection (data/structures_3d_v1.sdf.gz): the coordinates are the DFT-optimized structures (B3LYP/6-311+G(d), Jaguar) published by
Haciefendioglu and Yildirim, J. Chem. Inf. Model. 2025, 65, 5360-5369
(https://doi.org/10.1021/acs.jcim.5c00345), Supporting Information ci5c00345_si_002.zip,
under a CC BY 4.0 licence. They are redistributed unmodified; ChalMolDB adds only the
record identifier, InChIKey, source and licence fields to each SDF entry.

External collection (data/structures_3d_external.sdf.gz): B3LYP/LANL2DZ geometries supplied by the
H. Kayı group (Ankara University) for the records whose geometry file passes the identity, formula and
bond-length checks of scripts/build_external_structures.py.

Polymer collection (data/structures_3d_polymer.sdf.gz): B3LYP-D3/6-31G* oligomer geometries published by
Liu, Yan & Liu, Nanoscale 2025, 17, 7865 (MIT License), attached when the geometry has the same InChIKey as
the oligomer SMILES (scripts/build_database_v1_2.py).
"""

import gzip
import itertools
import math
from pathlib import Path

from public_labels import public_record_id

STRUCTURES_3D_PATH = Path("data/structures_3d_v1.sdf.gz")
EXTERNAL_STRUCTURES_3D_PATH = Path("data/structures_3d_external.sdf.gz")
POLYMER_STRUCTURES_3D_PATH = Path("data/structures_3d_polymer.sdf.gz")
STRUCTURE_BUNDLES = (STRUCTURES_3D_PATH, EXTERNAL_STRUCTURES_3D_PATH, POLYMER_STRUCTURES_3D_PATH)
RECORD_ID_FIELD = "ChalMolDB_Record_ID"
COORDINATE_ATTRIBUTION = (
    "3D coordinates: Haciefendioglu & Yildirim, J. Chem. Inf. Model. 2025, 65, 5360–5369 "
    "(doi:10.1021/acs.jcim.5c00345), Supporting Information; B3LYP/6-311+G(d); "
    "CC BY 4.0; redistributed unmodified."
)


def parse_sdf_blocks(text):
    """Split multi-record SDF text into {public record ID: SDF block}."""
    blocks = {}
    for raw in text.split("$$$$"):
        block = raw.strip("\n")
        if not block.strip():
            continue
        lines = block.splitlines()
        record_id = None
        for i, line in enumerate(lines):
            if line.strip() == f"> <{RECORD_ID_FIELD}>" and i + 1 < len(lines):
                record_id = lines[i + 1].strip()
                break
        if record_id:
            blocks[record_id] = block + "\n$$$$\n"
    return blocks


def load_structure_blocks(path=STRUCTURES_3D_PATH):
    """Load all 3D structure blocks; returns an empty mapping if the bundle is absent."""
    path = Path(path)
    if not path.exists():
        return {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return parse_sdf_blocks(handle.read())


def load_all_structure_blocks(paths=STRUCTURE_BUNDLES):
    """Load and merge every available bundle (development and external)."""
    blocks = {}
    for path in paths:
        blocks.update(load_structure_blocks(path))
    return blocks


def sdf_field(block, name):
    """Return the value of an SDF data field in ``block``, or None."""
    lines = block.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == f"> <{name}>" and i + 1 < len(lines):
            return lines[i + 1].strip()
    return None


def coordinate_attribution(block):
    """Attribution caption for one SDF block, built from its source and licence fields."""
    record_id = sdf_field(block, RECORD_ID_FIELD) or ""
    if record_id.startswith("DEV_"):
        return COORDINATE_ATTRIBUTION
    source = sdf_field(block, "Coordinate_Source")
    license_text = sdf_field(block, "Coordinate_License")
    if not source:
        return None
    return f"3D coordinates: {source}" + (f"; {license_text}." if license_text else ".")


def structure_block_for(record_id, blocks):
    """Return the SDF block for an internal or public record ID, or None."""
    if record_id is None:
        return None
    return blocks.get(public_record_id(str(record_id)))


def molblock_atoms(block):
    """Return [(element, (x, y, z)), ...] from the V2000 atom block of an SDF entry."""
    lines = block.splitlines()
    start = next(i for i, line in enumerate(lines) if "V2000" in line)
    n_atoms = int(lines[start][:3])
    atoms = []
    for line in lines[start + 1:start + 1 + n_atoms]:
        xyz = tuple(float(line[10 * j:10 * (j + 1)]) for j in range(3))
        atoms.append((line[31:34].strip(), xyz))
    return atoms


def geometry_descriptors(atoms):
    """Coordinate-derived fields of the database, over all atoms (hydrogens included).

    Planarity_Proxy_Z_Range: max - min of the z coordinates in the source frame (legacy field up to Database v1.3;
        not rotation invariant, replaced in v1.4 by planarity_descriptors);
    Radius_of_Gyration: unweighted, about the geometric centre;
    Max/Mean/Std_Interatomic_Distance: over all atom pairs (population standard deviation).
    """
    xyz = [c for _, c in atoms]
    n = len(xyz)
    centre = [sum(c[j] for c in xyz) / n for j in range(3)]
    rg = math.sqrt(sum(sum((c[j] - centre[j]) ** 2 for j in range(3)) for c in xyz) / n)
    d = [math.dist(a, b) for a, b in itertools.combinations(xyz, 2)]
    mean = sum(d) / len(d)
    std = math.sqrt(sum((x - mean) ** 2 for x in d) / len(d))
    z = [c[2] for c in xyz]
    return {
        "Planarity_Proxy_Z_Range": round(max(z) - min(z), 4),
        "Radius_of_Gyration": round(rg, 6),
        "Max_Interatomic_Distance": round(max(d), 6),
        "Mean_Interatomic_Distance": round(mean, 6),
        "Std_Interatomic_Distance": round(std, 6),
    }


def planarity_descriptors(block):
    """Rotation-invariant planarity fields of Database v1.4 for one SDF block (requires RDKit and NumPy).

    Backbone_Plane_RMS_A / Backbone_Plane_Max_A: RMS and largest distance of the conjugated heavy atoms from their
    least-squares plane (normal = smallest principal axis of the centred coordinates; no alignment convention).
    Mean_Interring_Torsion_deg: mean deviation from coplanarity (0-90 deg) over single bonds joining two rings.
    Returns None if the block cannot be read or has fewer than four conjugated heavy atoms.
    """
    import numpy as np
    import pandas as pd
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms

    mol = Chem.MolFromMolBlock(block, removeHs=False, sanitize=True)
    if mol is None:
        return None
    heavy = [a.GetIdx() for a in mol.GetAtoms()
             if a.GetAtomicNum() > 1 and any(b.GetIsConjugated() for b in a.GetBonds())]
    if len(heavy) < 4:
        return None
    pos = mol.GetConformer().GetPositions()[heavy]
    pos = pos - pos.mean(axis=0)
    normal = np.linalg.svd(pos, full_matrices=False)[2][2]
    dev = pos @ normal
    conf = mol.GetConformer()
    twists = []
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if not (a.IsInRing() and c.IsInRing()):
            continue
        na = sorted((n for n in a.GetNeighbors() if n.GetIdx() != c.GetIdx() and n.GetAtomicNum() > 1),
                    key=lambda x: (-x.GetAtomicNum(), x.GetIdx()))
        nc = sorted((n for n in c.GetNeighbors() if n.GetIdx() != a.GetIdx() and n.GetAtomicNum() > 1),
                    key=lambda x: (-x.GetAtomicNum(), x.GetIdx()))
        if na and nc:
            phi = abs(rdMolTransforms.GetDihedralDeg(conf, na[0].GetIdx(), a.GetIdx(), c.GetIdx(), nc[0].GetIdx()))
            twists.append(min(phi, 180.0 - phi))
    return {"Backbone_Plane_RMS_A": f"{float(np.sqrt(np.mean(dev ** 2))):.4f}",
            "Backbone_Plane_Max_A": f"{float(np.max(np.abs(dev))):.4f}",
            "Mean_Interring_Torsion_deg": f"{float(np.mean(twists)):.2f}" if twists else pd.NA}


def structure_viewer_html(block, width=640, height=360):
    """Interactive 3Dmol.js viewer (via py3Dmol) for one SDF block; None if py3Dmol is unavailable."""
    try:
        import py3Dmol
    except ImportError:
        return None
    view = py3Dmol.view(width=width, height=height)
    view.addModel(block, "sdf")
    view.setStyle({"stick": {"radius": 0.14}, "sphere": {"scale": 0.22}})
    view.setBackgroundColor("white")
    view.zoomTo()
    return view._make_html()
