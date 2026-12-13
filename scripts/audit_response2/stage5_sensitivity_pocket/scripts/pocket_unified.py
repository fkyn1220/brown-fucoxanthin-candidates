#!/usr/bin/env python3
"""Audit-response-2 stage5 (P1): pocket / local-void volume, unified conditions.

Recomputes, with ONE code path and identical parameters, the local void volume
around the catalytic/substrate centre for:
  OG0010211_full  ESMFold model 9-408 aa (stage7), centre = transferred uric
                  acid (URC) centroid from HpxO superposition (stage7)
  OG0010211_old272 AlphaFold D8LE88 (272 aa), centre = transferred URC centroid
                  (validation) -- continuity check only
  HpxO_3RP7       Klebsiella pneumoniae HpxO, PDB 3RP7 chain A (native,
                  FAD + uric acid complex), centre = native URC centroid
  OG0012280       AlphaFold D7FSN7 (463 aa), centre = transferred Fe position
                  (validation, from 5C3P/1GP6/6XJJ superposition)
  ANS_1GP6        Arabidopsis anthocyanidin synthase, PDB 1GP6 chain A
                  (native, Fe + dihydroquercetin), centre = native FE2
                  -- 2OG reference for OG0012280

Primary definition (identical to validation/structure local_void.py and
stage7 structure_full.py, so prior values 399 / 484 / 100 A^3 are reproduced
under occupancy='protein_only_prior'):
  grid spacing 0.8 A over centre +/-22 A; surf = min over atoms of
  (distance - vdW radius); void point = surf > probe (1.4 A);
  volume = (#void points within R of centre) * spacing^3, R = 8/10/12/15 A.

Unified-condition corrections / sensitivity axes (all structures, same code):
  occupancy:
    protein_only_prior : ATOM records only (prior definition; note this drops
                         the 88 HETATM MSE atoms of 3RP7)
    protein_only       : ATOM + MSE (selenomethionine counted as protein)
    protein_cofactor   : protein + cofactor atoms (FAD for OG0010211/HpxO,
                         transferred NI+AKG for OG0012280, FE2 for ANS);
                         substrate ligand itself excluded, so the void is the
                         space remaining beyond the cofactor
    protein_cofactor_substrate : additionally + substrate (URC / DH2);
                         OG0012280 has no substrate coordinates (= cofactor row)
  probe radius: 0.0 / 1.0 / 1.4 / 2.0 / 2.5 A (R=10, protein_only & cofactor)
  grid spacing: 0.5 / 0.8 / 1.0 A (probe 1.4, R=10)
  centre: alternative centre (isoalloxazine centroid for OG0010211/HpxO;
          transferred AKG centroid for OG0012280) at primary settings
  connected component: volume of the void component (6-connectivity) that
          contains the seed point nearest the centre, within R=10/12, and
          whether it touches the R-sphere boundary (open to outside the
          sphere) -- distinguishes a local cavity from exterior solvent that
          merely falls inside the sphere.
  ray enclosure: 642 Fibonacci directions, steps 2..10 A by 1 A, blocked if
          a protein atom comes within 1.9 A (prior definition).
  lining residues within 10 A of centre + hydrophobic fraction (AILMFVWY).

neoxanthin (PubChem CID 5282217 3D SDF, validation/structure/results):
  vdW-union volume at spacing 0.5/0.8 A, with and without H; heavy-atom
  extent (max pairwise distance, PCA 4-sd extents, bounding box).

No docking. Ligand/cofactor coordinates for the candidates are superposition
transfers (hypotheses), not observed binding poses.
"""
import csv, itertools
from pathlib import Path
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage5_sensitivity_pocket"
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
       "FE": 1.55, "MN": 1.55, "NI": 1.63, "H": 1.20, "SE": 1.90}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V", "MSE": "M"}
HYDRO = set("AILMFVWY")
ISO_NAMES = {"N1", "C2", "O2", "N3", "C4", "O4", "C4X", "N5", "C5X", "C6",
             "C7", "C7M", "C8", "C8M", "C9", "C9A", "N10"}


def parse_pdb(path, chain=None):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM  ", "HETATM")):
            ch = line[21]
            if chain and ch != chain:
                continue
            try:
                atoms.append(dict(
                    rec=line[:6].strip(), name=line[12:16].strip(),
                    res=line[17:20].strip(), chain=ch, seq=int(line[22:26]),
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    elem=(line[76:78].strip() or line[12:16].strip()[0]).upper()))
            except ValueError:
                pass
    return atoms


def xyz(atoms):
    return np.array([[a["x"], a["y"], a["z"]] for a in atoms], float)


def centroid(atoms):
    return xyz(atoms).mean(0)


# ---------------- structures & centres ----------------
full = parse_pdb(BASE / "audit_response/stage7_localization/structures/esmfold_OG0010211ext_ect9-408.pdb")
full_lig = parse_pdb(BASE / "audit_response/stage7_localization/structures/transferred_FAD_URC_full_from_3RP7.pdb")
old = parse_pdb(BASE / "validation/structure/structures/AF-D8LE88-F1-model_v6.pdb")
old_lig = parse_pdb(BASE / "validation/structure/structures/OG0010211_transferred_FAD_URC_from_3RP7.pdb")
hpxo = parse_pdb(BASE / "validation/structure/structures/reference/3RP7.pdb", chain="A")
og12280 = parse_pdb(BASE / "validation/structure/structures/AF-D7FSN7-F1-model_v6.pdb")
og12280_lig = parse_pdb(BASE / "validation/structure/structures/OG0012280_transferred_NI_AKG_from_5C3P.pdb")
ans = parse_pdb(BASE / "validation/structure/structures/reference/1GP6.pdb", chain="A")

STRUCTS = {
    "OG0010211_full_ESM9-408": dict(
        atoms=full, cofactor=[a for a in full_lig if a["res"] == "FAD"],
        substrate=[a for a in full_lig if a["res"] == "URC"],
        centre=np.load(BASE / "audit_response/stage7_localization/results/full_substrate_centroid.npy"),
        centre_def="transferred URC centroid (stage7 superposition vs 3RP7)",
        alt_centre=np.load(BASE / "audit_response/stage7_localization/results/full_isoalloxazine_centroid.npy"),
        alt_def="transferred FAD isoalloxazine centroid"),
    "OG0010211_old272_AF-D8LE88": dict(
        atoms=old, cofactor=[a for a in old_lig if a["res"] == "FAD"],
        substrate=[a for a in old_lig if a["res"] == "URC"],
        centre=np.load(BASE / "validation/structure/results/OG0010211_substrate_site_centroid.npy"),
        centre_def="transferred URC centroid (validation superposition vs 3RP7)",
        alt_centre=None, alt_def=""),
    "HpxO_3RP7_chainA_native": dict(
        atoms=hpxo, cofactor=[a for a in hpxo if a["res"] == "FAD"],
        substrate=[a for a in hpxo if a["res"] == "URC"],
        centre=centroid([a for a in hpxo if a["res"] == "URC"]),
        centre_def="native URC centroid (PDB 3RP7 chain A)",
        alt_centre=centroid([a for a in hpxo if a["res"] == "FAD" and a["name"] in ISO_NAMES]),
        alt_def="native FAD isoalloxazine centroid"),
    "OG0012280_AF-D7FSN7": dict(
        atoms=og12280, cofactor=og12280_lig, substrate=[],
        centre=np.load(BASE / "validation/structure/results/OG0012280_Fe_position.npy"),
        centre_def="transferred Fe position (validation superposition)",
        alt_centre=centroid([a for a in og12280_lig if a["res"] == "AKG"]),
        alt_def="transferred AKG (2OG) centroid"),
    "ANS_1GP6_chainA_native": dict(
        atoms=ans, cofactor=[a for a in ans if a["res"] == "FE2"],
        substrate=[a for a in ans if a["res"] == "DH2"],
        centre=centroid([a for a in ans if a["res"] == "FE2"]),
        centre_def="native FE2 position (PDB 1GP6 chain A)",
        alt_centre=None, alt_def=""),
}


def occupancy_atoms(spec, occupancy):
    prot_prior = [a for a in spec["atoms"] if a["rec"] == "ATOM"]
    prot = [a for a in spec["atoms"] if a["rec"] == "ATOM" or a["res"] == "MSE"]
    if occupancy == "protein_only_prior":
        return prot_prior
    if occupancy == "protein_only":
        return prot
    if occupancy == "protein_cofactor":
        return prot + spec["cofactor"]
    if occupancy == "protein_cofactor_substrate":
        return prot + spec["cofactor"] + spec["substrate"]
    raise ValueError(occupancy)


def surf_grid(atoms, centre, half=22.0, spacing=0.8):
    """surf = min_i (|grid - atom_i| - vdW_i); same as pockets3.surf_grid."""
    X = xyz(atoms)
    rad = np.array([VDW.get(a["elem"], 1.70) for a in atoms])
    lo = centre - half
    axes = [np.arange(lo[i], lo[i] + 2 * half, spacing) for i in range(3)]
    shape = tuple(len(a) for a in axes)
    G = np.array(np.meshgrid(*axes, indexing="ij")).reshape(3, -1).T
    tree = cKDTree(X)
    d, idx = tree.query(G, k=6, workers=-1)
    surf = (d - rad[idx]).min(1).reshape(shape)
    dist = np.sqrt(((G - centre) ** 2).sum(1)).reshape(shape)
    return dict(lo=lo, spacing=spacing, surf=surf, dist=dist, shape=shape)


def void_volumes(grid, probe, radii=(8, 10, 12, 15)):
    out = {}
    for R in radii:
        sel = (grid["dist"] <= R) & (grid["surf"] > probe)
        out[R] = round(float(sel.sum() * grid["spacing"] ** 3), 1)
    return out


def connected_component(grid, probe, R, centre):
    """Void component (6-connectivity) seeded at the void point nearest centre."""
    mask = (grid["dist"] <= R) & (grid["surf"] > probe)
    lab, _ = ndimage.label(mask)  # default structure = 6-connectivity (rank-1)
    # grid coordinates of centre
    ci = np.round((centre - grid["lo"]) / grid["spacing"]).astype(int)
    # search expanding neighbourhood for a labelled (void) point nearest centre
    idx = np.argwhere(mask)
    if len(idx) == 0:
        return dict(component_vol=0.0, seed_dist_A="", touches_sphere_boundary="")
    pts = grid["lo"] + idx * grid["spacing"]
    d = np.sqrt(((pts - centre) ** 2).sum(1))
    seed = idx[np.argmin(d)]
    comp = lab == lab[tuple(seed)]
    vol = float(comp.sum() * grid["spacing"] ** 3)
    # touches boundary: component point with dist > R - spacing
    touches = bool((grid["dist"][comp] > R - grid["spacing"]).any())
    return dict(component_vol=round(vol, 1), seed_dist_A=round(float(d.min()), 2),
                touches_sphere_boundary=touches)


def ray_blocked(atoms, centre, R=10.0, n=642):
    i = np.arange(n)
    phi = np.arccos(1 - 2 * (i + 0.5) / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    dirs = np.array([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi),
                     np.cos(phi)]).T
    tree = cKDTree(xyz(atoms))
    hit = np.zeros(n, bool)
    for s in np.arange(2, R + 0.1, 1.0):
        d, _ = tree.query(centre + dirs * s, k=1, workers=-1)
        hit |= d < 1.9
    return round(float(hit.mean()), 3)


def lining(spec, centre, R=10.0):
    prot = occupancy_atoms(spec, "protein_only")
    lin = sorted(set((a["seq"], a["res"]) for a in prot
                     if np.linalg.norm(np.array([a["x"], a["y"], a["z"]]) - centre) <= R))
    hydro = sum(1 for _, r in lin if AA3.get(r) in HYDRO)
    return len(lin), round(hydro / max(len(lin), 1), 3), ";".join(f"{r}{s}" for s, r in lin)


rows = []
for name, spec in STRUCTS.items():
    centre = spec["centre"]
    n_lin, hydro_frac, lin_res = lining(spec, centre)
    rb = ray_blocked(occupancy_atoms(spec, "protein_only"), centre)
    print(name, "centre", np.round(centre, 2), spec["centre_def"],
          "| cofactor atoms", len(spec["cofactor"]),
          "substrate atoms", len(spec["substrate"]),
          "| MSE atoms", sum(1 for a in spec["atoms"] if a["res"] == "MSE"),
          "| lining", n_lin, "hydro", hydro_frac, "ray_blocked10", rb, flush=True)
    for occupancy in ["protein_only_prior", "protein_only",
                      "protein_cofactor", "protein_cofactor_substrate"]:
        atoms = occupancy_atoms(spec, occupancy)
        grid = surf_grid(atoms, centre, spacing=0.8)
        vols = void_volumes(grid, probe=1.4)
        comp10 = connected_component(grid, 1.4, 10, centre)
        comp12 = connected_component(grid, 1.4, 12, centre)
        rows.append(dict(structure=name, centre_def=spec["centre_def"],
                         occupancy=occupancy, spacing_A=0.8, probe_A=1.4,
                         void_R8_A3=vols[8], void_R10_A3=vols[10],
                         void_R12_A3=vols[12], void_R15_A3=vols[15],
                         component_R10_A3=comp10["component_vol"],
                         component_R10_seed_dist_A=comp10["seed_dist_A"],
                         component_R10_touches_boundary=comp10["touches_sphere_boundary"],
                         component_R12_A3=comp12["component_vol"],
                         component_R12_touches_boundary=comp12["touches_sphere_boundary"],
                         ray_blocked_frac_10A=rb, lining_R10_n=n_lin,
                         lining_R10_hydro_frac=hydro_frac,
                         lining_R10_residues=lin_res))
        print(" ", occupancy, vols, "comp10", comp10, "comp12", comp12["component_vol"], flush=True)
    # probe sensitivity (R=10/12)
    for occupancy in ["protein_only", "protein_cofactor"]:
        grid = surf_grid(occupancy_atoms(spec, occupancy), centre, spacing=0.8)
        for probe in [0.0, 1.0, 2.0, 2.5]:
            vols = void_volumes(grid, probe=probe, radii=(10, 12))
            comp10 = connected_component(grid, probe, 10, centre)
            rows.append(dict(structure=name, centre_def=spec["centre_def"],
                             occupancy=occupancy, spacing_A=0.8, probe_A=probe,
                             void_R8_A3="", void_R10_A3=vols[10],
                             void_R12_A3=vols[12], void_R15_A3="",
                             component_R10_A3=comp10["component_vol"],
                             component_R10_seed_dist_A=comp10["seed_dist_A"],
                             component_R10_touches_boundary=comp10["touches_sphere_boundary"],
                             component_R12_A3="", component_R12_touches_boundary="",
                             ray_blocked_frac_10A="", lining_R10_n="",
                             lining_R10_hydro_frac="", lining_R10_residues=""))
    # grid-spacing sensitivity (probe 1.4)
    for occupancy in ["protein_only", "protein_cofactor"]:
        for spacing in [0.5, 1.0]:
            grid = surf_grid(occupancy_atoms(spec, occupancy), centre, spacing=spacing)
            vols = void_volumes(grid, probe=1.4, radii=(10, 12))
            comp10 = connected_component(grid, 1.4, 10, centre)
            rows.append(dict(structure=name, centre_def=spec["centre_def"],
                             occupancy=occupancy, spacing_A=spacing, probe_A=1.4,
                             void_R8_A3="", void_R10_A3=vols[10],
                             void_R12_A3=vols[12], void_R15_A3="",
                             component_R10_A3=comp10["component_vol"],
                             component_R10_seed_dist_A=comp10["seed_dist_A"],
                             component_R10_touches_boundary=comp10["touches_sphere_boundary"],
                             component_R12_A3="", component_R12_touches_boundary="",
                             ray_blocked_frac_10A="", lining_R10_n="",
                             lining_R10_hydro_frac="", lining_R10_residues=""))
    # alternative centre (primary settings)
    if spec["alt_centre"] is not None:
        for occupancy in ["protein_only", "protein_cofactor"]:
            grid = surf_grid(occupancy_atoms(spec, occupancy), spec["alt_centre"], spacing=0.8)
            vols = void_volumes(grid, probe=1.4)
            comp10 = connected_component(grid, 1.4, 10, spec["alt_centre"])
            rows.append(dict(structure=name, centre_def="ALT: " + spec["alt_def"],
                             occupancy=occupancy, spacing_A=0.8, probe_A=1.4,
                             void_R8_A3=vols[8], void_R10_A3=vols[10],
                             void_R12_A3=vols[12], void_R15_A3=vols[15],
                             component_R10_A3=comp10["component_vol"],
                             component_R10_seed_dist_A=comp10["seed_dist_A"],
                             component_R10_touches_boundary=comp10["touches_sphere_boundary"],
                             component_R12_A3="", component_R12_touches_boundary="",
                             ray_blocked_frac_10A="", lining_R10_n="",
                             lining_R10_hydro_frac="", lining_R10_residues=""))
            print("  ALT centre", occupancy, vols, flush=True)

with open(OUT / "results/pocket_unified.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote pocket_unified.csv", len(rows), "rows", flush=True)

# ---------------- neoxanthin size (same grid machinery) ----------------
coords, elems = [], []
for line in open(BASE / "validation/structure/results/neoxanthin_3d.sdf"):
    p = line.split()
    if len(p) >= 4 and p[3] in ("C", "O", "H"):
        try:
            coords.append([float(p[0]), float(p[1]), float(p[2])])
            elems.append(p[3])
        except ValueError:
            pass
coords = np.array(coords)
heavy = coords[[e != "H" for e in elems]]
cen = heavy.mean(0)
ev = np.linalg.eigvalsh((heavy - cen).T @ (heavy - cen) / len(heavy))[::-1]
pair = np.sqrt(((heavy[:, None, :] - heavy[None, :, :]) ** 2).sum(-1))
neo_rows = []
for incl_h in [True, False]:
    sel = [i for i, e in enumerate(elems) if incl_h or e != "H"]
    fake = [dict(rec="ATOM", name="X", res="LIG", chain="A", seq=1,
                 x=coords[i][0], y=coords[i][1], z=coords[i][2], elem=elems[i])
            for i in sel]
    for spacing in [0.5, 0.8]:
        grid = surf_grid(fake, cen, half=20.0, spacing=spacing)
        vol = float((grid["surf"] <= 0).sum() * spacing ** 3)
        # solvent-excluded-like volume with 1.4 A probe shell is NOT a molecular
        # volume; recorded only to show definition dependence
        vol_probe = float((grid["surf"] <= 1.4).sum() * spacing ** 3)
        neo_rows.append(dict(molecule="neoxanthin_PubChem_CID5282217",
                             include_H=incl_h, spacing_A=spacing,
                             vdw_union_vol_A3=round(vol, 1),
                             vol_within_1p4A_of_surface_A3=round(vol_probe, 1),
                             n_heavy_atoms=len(heavy), n_atoms_total=len(elems),
                             max_pairwise_heavy_A=round(float(pair.max()), 2),
                             pca_extent_4sd_A=";".join(f"{v:.1f}" for v in 4 * np.sqrt(ev)),
                             bbox_heavy_A=";".join(f"{v:.1f}" for v in (heavy.max(0) - heavy.min(0)))))
        print(neo_rows[-1], flush=True)
with open(OUT / "results/neoxanthin_size.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(neo_rows[0]))
    w.writeheader()
    w.writerows(neo_rows)
print("DONE")
