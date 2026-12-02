"""Prototype test: does counting phosphate GROUPS instead of OXYGENS separate Mg sites from the helix background?

term 1 now (atom level):   s_atom(x)  = sum_sites w_i g(|x - x_i|)                    (OP1/OP2 weight 0.5 each)
variant (group level):     s_group(x) = sum_phosphates [1 - prod_{O in OP1,OP2,OP3} (1 - g(|x - x_O|))]
                                        + sum_partial_sites w_i g(|x - x_i|)
In s_group a phosphate counts at most 1 whether one or both of its oxygens are at contact distance
(smooth OR, C-infinity, bounded), so s_group ~ number of phosphates in contact with x.

Both are computed on accessible points (>= TRIM from every RNA heavy atom), independently of volgrids,
with the same shell (MU, SIG, CUT) and the lambda-corrected partial-charge weights of default.chem.
Reports: background (central part of the ideal duplex) and, for every Mg in the holo structure, the
maximum of each variant on accessible points within R_SEARCH of the ion, plus nP: the number of distinct
phosphates with an oxygen within R_COUNT of the ion (kernel-free).
With USE_SHELL2 the radial weight is g1 + A2*g2 (capped at 1 inside the OR).
Requires numpy, scipy, MDAnalysis. Nothing is installed by this script.
"""
import sys
sys.dont_write_bytecode = True

# ----------------------------------------------------------------------------- settings
PATH_DUPLEX = "model_rna/aform24_rna.pdb"
DUPLEX_CENTRAL = "(chainID A and resid 5:20) or (chainID B and resid 5:20)"
PATH_HOLO = "1GID/1GID.pdb"                       # RNA + Mg (waters/ligands are ignored)GID/
MG_SELECTION = "resname MG"
RNA_RESNAMES = ["A", "C", "G", "U", "RA", "RC", "RG", "RU"]

MU, SIG = 3.0, 0.3                           # shell 1 (direct contact), as in neg_background.ini
USE_SHELL2 = True                            # add the water-mediated shell (SMIF_CHARGED_TWO_SHELLS)
MU2, SIG2, A2 = 4.5, 0.5, 0.2                # shell 2 (PARAM_NEG_DIST2_MU / _SIGMA / _WEIGHT)
CUT = max(MU + 4 * SIG, MU2 + 4 * SIG2) if USE_SHELL2 else MU + 4 * SIG   # spherical cut-off
TRIM = 2.5                                   # TRIM_OCC_DIST_SHORT
DELTA = 0.25                                 # sampling spacing (A)
R_SEARCH = 3.5                               # search radius around each Mg for its best accessible point
R_COUNT = 4.5                                # kernel-free check: phosphates with an OP within this distance of the ion
INNER_SPHERE_MAX = 2.4                       # Mg..O/N below this -> inner sphere
PHOSPHATE_O = ["OP1", "OP2", "OP3"]
W_PHOSPHATE_O = 0.5                          # atom-level weight of OP1/OP2/OP3
W_PARTIAL = {"O2'": 0.12,
             ("A", "N1"): 0.15, ("A", "N3"): 0.14, ("A", "N7"): 0.12,
             ("C", "O2"): 0.12, ("C", "N3"): 0.15,
             ("G", "N3"): 0.12, ("G", "N7"): 0.11, ("G", "O6"): 0.11,
             ("U", "O2"): 0.11, ("U", "O4"): 0.11}

# ----------------------------------------------------------------------------- imports
import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
import MDAnalysis as mda

# ----------------------------------------------------------------------------- fields
def shell(r):
    g = np.exp(-(r - MU) ** 2 / (2 * SIG ** 2))
    if USE_SHELL2:
        g = g + A2 * np.exp(-(r - MU2) ** 2 / (2 * SIG2 ** 2))
    return g

def shell_or(r):
    """per-oxygen weight inside the smooth OR; must not exceed 1"""
    return np.minimum(shell(r), 1.0)

def build_sites(rna):
    """Phosphate oxygens (with their group id) and partial-charge sites (with weights)."""
    ph_pos, ph_group, part_pos, part_w = [], [], [], []
    for gid, res in enumerate(rna.residues):
        resn = res.resname[-1]                  # RA -> A
        for a in res.atoms:
            if a.name in PHOSPHATE_O:
                ph_pos.append(a.position); ph_group.append(gid)
            w = W_PARTIAL.get(a.name, W_PARTIAL.get((resn, a.name)))
            if w: part_pos.append(a.position); part_w.append(w)
    return np.array(ph_pos), np.array(ph_group), np.array(part_pos), np.array(part_w), len(rna.residues)

def fields(points, sites):
    ph_pos, ph_group, part_pos, part_w, n_groups = sites
    tree = cKDTree(points)
    s_atom = np.zeros(len(points)); s_part = np.zeros(len(points))
    rows, cols, vals = [], [], []
    for pos, gid in zip(ph_pos, ph_group):
        idx = np.array(tree.query_ball_point(pos, CUT), dtype=int)
        if not len(idx): continue
        r = np.linalg.norm(points[idx] - pos, axis=1)
        np.add.at(s_atom, idx, W_PHOSPHATE_O * shell(r))
        rows.append(idx); cols.append(np.full(len(idx), gid)); vals.append(np.log1p(-np.minimum(shell_or(r), 1 - 1e-12)))
    for pos, w in zip(part_pos, part_w):
        idx = np.array(tree.query_ball_point(pos, CUT), dtype=int)
        if not len(idx): continue
        np.add.at(s_part, idx, w * shell(np.linalg.norm(points[idx] - pos, axis=1)))
    s_group = s_part.copy()
    if rows:
        m = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(len(points), n_groups)).tocsr()   # duplicates (both O of a group) are summed
        m.data = 1.0 - np.exp(m.data)           # per (point, phosphate): 1 - prod(1 - g)
        s_group += np.asarray(m.sum(axis=1)).ravel()
    return s_atom + s_part, s_group

def accessible_grid(lo, hi, heavy_pos):
    axes = [np.arange(lo[k], hi[k] + 1e-9, DELTA) for k in range(3)]
    pts = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    d, _ = cKDTree(heavy_pos).query(pts)
    return pts[d >= TRIM]

# ----------------------------------------------------------------------------- background: ideal duplex
print(f"shell 1: {MU}/{SIG} A" + (f"; shell 2: {MU2}/{SIG2} A, weight {A2}" if USE_SHELL2 else "; shell 2 off") + f"; cut-off {CUT:.1f} A")
dup = mda.Universe(PATH_DUPLEX)
dup_rna = dup.select_atoms("not name H*")
pts = accessible_grid(dup_rna.positions.min(0) - CUT, dup_rna.positions.max(0) + CUT, dup_rna.positions)
_, owner = cKDTree(dup_rna.positions).query(pts)
central = np.isin(dup_rna.indices[owner], dup.select_atoms(DUPLEX_CENTRAL).indices)
bg_atom, bg_group = fields(pts[central], build_sites(dup_rna))
nonzero = bg_atom > 0                        # same set for both variants (s_group > 0 iff s_atom > 0)
bg_atom, bg_group = bg_atom[nonzero], bg_group[nonzero]
print(f"background (ideal duplex, central 16 bp, {nonzero.sum()} accessible points with s > 0)")
for name, v in (("s_atom", bg_atom), ("s_group", bg_group)):
    print(f"    {name:8s} q99 {np.quantile(v, 0.99):.3f}   q99.9 {np.quantile(v, 0.999):.3f}   max {v.max():.3f}")

# ----------------------------------------------------------------------------- Mg sites in the holo structure
holo = mda.Universe(PATH_HOLO)
rna = holo.select_atoms("resname " + " ".join(RNA_RESNAMES) + " and not name H*")
mgs = holo.select_atoms(MG_SELECTION)
sites = build_sites(rna)
on_tree = cKDTree(rna.select_atoms("name O* N*").positions)
ops = rna.select_atoms("name " + " ".join(PHOSPHATE_O))
print(f"\n{PATH_HOLO}: {len(rna.residues)} RNA residues, {len(mgs)} Mg")
print(f"{'Mg':>10s} {'d(O/N)':>7s} {'sphere':>6s} {'nP':>3s} {'max s_atom':>10s} {'max s_group':>11s}   (relative to background max)")
for mg in mgs:
    d_on, _ = on_tree.query(mg.position)
    n_p = len(ops[np.linalg.norm(ops.positions - mg.position, axis=1) < R_COUNT].residues)
    local = accessible_grid(mg.position - R_SEARCH, mg.position + R_SEARCH, rna.positions)
    local = local[np.linalg.norm(local - mg.position, axis=1) <= R_SEARCH]
    label = f"{mg.segid or mg.chainID}:{mg.resid}"
    if not len(local):
        print(f"{label:>10s} {d_on:7.2f} {'inner' if d_on < INNER_SPHERE_MAX else 'outer':>6s} {n_p:3d}   no accessible point within {R_SEARCH} A")
        continue
    sa, sg = fields(local, sites)
    print(f"{label:>10s} {d_on:7.2f} {'inner' if d_on < INNER_SPHERE_MAX else 'outer':>6s} {n_p:3d} "
          f"{sa.max():10.3f} {sg.max():11.3f}   ({sa.max() - bg_atom.max():+.2f}, {sg.max() - bg_group.max():+.2f})")
