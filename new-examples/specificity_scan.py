"""Specificity check for group-level phosphate counting (s_group) on a whole structure.

Computes s_group (and s_atom for comparison) on a dense grid around the selected RNA chain, keeps accessible
points (>= TRIM from every RNA heavy atom), and groups the points with s_group > THRESHOLD into connected
clusters (26-connectivity). For each cluster: size, maximum, nearest cation and the phosphates in contact
with the maximum. A cluster is "explained" if one of its points lies within D_EXPLAINED of a cation.

Field definitions are the same as in group_vs_atom_counting.py:
    s_atom(x)  = sum_sites w_i g(|x - x_i|)                                   (OP1/OP2/OP3 weight 0.5 each)
    s_group(x) = sum_phosphates [1 - prod_O (1 - g(|x - x_O|))] + sum_partial w_i g(|x - x_i|)
Requires numpy, scipy, MDAnalysis. Nothing is installed by this script.
"""
import sys
sys.dont_write_bytecode = True

# ----------------------------------------------------------------------------- settings
PATH_HOLO = "1GID/1GID.pdb"
RNA_CHAINS = ["A"]                     # one copy: avoids crystal contacts between the two copies
RNA_RESNAMES = ["A", "C", "G", "U", "RA", "RC", "RG", "RU"]
CATION_SELECTION = "resname MG NCO"        # extend (e.g. "resname MG K NA") to count other ions as explanations
PATH_CLUSTERS_PDB = "1GID/1GID.sgroup_clusters.pdb"   # cluster points as pseudo-atoms (B-factor = s_group)

THRESHOLD = 2.2                        # ideal-duplex background max of s_group (2.108, shell 1, 0.25 A) + 0.1
EXTRA_THRESHOLDS = [2.5, 2.8]          # summary only
DELTA = 0.25                           # grid spacing (A); 0.5 is ~8x faster but under-samples narrow maxima
D_EXPLAINED = 3.5                      # cluster explained if any point is within this distance of a cation
R_CONTACT = 3.6                        # phosphates "in contact" with a point: an OP within this distance

MU, SIG = 3.0, 0.3                     # shell 1
USE_SHELL2 = False
MU2, SIG2, A2 = 4.5, 0.5, 0.2
CUT = max(MU + 4 * SIG, MU2 + 4 * SIG2) if USE_SHELL2 else MU + 4 * SIG
TRIM = 2.5
PHOSPHATE_O = ["OP1", "OP2", "OP3"]
W_PHOSPHATE_O = 0.5
W_PARTIAL = {"O2'": 0.12,
             ("A", "N1"): 0.15, ("A", "N3"): 0.14, ("A", "N7"): 0.12,
             ("C", "O2"): 0.12, ("C", "N3"): 0.15,
             ("G", "N3"): 0.12, ("G", "N7"): 0.11, ("G", "O6"): 0.11,
             ("U", "O2"): 0.11, ("U", "O4"): 0.11}

# ----------------------------------------------------------------------------- imports
from collections import Counter
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
import MDAnalysis as mda

# ----------------------------------------------------------------------------- helpers
def shell(r):
    g = np.exp(-(r - MU) ** 2 / (2 * SIG ** 2))
    if USE_SHELL2:
        g = g + A2 * np.exp(-(r - MU2) ** 2 / (2 * SIG2 ** 2))
    return np.where(r <= CUT, g, 0.0)

def local_block(center_min, center_max, radius):
    """index slices and point coordinates of the grid block covering [min - radius, max + radius]"""
    lo = np.maximum(np.floor((center_min - radius - origin) / DELTA).astype(int), 0)
    hi = np.minimum(np.ceil((center_max + radius - origin) / DELTA).astype(int) + 1, shape)
    axes = [origin[k] + np.arange(lo[k], hi[k]) * DELTA for k in range(3)]
    xyz = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
    return tuple(slice(lo[k], hi[k]) for k in range(3)), xyz

# ----------------------------------------------------------------------------- structure
u = mda.Universe(PATH_HOLO)
het = Counter(r.resname for r in u.residues if r.resname not in RNA_RESNAMES)
print("non-RNA residues in file:", ", ".join(f"{k} {v}" for k, v in het.most_common()))
chain_sel = " or ".join(f"chainID {c}" for c in RNA_CHAINS)
rna = u.select_atoms(f"({chain_sel}) and resname {' '.join(RNA_RESNAMES)} and not name H*")
cations = u.select_atoms(f"({chain_sel}) and ({CATION_SELECTION})")
print(f"RNA chains {RNA_CHAINS}: {len(rna.residues)} residues, {len(rna)} heavy atoms; cations: {len(cations)}")

origin = rna.positions.min(0) - CUT - DELTA
shape = (np.ceil((rna.positions.max(0) + CUT + DELTA - origin) / DELTA).astype(int) + 1)
print(f"grid {tuple(int(x) for x in shape)} at {DELTA} A ({np.prod(shape) / 1e6:.1f} M points)")

# ----------------------------------------------------------------------------- fields (local stamping)
occupied = np.zeros(shape, dtype=bool)
for pos in rna.positions:
    sl, xyz = local_block(pos, pos, TRIM)
    occupied[sl] |= np.linalg.norm(xyz - pos, axis=-1) < TRIM

s_atom = np.zeros(shape, dtype=np.float32)
s_group = np.zeros(shape, dtype=np.float32)
for res in rna.residues:
    resn = res.resname[-1]
    ox = [a.position for a in res.atoms if a.name in PHOSPHATE_O]
    if ox:
        ox = np.array(ox)
        sl, xyz = local_block(ox.min(0), ox.max(0), CUT)
        prod = np.ones(xyz.shape[:3])
        for pos in ox:
            g = shell(np.linalg.norm(xyz - pos, axis=-1))
            s_atom[sl] += W_PHOSPHATE_O * g
            prod *= 1.0 - np.minimum(g, 1.0)
        s_group[sl] += 1.0 - prod
    for a in res.atoms:
        w = W_PARTIAL.get(a.name, W_PARTIAL.get((resn, a.name)))
        if not w: continue
        sl, xyz = local_block(a.position, a.position, CUT)
        g = w * shell(np.linalg.norm(xyz - a.position, axis=-1))
        s_atom[sl] += g; s_group[sl] += g

s_atom[occupied] = 0; s_group[occupied] = 0
nonzero = s_group > 0
print(f"accessible points with s > 0: {nonzero.sum()};  max s_atom {s_atom.max():.3f}, max s_group {s_group.max():.3f}")

# ----------------------------------------------------------------------------- clusters
ops = rna.select_atoms("name " + " ".join(PHOSPHATE_O))
op_tree = cKDTree(ops.positions)
cat_tree = cKDTree(cations.positions) if len(cations) else None

def clusters_at(thr):
    labels, n = ndimage.label(s_group > thr, structure=np.ones((3, 3, 3)))
    out = []
    for cid, sl in enumerate(ndimage.find_objects(labels), start=1):
        mask = labels[sl] == cid
        idx = np.argwhere(mask) + np.array([s.start for s in sl])
        xyz = origin + idx * DELTA
        vals = s_group[tuple(idx.T)]
        k = np.argmax(vals)
        d_cat, i_cat = (cat_tree.query(xyz) if cat_tree else (np.full(len(xyz), np.inf), np.zeros(len(xyz), int)))
        j = np.argmin(d_cat)
        near = {(ops[i].chainID, ops[i].resid, ops[i].resname) for i in op_tree.query_ball_point(xyz[k], R_CONTACT)}
        contact = [f"{ch}:{rn}{ri}" for ch, ri, rn in sorted(near)]
        out.append(dict(n=len(xyz), smax=vals[k], satom=s_atom[tuple(idx.T)].max(), at=xyz[k],
                        d_cat=d_cat[j], cat=(f"{cations[i_cat[j]].chainID}:{cations[i_cat[j]].resid}" if cat_tree else "-"),
                        contact=contact, xyz=xyz, vals=vals))
    return sorted(out, key=lambda c: -c["smax"])

clusters = clusters_at(THRESHOLD)
print(f"\nclusters with s_group > {THRESHOLD}: {len(clusters)}  "
      f"(explained: cation within {D_EXPLAINED} A of a cluster point)")
print(f"{'id':>3s} {'vol A3':>7s} {'max s_group':>11s} {'max s_atom':>10s} {'nearest cation':>15s} {'d':>5s} {'expl':>4s}  phosphates in contact with max")
for i, c in enumerate(clusters, start=1):
    expl = "yes" if c["d_cat"] <= D_EXPLAINED else "no"
    print(f"{i:3d} {c['n'] * DELTA ** 3:7.2f} {c['smax']:11.3f} {c['satom']:10.3f} {c['cat']:>15s} {c['d_cat']:5.2f} {expl:>4s}  {' '.join(c['contact'])}")

print("\nsummary by threshold:")
for thr in [THRESHOLD] + EXTRA_THRESHOLDS:
    cl = clusters if thr == THRESHOLD else clusters_at(thr)
    n_expl = sum(c["d_cat"] <= D_EXPLAINED for c in cl)
    print(f"    s_group > {thr}: {len(cl)} clusters, {n_expl} explained, {len(cl) - n_expl} unexplained")

if cat_tree:
    print(f"\ncations and the nearest cluster point (s_group > {THRESHOLD}):")
    all_xyz = np.concatenate([c["xyz"] for c in clusters]) if clusters else np.empty((0, 3))
    cl_tree = cKDTree(all_xyz) if len(all_xyz) else None
    for ion in cations:
        d = cl_tree.query(ion.position)[0] if cl_tree else np.inf
        print(f"    {ion.chainID}:{ion.resid:<5d} {d:6.2f} A")

with open(PATH_CLUSTERS_PDB, "w") as f:
    f.write(f"REMARK  s_group > {THRESHOLD} clusters; resSeq = cluster id (sorted by max); B-factor = s_group\n")
    n = 0
    for i, c in enumerate(clusters, start=1):
        for p, v in zip(c["xyz"], c["vals"]):
            n += 1
            f.write(f"HETATM{n % 100000:5d}  X   CLU X{i % 10000:4d}    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00{min(v, 99.99):6.2f}           X\n")
    f.write("END\n")
print(f"\nwritten: {PATH_CLUSTERS_PDB}")
