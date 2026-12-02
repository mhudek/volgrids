"""Evaluate volgrids `neg` grids at known cation sites, and list the clusters above the background.

For every grid in GRIDS (e.g. the new group-counting grid and, if available, an old atom-level grid):
  1. converts the stored values to the shell sum s (RAW: s itself; LANGMUIR: inverted with the n0/w the grid
     was computed with),
  2. per cation: the maximum s on the non-zero voxels within R_ION of the ion, its excess over the grid's s_bg,
     and the EXCESS output it would get, S((s - s_bg) / DELTA),
  3. clusters of voxels with s > s_bg (26-connectivity): size, maximum, nearest cation, contact phosphates.
Grids written with SMIF_CHARGED_OUTPUT = EXCESS cannot be analysed: the step hides every s <= s_bg.

Requires numpy, scipy, MDAnalysis and the volgrids checkout (grid reading). Nothing is installed by this script.
"""
import sys
sys.dont_write_bytecode = True

# ----------------------------------------------------------------------------- settings
PATH_VOLGRIDS_REPO = "."
PATH_HOLO = "new-examples/1GID/1GID.pdb"            # cation positions (and phosphate names for the contact list)
CHAINS = ["A"]                                      # cations and phosphates of these chains only
CATION_SELECTION = "resname MG NCO"

### (label, grid path, mode, n0, w, s_bg): mode "RAW" (grid holds s) or "LANGMUIR" (grid holds C; needs n0, w).
### s_bg = the background maximum of THAT variant on the ideal duplex (+ margin), used as its threshold.
GRIDS = [
    ("new: group counting", "new-examples/1GID/new_charged_raw/1gid_A_rna.neg.mrc", "RAW", None, None, 2.2),
    # ("old: atom counting", "new-examples/1GID/<old grid>.neg.mrc", "LANGMUIR", 1.5, 0.3, 1.6),  # background max 1.496 + 0.1
]
DELTA = 1.0                                         # PARAM_NEG_EXCESS_DELTA, for the EXCESS value printed per ion
R_ION = 3.5                                         # search radius around each ion / "explained" distance
R_CONTACT = 3.6                                     # phosphates in contact with a cluster maximum
N_CLUSTERS_SHOWN = 25

# ----------------------------------------------------------------------------- imports
sys.path.insert(0, PATH_VOLGRIDS_REPO)
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
from scipy.special import expit, logit
import MDAnalysis as mda
import volgrids as vg

# ----------------------------------------------------------------------------- helpers
def to_s(arr, mode, n0, w):
    if mode == "RAW":
        return arr
    if mode == "LANGMUIR":
        c0 = expit(-n0 / w)
        s = np.zeros_like(arr)
        nz = arr > 0
        s[nz] = n0 + w * logit(c0 + arr[nz] * (1 - c0))
        return s
    raise ValueError(f"mode must be RAW or LANGMUIR, got {mode}")

def excess_value(s, s_bg):
    t = np.clip((s - s_bg) / DELTA, 0, 1)
    return t * t * t * (t * (6 * t - 15) + 10)

def ion_max(s, origin, delta, pos):
    i0 = np.maximum(np.ceil((pos - R_ION - origin) / delta).astype(int), 0)
    i1 = np.minimum(np.floor((pos + R_ION - origin) / delta).astype(int) + 1, s.shape)
    if (i1 <= i0).any(): return 0.0
    sub = s[i0[0]:i1[0], i0[1]:i1[1], i0[2]:i1[2]]
    axes = [origin[k] + np.arange(i0[k], i1[k]) * delta[k] - pos[k] for k in range(3)]
    r2 = axes[0][:, None, None] ** 2 + axes[1][None, :, None] ** 2 + axes[2][None, None, :] ** 2
    vals = sub[(r2 <= R_ION ** 2) & (sub > 0)]
    return float(vals.max()) if vals.size else 0.0

# ----------------------------------------------------------------------------- structure
u = mda.Universe(PATH_HOLO)
chain_sel = " or ".join(f"chainID {c}" for c in CHAINS)
cations = u.select_atoms(f"({chain_sel}) and ({CATION_SELECTION})")
ions = list(cations.residues)
ops = u.select_atoms(f"({chain_sel}) and name OP1 OP2 OP3")
op_tree = cKDTree(ops.positions)
cat_tree = cKDTree(cations.positions)
print(f"{PATH_HOLO}: chains {CHAINS}, {len(ions)} cation residues ({CATION_SELECTION}), {len(ops.residues)} phosphates")

# ----------------------------------------------------------------------------- per grid
per_ion = {}
for label, path, mode, n0, w, s_bg in GRIDS:
    grid = vg.Grid.load(path)
    origin, delta = np.asarray(grid.box.min_coords, float), np.asarray(grid.box.deltas, float)
    s = to_s(np.asarray(grid.arr, dtype=np.float64), mode, n0, w)
    print(f"\n=== {label}: {path} ({mode}); s_bg = {s_bg}")
    print(f"    non-zero voxels {np.count_nonzero(s)}, max s {s.max():.3f}")

    per_ion[label] = []
    for res in ions:
        smax = max(ion_max(s, origin, delta, a.position) for a in res.atoms)
        per_ion[label].append((smax, smax - s_bg, float(excess_value(smax, s_bg))))

    labels, n = ndimage.label(s > s_bg, structure=np.ones((3, 3, 3)))
    clusters = []
    for cid, sl in enumerate(ndimage.find_objects(labels), start=1):
        idx = np.argwhere(labels[sl] == cid) + np.array([x.start for x in sl])
        xyz = origin + idx * delta
        vals = s[tuple(idx.T)]
        k = int(np.argmax(vals))
        d, i = cat_tree.query(xyz)
        j = int(np.argmin(d))
        contact = sorted({f"{ops[m].resname}{ops[m].resid}" for m in op_tree.query_ball_point(xyz[k], R_CONTACT)},
                         key=lambda x: int(x[1:]))
        ion = cations[i[j]]
        clusters.append((vals[k], len(xyz) * np.prod(delta), f"{ion.resname}{ion.chainID}:{ion.resid}", d[j], contact))
    clusters.sort(key=lambda c: -c[0])
    n_expl = sum(c[3] <= R_ION for c in clusters)
    print(f"    clusters with s > {s_bg}: {len(clusters)} ({n_expl} with a cation within {R_ION} A)")
    print(f"    {'max s':>6s} {'vol A3':>6s} {'nearest cation':>15s} {'d':>5s}  contact phosphates")
    for smax, vol, ion, d, contact in clusters[:N_CLUSTERS_SHOWN]:
        print(f"    {smax:6.3f} {vol:6.2f} {ion:>15s} {d:5.2f}  {' '.join(contact)}")

# ----------------------------------------------------------------------------- per-ion comparison
print(f"\nper cation: max s within {R_ION} A  /  excess over s_bg  /  EXCESS output (DELTA = {DELTA})")
print(f"{'cation':>12s}  " + "  ".join(f"{label[:24]:>24s}" for label, *_ in GRIDS))
for k, res in enumerate(ions):
    cells = [f"{smax:6.3f} {ex:+6.2f} {val:5.2f}" for smax, ex, val in (per_ion[label][k] for label, *_ in GRIDS)]
    print(f"{res.resname + ' ' + res.atoms[0].chainID + ':' + str(res.resid):>12s}  " + "  ".join(f"{c:>24s}" for c in cells))
