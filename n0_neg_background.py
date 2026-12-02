"""n0 for the `neg` channel from an ideal A-form RNA duplex background.

Reads the `neg` grid written by `volgrids smiffer` (values C = rescaled Langmuir occupancy of s) and the
duplex PDB. Keeps the non-zero voxels (s > 0 and not trimmed) whose nearest atom belongs to the central
base pairs, and applies the rule n0 = q(s) + N_W_RULE * w.

C is monotonic in s, so quantiles of s are obtained by inverting quantiles of C:
    s = n0_used + w_used * logit(c0 + C * (1 - c0)),  c0 = expit(-n0_used / w_used)
(inverse of `SmifCharged.apply_occupancy`). The inversion needs the n0/w the grid was computed with.

Requires numpy, scipy, MDAnalysis and the volgrids package (for reading the grid with its own conventions).
Nothing is installed by this script.
"""
import sys
sys.dont_write_bytecode = True     # no __pycache__ in the volgrids checkout

# ----------------------------------------------------------------------------- settings
PATH_VOLGRIDS_REPO = "."                                            # root of the volgrids checkout
PATH_GRID = "new-examples/model_rna/new_charged/aform24_rna.neg.mrc"
PATH_PDB  = "new-examples/model_rna/aform24_rna.pdb"
PATH_TOP_PDB = "new-examples/model_rna/aform24_rna.neg_top.pdb"     # voxels above the chosen quantile, as pseudo-atoms

N0_USED = 2.0       # PARAM_NEG_OCC_N0 used to compute the grid (neg_background.ini)
W_USED  = 0.3       # PARAM_NEG_OCC_W  used to compute the grid
W_RULE  = 0.3       # w that will be used with the new n0
N_W_RULE = 2.0      # n0 = q(s) + N_W_RULE * w  -> background at q gets C = expit(-N_W_RULE) ~ 0.12
QUANTILE = 0.99
REPORT_QUANTILES = [0.50, 0.90, 0.95, 0.99, 0.999, 1.0]
CENTRAL_SELECTION = "(chainID A and resid 5:20) or (chainID B and resid 5:20)"  # central 16 bp of 24 (A_k pairs B_25-k)

# ----------------------------------------------------------------------------- imports
sys.path.insert(0, PATH_VOLGRIDS_REPO)
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import expit, logit
import MDAnalysis as mda
import volgrids as vg

# ----------------------------------------------------------------------------- load
grid = vg.Grid.load(PATH_GRID)
arr = np.asarray(grid.arr, dtype=np.float64)                       # indexed [x, y, z]
u = mda.Universe(PATH_PDB)
heavy = u.select_atoms("not name H*")
central = set(u.select_atoms(CENTRAL_SELECTION).indices)
if not central:
    raise RuntimeError("central selection is empty; check chain/segid and resid numbering")

idx = np.argwhere(arr > 0)                                          # non-zero voxels: s > 0 and not trimmed
xyz = grid.box.min_coords + idx * grid.box.deltas                   # point i at min + i*delta (vg.Math.get_coords_array)
c_vals = arr[arr > 0]

dist, nearest = cKDTree(heavy.positions).query(xyz)
nearest_atoms = heavy.indices[nearest]
in_central = np.isin(nearest_atoms, list(central))

# ----------------------------------------------------------------------------- invert C -> s
c0 = expit(-N0_USED / W_USED)
def s_of_c(c):
    return N0_USED + W_USED * logit(c0 + np.asarray(c) * (1.0 - c0))

def report(label, cv):
    qs = np.quantile(cv, REPORT_QUANTILES)
    print(f"{label}: {len(cv)} non-zero voxels")
    for q, cq in zip(REPORT_QUANTILES, qs):
        print(f"    q{100 * q:g}: C = {cq:.4g}  ->  s = {s_of_c(cq):.4f}")

print(f"grid: {PATH_GRID}  (min {grid.box.min_coords}, res {grid.box.resolution}, deltas {grid.box.deltas})")
print(f"inversion with n0_used = {N0_USED}, w_used = {W_USED} (c0 = {c0:.4e})")
report("whole grid", c_vals)
report("central 16 bp", c_vals[in_central])

# ----------------------------------------------------------------------------- rule
c_central = c_vals[in_central]
s_q = s_of_c(np.quantile(c_central, QUANTILE))
n0_new = s_q + N_W_RULE * W_RULE
s_central = s_of_c(c_central)
c_new = expit((s_central - n0_new) / W_RULE)       # unrescaled; rescaling changes it by < c0_new
print(f"\nrule: n0 = q{100 * QUANTILE:g}(s) + {N_W_RULE} * {W_RULE} = {s_q:.4f} + {N_W_RULE * W_RULE:.2f} = {n0_new:.4f}")
for thr in (0.12, 0.25, 0.5):
    print(f"    central background voxels with C_new > {thr}: {np.mean(c_new > thr):.4%}")
print(f"    central background max: s = {s_central.max():.4f}, C_new = {c_new.max():.3f}")

# ----------------------------------------------------------------------------- where the tail sits
top = in_central.copy()
top[in_central] = s_central > s_q
counts = Counter(f"{heavy[n].resname}:{heavy[n].name}" for n in nearest[top])
print(f"\nnearest atom of the {top.sum()} central voxels above q{100 * QUANTILE:g}:")
for key, n in counts.most_common(12):
    print(f"    {key:10s} {n}")

with open(PATH_TOP_PDB, "w") as f:
    f.write(f"REMARK  neg voxels with s > q{100 * QUANTILE:g} = {s_q:.4f} (central 16 bp); B-factor = s\n")
    for i, (p, s) in enumerate(zip(xyz[top], s_of_c(c_vals[top])), start=1):
        f.write(f"HETATM{i % 100000:5d}  X   TOP X   1    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00{min(s, 99.99):6.2f}           X\n")
    f.write("END\n")
print(f"written: {PATH_TOP_PDB}")

