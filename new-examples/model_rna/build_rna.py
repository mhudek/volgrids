"""Build an ideal A-form RNA duplex from PyMOL's fnab single strands (3DNA A-form fragments).

PyMOL's fnab builds RNA only as single strands ("Double helix RNA building is not currently
supported"). Its strands follow the 3DNA fibre convention: helix axis on z, constant screw step,
and strand I residue 1 identical to the DSSR fibre output. In that convention strand II is
strand-I geometry shifted by (N-1) screw steps and rotated 180 deg about the x axis (the dyad).
The checks at the end verify the result (pairing distances, clashes, rise, names).

Requires PyMOL (open-source) and SciPy; nothing is installed by this script.
"""
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from pymol import cmd

# ----------------------------------------------------------------------------- settings
SEQ_A = "GCAUCGAUGCUAGCAUCGAUGCUA"           # strand A, 5'->3'
PATH_OUT = "aform24_rna.pdb"
FORM = "A"
BACKBONE = ["P", "O1P", "O2P", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"]
RENAME = {"O1P": "OP1", "O2P": "OP2"}        # names used by default.chem
CLASH_MIN = 2.5                               # Angstrom, flag inter-strand heavy-atom contacts below this
WC_PAIRS = {("G", "C"): [("N1", "N3"), ("N2", "O2"), ("O6", "N4")],
            ("C", "G"): [("N3", "N1"), ("O2", "N2"), ("N4", "O6")],
            ("A", "U"): [("N1", "N3"), ("N6", "O4")],
            ("U", "A"): [("N3", "N1"), ("O4", "N6")]}
COMPLEMENT = {"A": "U", "U": "A", "G": "C", "C": "G"}

# ----------------------------------------------------------------------------- build
N = len(SEQ_A)
SEQ_B = "".join(COMPLEMENT[b] for b in reversed(SEQ_A))   # strand B, 5'->3'

def backbone_coords(obj, resi_list):
    out = []
    for r in resi_list:
        for name in BACKBONE:
            xyz = cmd.get_coords(f"{obj} and resi {r} and name {name}")
            if xyz is None or len(xyz) != 1:
                raise RuntimeError(f"missing {name} in {obj} resi {r}")
            out.append(xyz[0])
    return np.array(out)

# screw transform that moves residue q to residue q-(N-1), from a long reference strand
cmd.fnab("A" * (2 * N - 1), name="ref", mode="RNA", form=FORM, dbl_helix=0)
src = backbone_coords("ref", range(N, 2 * N))      # residues N..2N-1
dst = backbone_coords("ref", range(1, N + 1))      # residues 1..N
rot, _ = Rotation.align_vectors(dst - dst.mean(0), src - src.mean(0))
fit_rmsd = np.sqrt(np.mean(np.sum((rot.apply(src - src.mean(0)) + dst.mean(0) - dst) ** 2, axis=1)))

cmd.fnab(SEQ_A, name="strandA", mode="RNA", form=FORM, dbl_helix=0)
cmd.fnab(SEQ_B, name="strandB", mode="RNA", form=FORM, dbl_helix=0)

xyz_b = cmd.get_coords("strandB")
xyz_b = rot.apply(xyz_b - src.mean(0)) + dst.mean(0)     # shift by -(N-1) screw steps
xyz_b = xyz_b * np.array([1.0, -1.0, -1.0])              # 180 deg about x (dyad)
cmd.load_coords(xyz_b, "strandB")

cmd.alter("strandA", "chain='A'; segi=''; type='ATOM'")
cmd.alter("strandB", "chain='B'; segi=''; type='ATOM'")
for old, new in RENAME.items():
    cmd.alter(f"name {old}", f"name='{new}'")
cmd.create("duplex", "strandA or strandB")
cmd.save(PATH_OUT, "duplex")

# ----------------------------------------------------------------------------- checks
def atom_xyz(chain, resi, name):
    xyz = cmd.get_coords(f"duplex and chain {chain} and resi {resi} and name {name}")
    return None if xyz is None else xyz[0]

print(f"screw fit RMSD (should be ~0): {fit_rmsd:.4f} A")
print(f"strand A: {SEQ_A}\nstrand B: {SEQ_B}")

pair_d = []
for k in range(1, N + 1):
    j = N + 1 - k
    ba, bb = SEQ_A[k - 1], SEQ_B[j - 1]
    for na, nb in WC_PAIRS[(ba, bb)]:
        pair_d.append(np.linalg.norm(atom_xyz("A", k, na) - atom_xyz("B", j, nb)))
pair_d = np.array(pair_d)
print(f"WC H-bond distances: min {pair_d.min():.2f}, mean {pair_d.mean():.2f}, max {pair_d.max():.2f} A (n={len(pair_d)})")

xa = cmd.get_coords("duplex and chain A")
xb = cmd.get_coords("duplex and chain B")
d_min, _ = cKDTree(xa).query(xb)
n_close = int(np.sum(d_min < CLASH_MIN))
print(f"closest inter-strand heavy-atom distance {d_min.min():.2f} A; contacts < {CLASH_MIN} A: {n_close}")

p_a = cmd.get_coords("duplex and chain A and name P")
print(f"P rise along z (strand A): {np.round(np.diff(p_a[:, 2])[:4], 3)}")
atoms = cmd.get_model("duplex").atom
n_o2prime = sum(a.name == "O2'" for a in atoms)
n_op = sum(a.name in ("OP1", "OP2") for a in atoms)
print(f"O2' atoms: {n_o2prime}  (expect {2 * N})")
print(f"OP1/OP2 atoms: {n_op}  (expect {4 * N})")
print(f"residue names: {sorted(set(a.resn for a in atoms))}")
for chain, resi in (("B", 1), ("B", N)):
    print(f"P of {chain}{resi}: {np.round(atom_xyz(chain, resi, 'P'), 3)}")
print(f"written: {PATH_OUT}")
