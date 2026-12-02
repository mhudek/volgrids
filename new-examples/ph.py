import numpy as np, MDAnalysis as mda
u = mda.Universe("1GID/1GID.pdb")
ops = u.select_atoms("resname A C G U and name OP1 OP2 OP3")
for mg in u.select_atoms("resname MG"):
    d = np.linalg.norm(ops.positions - mg.position, axis=1)
    groups = sorted({f"{a.resname}{a.resid}" for a in ops[d < 4.5]}, key=lambda s: int(s[1:]))
    print(mg.chainID, mg.resid, len(groups), groups)
