import MDAnalysis as mda
u = mda.Universe("1GID/1GID.pdb")
for mg in u.select_atoms("resname MG"):
    near = u.select_atoms(f"resname A C G U and around 4.5 index {mg.index}")
    print(mg.chainID, mg.resid, sorted({f"{r.resname}{r.resid}" for r in near.residues}, key=lambda s: int(s[1:])))
