import numpy as np
from scipy.special import expit

import volgrids as vg
import volgrids.smiffer as smf

# //////////////////////////////////////////////////////////////////////////////
class MgSites:
    """
    Structural (inner-sphere, RNA-bound) Mg2+ ions, used by the pos/neg SMIFs.

    Every Mg ion `m` gets a smooth persistence weight in [0, 1]:
        w_m = 1 - prod_j (1 - S(d_mj)),    S(d) = 1 / (1 + exp(-(r_c - d) / width))
    where j runs over the RNA sites of the chemtable's [ANIONIC] section (phosphate O, O2', ring N, carbonyl O).
    `w_m` is ~1 if at least one RNA site is within inner-sphere distance (Mg-O = 2.07 A, Harding 2006)
    and ~0 for outer-sphere/diffuse ions (Mg...O >~ 4 A). r_c and width are heuristics
    (PARAM_MG_INNER_DIST, PARAM_MG_INNER_WIDTH).

    Everything is a smooth (C-infinity) function of the atom coordinates: no distance cutoffs are applied.
    Positions are read when the object is created, so it must be re-created at every trajectory frame.
    """
    # --------------------------------------------------------------------------
    def __init__(self, mm: "smf.MoleculeManager"):
        self.r_c   = vg.CFG.param_mg_inner_dist
        self.width = vg.CFG.param_mg_inner_width
        if self.width <= 0: raise ValueError(
            f"PARAM_MG_INNER_WIDTH must be positive, got {self.width}."
        )

        self.positions: np.ndarray = mm.atoms_mg.get_positions_numpy().reshape(-1, 3).astype(np.float64) # (n_mg, 3)
        self.weights:   np.ndarray = self._get_persistence_weights(mm) # (n_mg,)


    # --------------------------------------------------------------------------
    def __len__(self) -> int:
        return len(self.weights)


    # --------------------------------------------------------------------------
    def neutralisation_factors(self, positions: np.ndarray, beta: float) -> np.ndarray:
        """
        Multiplicative factor in [1 - beta, 1] for the weight of each anionic site at `positions` (n, 3):
            f_i = prod_m (1 - beta * w_m * S(d_im))
        A site coordinated (inner sphere) by a structural Mg gets f ~ 1 - beta; sites away from any Mg keep f ~ 1.
        """
        if not (0 <= beta <= 1): raise ValueError(
            f"PARAM_MG_NEUTRALISE must be in [0, 1], got {beta}."
        )
        positions = np.asarray(positions, dtype = np.float64).reshape(-1, 3)
        factors = np.ones(len(positions), dtype = np.float64)
        for pos_mg, w_mg in zip(self.positions, self.weights):
            dists = np.linalg.norm(positions - pos_mg, axis = 1)
            factors *= 1 - beta * w_mg * self.switch(dists)
        return factors


    # --------------------------------------------------------------------------
    def switch(self, dists: np.ndarray) -> np.ndarray:
        """Smooth inner-sphere switch S(d): ~1 below r_c, ~0 above it."""
        return expit((self.r_c - dists) / self.width)


    # --------------------------------------------------------------------------
    def _get_persistence_weights(self, mm: "smf.MoleculeManager") -> np.ndarray:
        if len(self.positions) == 0: return np.zeros(0, dtype = np.float64)

        ligands = np.array([
            atom.get_position_numpy() for atom in mm.atoms_filter_trim
            if smf.ResnameStandard.is_rna(atom.resname) and mm.chemtable.get_atom_neg(atom)
        ], dtype = np.float64).reshape(-1, 3)
        if len(ligands) == 0: return np.zeros(len(self.positions), dtype = np.float64)

        ### w = 1 - prod_j (1 - S_j), computed in log space for stability:
        ### log(1 - S_j) = log(expit(-z_j)) = -logaddexp(0, z_j), with z_j = (r_c - d_j) / width
        weights = np.empty(len(self.positions), dtype = np.float64)
        for i, pos_mg in enumerate(self.positions):
            dists = np.linalg.norm(ligands - pos_mg, axis = 1)
            log_prod = -np.logaddexp(0, (self.r_c - dists) / self.width).sum()
            weights[i] = -np.expm1(log_prod)
        return weights


# //////////////////////////////////////////////////////////////////////////////
