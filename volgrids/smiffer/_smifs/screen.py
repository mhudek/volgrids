import numpy as np

import volgrids as vg
import volgrids.smiffer as smf
import volgrids._vendors.molsimple as ms

# //////////////////////////////////////////////////////////////////////////////
class SmifScreen(smf.Smif):
    """
    Electrostatics of the charged structure screened by the diffuse ion cloud (electric double layer),
    as a signed sum of Gaussians centred on the charges (in kT/e):

        screen(x) = sum_a q_a * A * exp(-|x - x_a|^2 / (2 sigma^2)),    sigma = lambda_D / sqrt(2)

    - q_a: the chemtable charges ([CATIONIC] atoms count as positive, [ANIONIC] atoms as negative). These include
      the λ-weighted RNA partial-charge sites and the protein chain-end charges, as for pos/neg.
    - lambda_D: Debye length of a 1:1 electrolyte (PARAM_SCREEN_IONIC_STRENGTH, PARAM_SCREEN_TEMPERATURE, with
      PARAM_SCREEN_EPS_SOLVENT as a uniform dielectric). Each Gaussian falls to 1/e at sqrt(2) sigma = lambda_D,
      the same distance at which the Debye-Hückel screening factor exp(-r / lambda_D) falls to 1/e.
    - A: chosen so that one unit charge equals the point-charge Debye-Hückel potential l_B exp(-r / lambda_D) / r
      at r = _MATCH_DIST (l_B: Bjerrum length in the uniform dielectric).
    This is a Gaussian approximation of the Debye-Hückel potential, not a solution of an electrostatics equation:
    for one charge it equals Debye-Hückel at _MATCH_DIST (3.5 Å), is larger from there to 12.9 Å, and has almost no
    tail beyond ~2 lambda_D.

    The sum is evaluated exactly over all charges and all grid points (no cut-off). The Gaussian is separable,
    so the sum is a matrix product, done in blocks of the grid along y. The field is smooth in space and in the
    atom coordinates. All the structure's charged atoms are sources (not only those inside the pocket sphere).
    Requires PARAM_SCREEN_IONIC_STRENGTH > 0 (without salt the Gaussian width would be infinite).
    """
    _MATCH_DIST = 3.5 # Å, one unit charge equals the point-charge Debye-Hückel value at this distance
    _BLOCK_Y = 32     # grid planes along y per matrix product (memory: n_charges x _BLOCK_Y x nz values)

    # --------------------------------------------------------------------------
    def get_atom_charge(self, atom: ms.Particle) -> float | None:
        pos = self.mm.get_charge_pos(atom)
        if pos: return pos
        neg = self.mm.get_charge_neg(atom)
        if neg: return -neg
        return None


    # --------------------------------------------------------------------------
    def get_charges(self) -> tuple[np.ndarray, np.ndarray]:
        """Returns `(positions (n,3), charges (n,))` of all the charged atoms of the structure."""
        positions, charges = [], []
        for atom in self.mm.atoms_filter_trim:
            charge = self.get_atom_charge(atom)
            if not charge: continue
            positions.append(atom.get_position_numpy())
            charges.append(charge)
        return np.array(positions, dtype = float).reshape(-1, 3), np.array(charges, dtype = float)


    # --------------------------------------------------------------------------
    @classmethod
    def get_gaussian_params(cls, params: "vg.ParamsScreenedCoulomb") -> tuple[float, float]:
        """Returns `(sigma, A)`: width (Å) and amplitude (kT/e per unit charge) of the Gaussian."""
        lambda_debye = params.get_debye_length()
        if not np.isfinite(lambda_debye): raise ValueError(
            "SMIF screen needs PARAM_SCREEN_IONIC_STRENGTH > 0 (the Gaussian width is the Debye length / sqrt(2))."
        )
        sigma = lambda_debye / np.sqrt(2)
        bjerrum = params.get_bjerrum_length()
        r0 = cls._MATCH_DIST
        amplitude = bjerrum * np.exp(-r0 / lambda_debye) / r0 * np.exp(r0**2 / (2 * sigma**2))
        return sigma, amplitude


    # --------------------------------------------------------------------------
    def populate_grid(self, grid: vg.Grid) -> None:
        grid.reset()
        positions, charges = self.get_charges()
        if len(charges) == 0: return
        sigma, amplitude = self.get_gaussian_params(smf.PARAMS_SCREEN)

        ### one 1D Gaussian per charge and axis, evaluated at the grid coordinates of that axis
        box = grid.box
        axes = [box.min_coords[i] + box.deltas[i] * np.arange(box.resolution[i]) for i in range(3)]
        gx, gy, gz = (
            np.exp(-(axes[i][None, :] - positions[:, i:i+1])**2 / (2 * sigma**2)).astype(grid.arr.dtype)
            for i in range(3)
        )
        gx *= (amplitude * charges)[:, None].astype(grid.arr.dtype)

        ### sum over charges: arr[i, j, k] = sum_a gx[a, i] * gy[a, j] * gz[a, k], one matrix product per y-block
        nx, ny, nz = grid.arr.shape
        for j0 in range(0, ny, self._BLOCK_Y):
            j1 = min(j0 + self._BLOCK_Y, ny)
            yz = (gy[:, j0:j1, None] * gz[:, None, :]).reshape(len(charges), -1)
            grid.arr[:, j0:j1, :] = (gx.T @ yz).reshape(nx, j1 - j0, nz)
        grid.dirty = True


# //////////////////////////////////////////////////////////////////////////////
