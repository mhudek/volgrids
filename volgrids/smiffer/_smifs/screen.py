import numpy as np
from scipy.ndimage import map_coordinates

import volgrids as vg
import volgrids.smiffer as smf
import volgrids._vendors.molsimple as ms

# //////////////////////////////////////////////////////////////////////////////
class SmifScreen(smf.Smif):
    """
    Long-range electrostatic potential (kT/e) from the formal charges of the chemtable
    ([CATIONIC] atoms count as positive, [ANIONIC] atoms as negative), using a screened Coulomb potential.
    Meant as a fast, dependency-free replacement for the APBS SMIF.

    The potential is NOT truncated. It is computed as the sum of:
    - a near part (r < PARAM_SCREEN_SPLIT_RADIUS), stamped exactly on the grid with a kernel;
    - a smooth far part, evaluated from every charge on a coarse grid and trilinearly interpolated.

    Since electrostatics are long-range, all the structure's atoms are considered as sources
    (not only those selected for the other SMIFs, nor only those inside the pocket sphere).
    """
    _FAR_SPACING = 1.0 # Å, spacing of the coarse grid for the far part of the potential

    # --------------------------------------------------------------------------
    def get_atom_charge(self, atom: ms.Particle) -> float | None:
        pos = self.mm.chemtable.get_atom_pos(atom)
        if pos: return pos
        neg = self.mm.chemtable.get_atom_neg(atom)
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
    def populate_grid(self, grid: vg.Grid) -> None:
        grid.reset()
        positions, charges = self.get_charges()
        if len(charges) == 0: return

        radius = vg.CFG.param_screen_split_radius
        kernel = vg.KernelScreenedCoulomb(radius, self.mm.get_deltas(), vg.FLOAT_DTYPE, smf.PARAMS_SCREEN)

        ##### NEAR PART (exact, stamped)
        for pos, charge in zip(positions, charges):
            kernel.stamp(grid, pos, multiply_by = charge)

        ##### FAR PART (smooth, coarse grid + interpolation)
        self._add_far_part(grid, positions, charges, kernel.lambda_debye, radius)


    # --------------------------------------------------------------------------
    def _add_far_part(self, grid: vg.Grid, positions, charges, lambda_debye: float, radius: float) -> None:
        box = grid.box
        h = self._FAR_SPACING

        ### coarse grid covering the fine grid, sharing its origin
        coarse_res = np.ceil((box.resolution - 1) * box.deltas / h).astype(int) + 2
        axes = [box.min_coords[i] + h * np.arange(coarse_res[i]) for i in range(3)]
        cx, cy, cz = np.meshgrid(*axes, indexing = "ij")

        coarse = np.zeros(coarse_res, dtype = np.float64)
        for (x, y, z), charge in zip(positions, charges):
            r = np.sqrt((cx - x)**2 + (cy - y)**2 + (cz - z)**2)
            coarse += charge * vg.KernelScreenedCoulomb.far_potential(r, smf.PARAMS_SCREEN, lambda_debye, radius)

        ### interpolate into the fine grid, one x-slab at a time (to keep memory low)
        fx, fy, fz = (np.arange(box.resolution[i]) * box.deltas[i] / h for i in range(3))
        sy, sz = np.meshgrid(fy, fz, indexing = "ij")
        for i, x in enumerate(fx):
            coords = np.stack((np.full_like(sy, x), sy, sz))
            grid.arr[i] += map_coordinates(coarse, coords, order = 1, mode = "nearest").astype(grid.arr.dtype)
        grid.dirty = True


# //////////////////////////////////////////////////////////////////////////////
