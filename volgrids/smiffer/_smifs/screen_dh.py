import numpy as np
import scipy.fft as sfft
from scipy.ndimage import map_coordinates

import volgrids as vg
import volgrids.smiffer as smf
import volgrids._vendors.molsimple as ms

# //////////////////////////////////////////////////////////////////////////////
class SmifScreenDH(smf.Smif):
    """
    Long-range electrostatic potential (kT/e) from the charges of the chemtable
    ([CATIONIC] atoms count as positive, [ANIONIC] atoms as negative), using a screened Coulomb potential
    (Debye-Hückel screening in the uniform dielectric PARAM_SCREEN_EPS_SOLVENT, see `KernelScreenedCoulomb`).
    Meant as a fast, dependency-free replacement for the APBS SMIF.
    Same near/far calculation as the `screen` SMIF until 2026-12-14, kept as the separate channel `screen_dh`
    next to the Gaussian-sum `screen` (SmifScreen). Since 2026-12-15 the dielectric is constant
    (it was the Mehler-Solmajer distance-dependent dielectric).

    The potential is NOT truncated. SMIF_SCREEN_DH_METHOD selects how the sum over charges is evaluated:

    SMOOTH (differentiable, C2 in the grid position and in the atom coordinates): smooth near/far split
        near = phi * (1 - S),   far = phi * S,   S(r) = smootherstep((r - (R - W)) / W),  R = 6 Å, W = 2 Å
    - near part: evaluated directly at the exact atom positions on the grid points within R of each charge;
    - far part: charges spread on a coarse grid (spacing H = 1 Å) with cubic B-splines, aperiodic FFT convolution
      with the far kernel (zero padding to at least twice the coarse grid, so the kernel is not truncated), divided
      by |b(k)|^2 to correct the spreading and the interpolation (as in smooth particle-mesh Ewald), then evaluated
      on the fine grid with the same cubic B-splines (separable).
    STAMPED (not differentiable): the scheme of the `screen` SMIF until 2026-12-14
    - a near part (r < PARAM_SCREEN_SPLIT_RADIUS), stamped on the grid with a kernel (atom snapped to the nearest voxel);
    - a far part `phi(max(r, PARAM_SCREEN_SPLIT_RADIUS))`, evaluated from every charge on a coarse grid and trilinearly interpolated.

    Distances below PARAM_SCREEN_DIST_MIN are clamped in both methods; this only affects points inside the
    trimmed region around the atoms.

    Since electrostatics are long-range, all the structure's atoms are considered as sources
    (not only those selected for the other SMIFs, nor only those inside the pocket sphere).
    """
    _FAR_SPACING = 1.0 # Å, STAMPED: spacing of the coarse grid for the far part of the potential

    ### SMOOTH method: fixed constants (user decision 2026-12-15: R 6 Å, W 2 Å, H 1 Å, constants in code)
    _SMOOTH_SPLIT_RADIUS = 6.0   # Å, R: the near part is zero from R on
    _SMOOTH_TAPER_WIDTH = 2.0    # Å, W: the near and far parts are blended over [R - W, R]
    _SMOOTH_COARSE_SPACING = 1.0 # Å, H: spacing of the coarse grid of the far part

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
    def populate_grid(self, grid: vg.Grid) -> None:
        grid.reset()
        positions, charges = self.get_charges()
        if len(charges) == 0: return

        method = str(vg.CFG.smif_screen_dh_method).upper()
        if method == "SMOOTH":
            self._populate_smooth(grid, positions, charges)
        elif method == "STAMPED":
            self._populate_stamped(grid, positions, charges)
        else:
            raise ValueError(f"Unknown SMIF_SCREEN_DH_METHOD '{vg.CFG.smif_screen_dh_method}'. Options: SMOOTH, STAMPED.")


    # --------------------------------------------------------------------------
    def _populate_stamped(self, grid: vg.Grid, positions: np.ndarray, charges: np.ndarray) -> None:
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


    # --------------------------------------------------------------------------
    def _populate_smooth(self, grid: vg.Grid, positions: np.ndarray, charges: np.ndarray) -> None:
        lambda_debye = vg.KernelScreenedCoulomb.get_debye_length(smf.PARAMS_SCREEN)
        self._add_smooth_near(grid, positions, charges, lambda_debye)
        self._add_smooth_far(grid, positions, charges, lambda_debye)
        grid.dirty = True


    # --------------------------------------------------------------------------
    @staticmethod
    def _potential(r: np.ndarray, lambda_debye: float) -> np.ndarray:
        """Debye-Hückel potential of a unit charge (kT/e), distances clamped at PARAM_SCREEN_DIST_MIN."""
        params = smf.PARAMS_SCREEN
        return vg.KernelScreenedCoulomb.potential(np.maximum(r, params.dist_min), params, lambda_debye)


    # --------------------------------------------------------------------------
    @staticmethod
    def _smootherstep(t: np.ndarray) -> np.ndarray:
        """Quintic smootherstep, t clipped to [0, 1]: 0 at t <= 0, 1 at t >= 1, C2."""
        t = np.clip(t, 0.0, 1.0)
        return t * t * t * (t * (6 * t - 15) + 10)


    # --------------------------------------------------------------------------
    @staticmethod
    def _bspline3(t: np.ndarray) -> np.ndarray:
        """Centred cubic B-spline (support [-2, 2], C2)."""
        u = np.abs(t)
        return np.where(u < 1, 2/3 - u**2 + u**3 / 2, np.where(u < 2, (2 - u)**3 / 6, 0.0))


    # --------------------------------------------------------------------------
    def _add_smooth_near(self, grid: vg.Grid, positions: np.ndarray, charges: np.ndarray, lambda_debye: float) -> None:
        """phi * (1 - S) at the exact atom positions, on the grid points within R of each charge."""
        R, W = self._SMOOTH_SPLIT_RADIUS, self._SMOOTH_TAPER_WIDTH
        for pos, charge in zip(positions, charges):
            block = vg.Math.get_local_block(grid.box, pos, pos, R)
            if block is None: continue
            slices, axes = block
            r = vg.Math.get_block_dists([a.astype(np.float32) for a in axes], pos.astype(np.float32)) # float32 for speed
            near = self._potential(r, lambda_debye)
            band = r > R - W
            near[band] *= 1 - self._smootherstep((r[band] - (R - W)) / W) # exactly 0 from R on
            grid.arr[slices] += (charge * near).astype(grid.arr.dtype)


    # --------------------------------------------------------------------------
    def _add_smooth_far(self, grid: vg.Grid, positions: np.ndarray, charges: np.ndarray, lambda_debye: float) -> None:
        """phi * S: cubic B-spline charge spreading on a coarse grid, FFT convolution, B-spline evaluation on the grid."""
        R, W, H = self._SMOOTH_SPLIT_RADIUS, self._SMOOTH_TAPER_WIDTH, self._SMOOTH_COARSE_SPACING
        box = grid.box

        ##### coarse grid covering the fine grid and every charge (charges may lie outside the fine grid,
        ##### e.g. pocket-sphere mode), with a 2-node margin for the B-spline support
        box_max = box.min_coords + (box.resolution - 1) * box.deltas
        origin_c = np.minimum(box.min_coords, positions.min(axis = 0)) - 2 * H
        n_c = np.ceil((np.maximum(box_max, positions.max(axis = 0)) - origin_c) / H).astype(int) + 3

        ##### 1) spread the charges with cubic B-splines (4 x 4 x 4 coarse nodes per charge)
        u = (positions - origin_c) / H
        base = np.floor(u).astype(int) - 1
        weights = [np.stack([self._bspline3(u[:, k] - (base[:, k] + i)) for i in range(4)], axis = 1) for k in range(3)]
        rho = np.zeros(n_c, dtype = np.float64)
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    np.add.at(
                        rho, (base[:, 0] + a, base[:, 1] + b, base[:, 2] + c),
                        charges * weights[0][:, a] * weights[1][:, b] * weights[2][:, c]
                    )

        ##### 2) aperiodic convolution with the far kernel (zero padding to >= 2x), corrected by 1/|b(k)|^2
        n_fft = [sfft.next_fast_len(2 * int(n), real = True) for n in n_c]
        disp = [np.where(np.arange(n) < n // 2, np.arange(n), np.arange(n) - n) * H for n in n_fft]
        r = np.sqrt(disp[0][:, None, None]**2 + disp[1][None, :, None]**2 + disp[2][None, None, :]**2)
        kernel = self._potential(r, lambda_debye) * self._smootherstep((r - (R - W)) / W) # exactly 0 below R - W
        bhat = [(4 + 2 * np.cos(2 * np.pi * np.arange(n) / n)) / 6 for n in n_fft] # DFT of the sampled cubic B-spline
        bhat[2] = bhat[2][: n_fft[2] // 2 + 1]
        bhat2 = (bhat[0][:, None, None] * bhat[1][None, :, None] * bhat[2][None, None, :])**2
        rho_pad = np.zeros(n_fft, dtype = np.float32)
        rho_pad[: n_c[0], : n_c[1], : n_c[2]] = rho
        spectrum = sfft.rfftn(rho_pad, workers = -1) * (sfft.rfftn(kernel.astype(np.float32), workers = -1) / bhat2.astype(np.float32))
        coefs = sfft.irfftn(spectrum, s = n_fft, workers = -1)[: n_c[0], : n_c[1], : n_c[2]].astype(np.float32)

        ##### 3) evaluate the B-spline on the fine grid, one axis at a time (separable)
        mats = []
        for k in range(3):
            t = (box.min_coords[k] + box.deltas[k] * np.arange(box.resolution[k]) - origin_c[k]) / H
            mats.append(self._bspline3(t[:, None] - np.arange(n_c[k])[None, :]).astype(np.float32))
        far = np.einsum("ia,abc->ibc", mats[0], coefs, optimize = True)
        far = np.einsum("jb,ibc->ijc", mats[1], far, optimize = True)
        far = np.einsum("kc,ijc->ijk", mats[2], far, optimize = True)
        grid.arr += far.astype(grid.arr.dtype)


# //////////////////////////////////////////////////////////////////////////////
