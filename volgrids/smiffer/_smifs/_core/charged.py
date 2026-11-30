from abc import ABC, abstractmethod

import numpy as np
from scipy.special import expit

import volgrids as vg
import volgrids._vendors.molsimple as ms

from .smif import Smif

# //////////////////////////////////////////////////////////////////////////////
class SmifCharged(Smif, ABC):
    """
    Base class for the formal-charge SMIFs (cationic/anionic).

    1. Every charged atom listed in the chemtable stamps a univariate (distance-only) gaussian shell,
       weighted by the fraction of formal charge assigned to it. The sum `s(x)` is a charge-weighted
       count of the charged groups converging at `x`.
    2. `s(x)` is turned into a Langmuir occupancy (see `apply_occupancy`), so that only the points
       where several charged groups converge ("hotspots") get high values.
    """
    # --------------------------------------------------------------------------
    @abstractmethod
    def get_atom_weight(self, atom: ms.Particle) -> float | None:
        raise NotImplementedError()


    # --------------------------------------------------------------------------
    @abstractmethod
    def get_params(self) -> tuple[float, float, "vg.ParamsGaussianUnivariate"]:
        """Return `(dist_mu, dist_sigma, params)` for this SMIF's kernel."""
        raise NotImplementedError()


    # --------------------------------------------------------------------------
    @abstractmethod
    def get_shell2_params(self) -> tuple[float, float, float]:
        """Return `(dist2_mu, dist2_sigma, weight)` of the second (water-mediated contact) shell."""
        raise NotImplementedError()


    # --------------------------------------------------------------------------
    @abstractmethod
    def get_occupancy_params(self) -> tuple[float, float]:
        """Return `(n0, w)` for this SMIF's Langmuir occupancy."""
        raise NotImplementedError()


    # --------------------------------------------------------------------------
    def iter_particles(self):
        for atom in self.mm.get_atoms_insphere():
            weight = self.get_atom_weight(atom)
            if not weight: continue # skip unknown/uncharged atoms
            yield atom, weight


    # --------------------------------------------------------------------------
    def populate_grid(self, grid: vg.Grid) -> None:
        grid.reset()
        kernel = self.get_kernel()
        for atom, weight in self.iter_particles():
            kernel.stamp(grid, atom.get_position_numpy(), multiply_by = weight)

        n0, w = self.get_occupancy_params()
        self.apply_occupancy(grid, n0, w)


    # --------------------------------------------------------------------------
    def get_kernel(self) -> vg.KernelGaussianUnivariateDist:
        """
        Radial weight of a single charged site:
            g(r) = exp(-(r - mu)^2 / 2 sigma^2)                                  (direct contact)
                 + weight * exp(-(r - mu2)^2 / 2 sigma2^2)                       (water-mediated contact,
                                                                                  only with SMIF_CHARGED_TWO_SHELLS)
        The kernel extends to `MISC_KERNEL_GAUSSIAN_SIGMAS` sigmas beyond the outermost shell.
        """
        n_sigmas = vg.CFG.misc_kernel_gaussian_sigmas
        mu, sigma, params = self.get_params()
        radius = mu + n_sigmas * sigma

        two_shells = vg.CFG.smif_charged_two_shells
        if two_shells:
            mu2, sigma2, weight2 = self.get_shell2_params()
            radius = max(radius, mu2 + n_sigmas * sigma2)

        kernel = vg.KernelGaussianUnivariateDist(radius, self.mm.get_deltas(), vg.FLOAT_DTYPE, params)
        if two_shells:
            kernel.arr = kernel.arr + weight2 * vg.Math.univariate_gaussian(kernel.dists, mu2, sigma2)
        return kernel


    # --------------------------------------------------------------------------
    @staticmethod
    def apply_occupancy(grid: vg.Grid, n0: float, w: float) -> None:
        """
        Replaces the shell sum `s` stored in `grid` by its Langmuir occupancy, rescaled to be 0 at `s = 0`:
            C(s) = 1 / (1 + exp(-(s - n0) / w))
            grid = (C(s) - C(0)) / (1 - C(0))
        With a binding energy `dG = dG0 - eps * s` for a counter-ion at x, the Langmuir occupancy of the site
        is exactly C(s), with `w = kT / eps` and `n0 = (dG0 - mu) / eps` (mu: chemical potential of the bulk ions).
        C is smooth (C-infinity) in s; the result lies in [0, 1] for s >= 0.
        """
        if w <= 0: raise ValueError(f"The Langmuir occupancy softness must be positive, got w = {w}.")
        ### C(0) computed with the same dtype and operations as the grid, so that s = 0 maps exactly to 0
        c0 = expit((np.zeros(1, dtype = grid.arr.dtype) - n0) / w)[0]
        grid.arr[:] = (expit((grid.arr - n0) / w) - c0) / (1 - c0)
        grid.dirty = True


# //////////////////////////////////////////////////////////////////////////////
