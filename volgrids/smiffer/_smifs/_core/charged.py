import warnings
from abc import ABC, abstractmethod
from collections import defaultdict

import numpy as np
from scipy.special import expit

import volgrids as vg
import volgrids.smiffer as smf
import volgrids._vendors.molsimple as ms

from .smif import Smif

# //////////////////////////////////////////////////////////////////////////////
class SmifCharged(Smif, ABC):
    """
    Base class for the formal-charge SMIFs (cationic/anionic).

    1. Shell sum `s(x)`, a charge-weighted count of the charged GROUPS converging at `x`:
           s(x) = sum_groups w_G [1 - prod_{a in G} prod_f (1 - f(|x - x_a|))]  +  sum_singles w_i sum_f f(|x - x_i|)
       - A group is the set of weighted atoms of one residue whose names belong to the same entry of
         `GROUP_ATOM_NAMES` (e.g. OP1/OP2/OP3 of a phosphate). Its weight `w_G` is the sum of the chemtable
         weights of its atoms (phosphate: 0.5 + 0.5 = 1). The smooth OR counts a group at most once, ~1 when
         any of its atoms is at contact distance, so one phosphate seen side-on (both oxygens at contact)
         no longer counts like two converging phosphates.
       - Weighted atoms outside any group (partial-charge sites) are summed individually, as before.
       - `f` are the radial factors (`radial_factors`): the direct-contact shell and, with
         SMIF_CHARGED_TWO_SHELLS, the water-mediated shell. Each lies in [0, 1], so the OR needs no clipping.
       The field is evaluated directly on the grid points at the exact atom positions (no kernel stamping):
       no voxel snapping (C-infinity in the atom coordinates inside the cut-off) and no half-voxel offset.
       The cut-off is spherical, `MISC_KERNEL_GAUSSIAN_SIGMAS` sigmas beyond the outermost shell.
    2. `s(x)` is mapped to the output field according to `SMIF_CHARGED_OUTPUT`:
       - EXCESS (default): smooth step on the excess over the background (`apply_excess_step`);
         exactly 0 for s <= s_bg. The background `s_bg` is chosen per structure (`select_excess_sbg`):
         nucleic-acid structures use the regular A-form helix value (a regular helix gives no field),
         all others (proteins, ligands) use the protein value (currently 0: no background removed).
         ASSUMPTION: a structure never contains both protein and nucleic acid (no RNA-protein complexes).
       - LANGMUIR: Langmuir occupancy (`apply_occupancy`); never exactly 0.
       - RAW: s itself (for background measurements and debugging).
    """
    ### atom names forming one formal-charge group within a residue (only atoms weighted in the chemtable count)
    GROUP_ATOM_NAMES: tuple[frozenset[str], ...] = (
        frozenset({"OP1", "OP2", "OP3"}),  # phosphate
        frozenset({"OD1", "OD2"}),         # Asp carboxylate
        frozenset({"OE1", "OE2"}),         # Glu carboxylate
        frozenset({"O", "OXT", "OT1", "OT2", "OC1", "OC2"}), # C-terminal carboxylate (PDB/AMBER, CHARMM, GROMACS names; weighted only at chain termini)
        frozenset({"NE", "NH1", "NH2"}),   # Arg guanidinium
    )

    # --------------------------------------------------------------------------
    @abstractmethod
    def get_atom_weight(self, atom: ms.Particle) -> float | None:
        raise NotImplementedError()


    # --------------------------------------------------------------------------
    @abstractmethod
    def get_params(self) -> tuple[float, float, "vg.ParamsGaussianUnivariate"]:
        """Return `(dist_mu, dist_sigma, params)` for this SMIF's direct-contact shell."""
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
    @abstractmethod
    def get_excess_params(self) -> tuple[float, float, float]:
        """Return `(s_bg_nucleic, s_bg_prot, delta)` for this SMIF's excess step."""
        raise NotImplementedError()


    # --------------------------------------------------------------------------
    def iter_particles(self):
        for atom in self.mm.get_atoms_insphere():
            weight = self.get_atom_weight(atom)
            if not weight: continue # skip unknown/uncharged atoms
            yield atom, weight


    # --------------------------------------------------------------------------
    def collect_sites(self) -> tuple[list[tuple[np.ndarray, float]], list[tuple[np.ndarray, float]]]:
        """
        Split the weighted atoms into groups and single sites.
        Returns `(groups, singles)`: groups as `(positions (n, 3), w_G)`, singles as `(position (3,), w)`.
        """
        group_of_name = {name: i for i, names in enumerate(self.GROUP_ATOM_NAMES) for name in names}
        members = defaultdict(list) # (chain, resid, inscode, resname, group index) -> [(position, weight)]
        singles = []
        for atom, weight in self.iter_particles():
            pos = atom.get_position_numpy()
            igroup = group_of_name.get(atom.name)
            if igroup is None:
                singles.append((pos, weight))
                continue
            members[(atom.chainid, atom.resid, atom.inscode, atom.resname, igroup)].append((pos, weight))

        groups = [
            (np.array([pos for pos, _ in group]), sum(w for _, w in group))
            for group in members.values()
        ]
        return groups, singles


    # --------------------------------------------------------------------------
    def populate_grid(self, grid: vg.Grid) -> None:
        grid.reset()
        radius = self.get_cutoff_radius()
        groups, singles = self.collect_sites()

        for positions, weight in groups:
            block = vg.Math.get_local_block(grid.box, positions.min(axis = 0), positions.max(axis = 0), radius)
            if block is None: continue
            slices, axes = block
            prod = np.ones(tuple(len(a) for a in axes))
            for pos in positions:
                for factor in self.radial_factors(vg.Math.get_block_dists(axes, pos), radius):
                    prod *= 1.0 - factor
            grid.arr[slices] += weight * (1.0 - prod)

        for pos, weight in singles:
            block = vg.Math.get_local_block(grid.box, pos, pos, radius)
            if block is None: continue
            slices, axes = block
            grid.arr[slices] += weight * sum(self.radial_factors(vg.Math.get_block_dists(axes, pos), radius))

        grid.dirty = True
        self.apply_output(grid)


    # --------------------------------------------------------------------------
    def apply_output(self, grid: vg.Grid) -> None:
        """Map the shell sum `s` stored in `grid` to the output field, according to `SMIF_CHARGED_OUTPUT`."""
        mode = str(vg.CFG.smif_charged_output).upper()
        if mode == "EXCESS":
            s_bg_nucleic, s_bg_prot, delta = self.get_excess_params()
            self.apply_excess_step(grid, self.select_excess_sbg(s_bg_nucleic, s_bg_prot), delta)
        elif mode == "LANGMUIR":
            n0, w = self.get_occupancy_params()
            self.apply_occupancy(grid, n0, w)
        elif mode != "RAW":
            raise ValueError(f"Unknown SMIF_CHARGED_OUTPUT '{vg.CFG.smif_charged_output}'. Options: EXCESS, LANGMUIR, RAW.")


    # --------------------------------------------------------------------------
    def select_excess_sbg(self, s_bg_nucleic: float, s_bg_prot: float) -> float:
        """
        One background per structure. ASSUMPTION: a structure never contains both protein and nucleic acid.
        - any nucleic-acid residue among the SMIF atoms -> `s_bg_nucleic` (ideal A-form helix background)
        - otherwise (proteins, ligands)                 -> `s_bg_prot`
        If both protein and nucleic acid are present the assumption is violated: a warning is issued and the
        nucleic-acid value is used for the whole structure (protein hotspots below it are hidden).
        """
        resnames = set(self.mm.get_atoms_insphere().get_resnames())
        has_nucleic = any(smf.ResnameStandard.is_nucleic(r) for r in resnames)
        has_prot    = any(smf.ResnameStandard.is_prot(r)    for r in resnames)
        if has_nucleic and has_prot: warnings.warn(
            "\n\n... pos/neg EXCESS output assumes a structure is either protein or nucleic acid, but both were found. "
            f"Using the nucleic-acid background s_bg = {s_bg_nucleic} for the whole structure."
        )
        return s_bg_nucleic if has_nucleic else s_bg_prot


    # --------------------------------------------------------------------------
    def get_cutoff_radius(self) -> float:
        """Spherical cut-off: `MISC_KERNEL_GAUSSIAN_SIGMAS` sigmas beyond the outermost shell."""
        n_sigmas = vg.CFG.misc_kernel_gaussian_sigmas
        mu, sigma, _ = self.get_params()
        radius = mu + n_sigmas * sigma
        if vg.CFG.smif_charged_two_shells:
            mu2, sigma2, _ = self.get_shell2_params()
            radius = max(radius, mu2 + n_sigmas * sigma2)
        return radius


    # --------------------------------------------------------------------------
    def radial_factors(self, dists: np.ndarray, radius: float) -> list[np.ndarray]:
        """
        Radial weights of a single charged site, each in [0, 1] and zero beyond `radius`:
            f1(r) = exp(-(r - mu)^2 / 2 sigma^2)                    (direct contact)
            f2(r) = weight * exp(-(r - mu2)^2 / 2 sigma2^2)         (water-mediated contact, only with SMIF_CHARGED_TWO_SHELLS)
        Single sites use f1 + f2; groups combine (1 - f1)(1 - f2) per atom inside the OR.
        """
        inside = dists <= radius
        mu, sigma, _ = self.get_params()
        factors = [np.where(inside, vg.Math.univariate_gaussian(dists, mu, sigma), 0.0)]
        if vg.CFG.smif_charged_two_shells:
            mu2, sigma2, weight2 = self.get_shell2_params()
            if not 0 <= weight2 <= 1: raise ValueError(
                f"The second-shell weight must lie in [0, 1] (it is a factor inside the group OR), got {weight2}."
            )
            factors.append(np.where(inside, weight2 * vg.Math.univariate_gaussian(dists, mu2, sigma2), 0.0))
        return factors


    # --------------------------------------------------------------------------
    @staticmethod
    def apply_excess_step(grid: vg.Grid, s_bg: float, delta: float) -> None:
        """
        Replaces the shell sum `s` stored in `grid` by a smooth step on its excess over the background:
            t    = clip((s - s_bg) / delta, 0, 1)
            grid = t^3 (6 t^2 - 15 t + 10)                     (quintic smootherstep)
        Exactly 0 for s <= s_bg and exactly 1 for s >= s_bg + delta. S'(t) and S''(t) vanish at t = 0 and
        t = 1, so the clip-then-step composition is C2 in s; d grid / d s = 30 t^2 (1 - t)^2 / delta.
        `s_bg`: maximum of s on an ideal A-form duplex (regular-helix background) plus a margin.
        """
        if delta <= 0: raise ValueError(f"The excess-step width must be positive, got delta = {delta}.")
        t = np.clip((grid.arr - s_bg) / delta, 0, 1)
        grid.arr[:] = t * t * t * (t * (6 * t - 15) + 10)
        grid.dirty = True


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