import numpy as np

import volgrids as vg
import volgrids.smiffer as smf

# //////////////////////////////////////////////////////////////////////////////
class Trimmer:
    def __init__(self, mm: "smf.MoleculeManager"):
        self.mm: "smf.MoleculeManager" = mm
        self.cavfinder: smf.CavityFinder = smf.CavityFinder()

        self._mask_common: vg.Grid = None
        self._mask_specific: vg.Grid = None
        self._current_key: str = ""
        self._soft_occupancies: dict[str, vg.Grid] = {} # smooth occupancy multipliers M, by key (see `trim_soft`)
        self._distances = {
            "small": vg.CFG.trim_occ_dist_short,
            "mid"  : vg.CFG.trim_occ_dist_mid,
            "large": vg.CFG.trim_occ_dist_long,
        }


    # --------------------------------------------------------------------------
    def trim(self, grid: "vg.Grid", key: str):
        """Removes grid points wherever the mask (for the given `key`) is `True`."""

        if self._should_run_mask_common(): # will only run in the first call to `trim`
            self._run_common()

        if self._should_run_mask_specific(key): # can run in multiple calls to `trim`
            self._run_specific(dist = self._distances[key])

        if self._should_run_cavities(): # will only run in the first call to `trim`
            self._run_cavities()

        mask = self._get_mask_merged()
        if mask is None: return

        grid.arr[mask.arr] = 0
        self.cavfinder.apply_cavities_weighting(grid)


    # --------------------------------------------------------------------------
    def trim_soft(self, grid: "vg.Grid", key: str):
        """
        Same as `trim`, but the occupancy trimming is smooth: `grid` is multiplied by
            M(x) = prod_a S((|x - x_a| - (radius - width)) / width),    S(t) = t^3 (6 t^2 - 15 t + 10), t clipped to [0, 1]
        over the trimming atoms, with `radius` the occupancy distance of `key` and `width` = TRIM_OCC_SOFT_WIDTH.
        M is exactly 0 within (radius - width) of any atom and exactly 1 at least `radius` away from all atoms,
        so every value kept by the hard trimming (at the exact atom positions) is unchanged. M is C2 in x and
        in the atom coordinates (exact positions, no voxel snapping).
        Only used by pos/neg/screen/screen_dh; the other channels keep the hard trimming of `trim`.
        The hard masks that are not occupancy (pocket sphere, faraway, rnds, cavities) and the cavity weighting
        are applied exactly as in `trim`. TRIM_OCC_SOFT_WIDTH = 0 falls back to `trim`.
        """
        width = vg.CFG.trim_occ_soft_width
        if width == 0: return self.trim(grid, key)

        ### same bookkeeping as `trim` (hard occupancy mask, cavities), so the other channels are unaffected
        if self._should_run_mask_common():
            self._run_common()

        if self._should_run_mask_specific(key):
            self._run_specific(dist = self._distances[key])

        if self._should_run_cavities():
            self._run_cavities()

        if vg.CFG.trim_occupancy:
            grid.arr *= self._get_soft_occupancy(key, width).arr

        if self._mask_common is not None:
            grid.arr[self._mask_common.arr] = 0

        grid.dirty = True
        self.cavfinder.apply_cavities_weighting(grid)


    # --------------------------------------------------------------------------
    def get_mask(self) -> vg.Grid|None:
        """Returns the merged mask (if any) from the trimming operations."""
        return self._get_mask_merged()


    # --------------------------------------------------------------------------
    def run_for_saving(self, key: str) -> None:
        """
        Trimming operations could be skipped if the only intention is to save the trimming/cavities grid.
        These method ensures that the necessary trimming operations are performed in this case.
        """
        if self._should_run_mask_specific(key): self._run_specific(dist = self._distances[key])
        if self._should_run_cavities(): self._run_cavities()


    # --------------------------------------------------------------------------
    @classmethod
    def should_do_trim_small(cls) -> bool:
        return any((vg.CFG.smif_hphil, vg.CFG.smif_pos, vg.CFG.smif_neg))


    # --------------------------------------------------------------------------
    @classmethod
    def should_do_trim_mid(cls) -> bool:
        return any((
            vg.CFG.smif_stk, vg.CFG.smif_hba, vg.CFG.smif_hbd, vg.CFG.smif_hphob,
            vg.CFG.trim_save, cls.should_do_cavities()
        ))


    # --------------------------------------------------------------------------
    @classmethod
    def should_do_trim_large(cls) -> bool:
        return any((vg.CFG.smif_apbs, vg.CFG.smif_screen, vg.CFG.smif_screen_dh))


    # --------------------------------------------------------------------------
    @staticmethod
    def should_do_cavities() -> bool:
        return any((
            vg.CFG.trim_cavities, vg.CFG.cav_save,
            vg.CFG.cav_weight != 0.0
        )) and vg.CFG.trim_occupancy


    # --------------------------------------------------------------------------
    def _should_run_mask_common(self) -> bool:
        return self.mm.do_use_sphere and self._mask_common is None


    # --------------------------------------------------------------------------
    def _should_run_mask_specific(self, key: str) -> bool:
        if key == self._current_key: return False
        self._current_key = key
        return vg.CFG.trim_occupancy


    # --------------------------------------------------------------------------
    def _should_run_cavities(self) -> bool:
        return self.should_do_cavities() and not self.cavfinder.has_data()


    # --------------------------------------------------------------------------
    def _get_mask_merged(self) -> vg.Grid|None:
        if (self._mask_common is None) and (self._mask_specific is None): return
        if self._mask_specific is None: return self._mask_common
        if self._mask_common is None: return self._mask_specific

        self._mask_specific.arr |= self._mask_common.arr
        return self._mask_specific


    # --------------------------------------------------------------------------
    def _run_common(self):
        self._mask_common = vg.Grid(self.mm.box, dtype = bool)
        if vg.CFG.trim_faraway: self._trim_faraway()
        if vg.CFG.trim_sphere: self._trim_sphere()
        if vg.CFG.trim_rnds: self._trim_rnds()


    # --------------------------------------------------------------------------
    def _run_specific(self, dist: float):
        if self._mask_specific is None:
            self._mask_specific = vg.Grid(self.mm.box, dtype = bool)
        else:
            self._mask_specific.reset()

        self._trim_occupancies(dist)


    # --------------------------------------------------------------------------
    def _run_cavities(self):
        """must be called immediately after `_trim_occupancies`, before any other trimming operations"""

        self.cavfinder.populate_cavities_grid(self._mask_specific)

        if not vg.CFG.trim_cavities: return

        if self._mask_common is None:
            self._mask_common = vg.Grid(self.mm.box, dtype = bool)

        self._mask_common.arr |= (self.cavfinder.grid.arr < vg.CFG.cav_threshold)


    # --------------------------------------------------------------------------
    def _trim_occupancies(self, radius: float):
        kernel = vg.KernelSphere(radius, self.mm.get_deltas(), bool)
        for a in self.mm.atoms_filter_trim:
            kernel.stamp(self._mask_specific, a.get_position_numpy())


    # --------------------------------------------------------------------------
    def _get_soft_occupancy(self, key: str, width: float) -> vg.Grid:
        """Smooth occupancy multiplier M for `key` (see `trim_soft`), computed once per Trimmer (i.e. per frame)."""
        if key in self._soft_occupancies: return self._soft_occupancies[key]

        radius = self._distances[key]
        if not (0 < width <= radius): raise ValueError(
            f"TRIM_OCC_SOFT_WIDTH must lie in [0, {radius}] (the occupancy distance for '{key}'), got {width}."
        )

        soft = vg.Grid(self.mm.box)
        soft.arr[:] = 1
        r_start = radius - width
        for a in self.mm.atoms_filter_trim:
            pos = a.get_position_numpy()
            block = vg.Math.get_local_block(self.mm.box, pos, pos, radius)
            if block is None: continue
            slices, axes = block
            t = np.clip((vg.Math.get_block_dists(axes, pos) - r_start) / width, 0, 1)
            soft.arr[slices] *= t * t * t * (t * (6 * t - 15) + 10)

        self._soft_occupancies[key] = soft
        return soft


    # --------------------------------------------------------------------------
    def _trim_sphere(self):
        coords = vg.Grid.init_coords_grid(self.mm.box).arr
        shifted_coords = coords - self.mm.get_cog()
        dist_from_cog = vg.Math.get_norm(shifted_coords)
        self._mask_common.arr[dist_from_cog > self.mm.get_radius()] = True


    # --------------------------------------------------------------------------
    def _trim_rnds(self):
        """
        Perform a random search to remove isolated regions.
        Can be problematic (e.g. slow, aggressive trimming); use with caution.
        """
        visited = np.zeros(self.mm.get_resolution(), dtype = bool)

        directions = np.array([[i,j,k] for i in range(-1,2) for j in range(-1,2) for k in range(-1,2) if i&j&k])

        xres, yres, zres = self.mm.get_resolution()
        xcog, ycog, zcog = np.floor(self.mm.get_resolution() / 2).astype(int)
        cog_cube = set((x,y,z)
            for x in range(xcog - vg.CFG.trim_rnds_cube_radius, xcog + vg.CFG.trim_rnds_cube_radius + 1)
            for y in range(ycog - vg.CFG.trim_rnds_cube_radius, ycog + vg.CFG.trim_rnds_cube_radius + 1)
            for z in range(zcog - vg.CFG.trim_rnds_cube_radius, zcog + vg.CFG.trim_rnds_cube_radius + 1)
        )
        queue = cog_cube.copy()

        search_dist = np.full(self.mm.get_resolution(), np.inf)
        for point in cog_cube: search_dist[point] = 0

        while queue:
            ### "random search" because popping from a set can be unpredictable
            i,j,k = node = queue.pop()
            visited[node] = True

            for dx,dy,dz in directions:
                ni = i + dx
                if not (0 <= ni < xres): continue

                nj = j + dy
                if not (0 <= nj < yres): continue

                nk = k + dz
                if not (0 <= nk < zres): continue

                neigh = ni,nj,nk
                search_dist[neigh] = min(search_dist[node] + 1, search_dist[neigh])
                if search_dist[neigh] > vg.CFG.trim_rnds_max_dist: continue
                if visited[neigh]: continue
                if self._mask_common.arr[neigh]: continue

                queue.add(neigh)

        self._mask_common.arr[np.logical_not(visited)] = True


    # --------------------------------------------------------------------------
    def _trim_faraway(self):
        grid = self._mask_common.copy()
        kernel = vg.KernelSphere(vg.CFG.trim_faraway_dist, self.mm.get_deltas(), bool)
        for a in self.mm.atoms_filter_trim:
            kernel.stamp(grid, a.get_position_numpy())
        self._mask_common.arr[~grid.arr] = True


# //////////////////////////////////////////////////////////////////////////////
