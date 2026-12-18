import numpy as np

import volgrids as vg

# //////////////////////////////////////////////////////////////////////////////
class KernelScreenedCoulomb(vg.Kernel):
    """
    Electrostatic potential (in kT/e, same units as APBS) of a unit point charge in a constant (uniform) dielectric
    `eps_solvent`, with Debye-Hückel exponential decay `exp(-r/λ_D)` (λ_D derived from the ionic strength):
    phi(r) = l_B,vacuum * exp(-r/λ_D) / (eps_solvent * r).
    The dielectric is constant since 2026-12-15; before, it was the sigmoidal distance-dependent one of
    Mehler & Solmajer (1991), see `dielectric`, which is no longer used.

    The kernel only holds the NEAR part of the potential: `phi(r) - phi(radius)` for `r < radius`, 0 beyond.
    The remaining FAR part, `phi(max(r, radius))`, varies slowly (continuous, with a kink at `radius`) and is meant to be evaluated separately on a
    coarse grid (see `far_potential`), so that near + far gives the full, untruncated potential.
    Distances below `dist_min` are clamped to avoid the 1/r singularity.
    """
    ### Mehler-Solmajer sigmoidal dielectric constants
    _MS_A = -8.5525
    _MS_K = 7.7839
    _MS_LAMBDA = 0.003627

    ### physical constants (SI)
    _E_CHARGE = 1.602176634e-19 # C
    _K_BOLTZ  = 1.380649e-23    # J/K
    _EPS_0    = 8.8541878128e-12 # F/m
    _N_AVOG   = 6.02214076e23   # 1/mol
    _M_TO_A   = 1e10

    def __init__(self,
        radius, deltas, dtype, params: "vg.ParamsScreenedCoulomb",
        kop: vg.KOperation = vg.KOperation.ADD
    ):
        super().__init__(radius, deltas, dtype, kop)
        self.params = params
        self.lambda_debye = self.get_debye_length(params)

        dists = np.maximum(self.dists, params.dist_min)
        phi = self.potential(dists, params, self.lambda_debye)
        phi -= self.potential(np.float64(radius), params, self.lambda_debye)
        phi[self.dists > radius] = 0
        self.arr = phi.astype(dtype)


    # --------------------------------------------------------------------------
    @classmethod
    def potential(cls, r: np.ndarray, params: "vg.ParamsScreenedCoulomb", lambda_debye: float) -> np.ndarray:
        """Potential (kT/e) at distance(s) `r` (Å) from a unit charge."""
        lb_vacuum = cls.get_bjerrum_length_vacuum(params.temperature)
        screening = np.exp(-r / lambda_debye) if np.isfinite(lambda_debye) else 1.0
        return lb_vacuum * screening / (params.eps_solvent * r)


    # --------------------------------------------------------------------------
    @classmethod
    def far_potential(cls, r: np.ndarray, params: "vg.ParamsScreenedCoulomb", lambda_debye: float, radius: float) -> np.ndarray:
        """Complement of the kernel: `phi(max(r, radius))`. Smooth, so it can be sampled coarsely and interpolated."""
        return cls.potential(np.maximum(r, radius), params, lambda_debye)


    # --------------------------------------------------------------------------
    @classmethod
    def dielectric(cls, r: np.ndarray, eps_solvent: float) -> np.ndarray:
        """Mehler-Solmajer sigmoidal distance-dependent dielectric. Not used since 2026-12-15 (`potential` uses a constant dielectric)."""
        b = eps_solvent - cls._MS_A
        return cls._MS_A + b / (1 + cls._MS_K * np.exp(-cls._MS_LAMBDA * b * r))


    # --------------------------------------------------------------------------
    @classmethod
    def get_bjerrum_length_vacuum(cls, temperature: float) -> float:
        """e^2 / (4 pi eps_0 kB T), in Å. Multiplying by q/r (r in Å) gives the potential in kT/e."""
        return cls._M_TO_A * cls._E_CHARGE**2 / (4 * np.pi * cls._EPS_0 * cls._K_BOLTZ * temperature)


    # --------------------------------------------------------------------------
    @classmethod
    def get_debye_length(cls, params: "vg.ParamsScreenedCoulomb") -> float:
        """Debye length (Å) for a 1:1 electrolyte of the given ionic strength (mol/L). Infinite if no ions."""
        if params.ionic_strength <= 0: return np.inf
        ionic_strength_si = params.ionic_strength * 1000 * cls._N_AVOG # ions per m^3
        lambda_m = np.sqrt(
            params.eps_solvent * cls._EPS_0 * cls._K_BOLTZ * params.temperature /
            (2 * ionic_strength_si * cls._E_CHARGE**2)
        )
        return cls._M_TO_A * lambda_m


# //////////////////////////////////////////////////////////////////////////////
