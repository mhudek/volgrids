from dataclasses import dataclass

import numpy as np

### physical constants (SI)
_E_CHARGE = 1.602176634e-19  # C
_K_BOLTZ  = 1.380649e-23     # J/K
_EPS_0    = 8.8541878128e-12 # F/m
_N_AVOG   = 6.02214076e23    # 1/mol
_M_TO_A   = 1e10

# //////////////////////////////////////////////////////////////////////////////
@dataclass
class ParamsScreenedCoulomb:
    """Parameters of the `screen` and `screen_dh` SMIFs (1:1 electrolyte). `dist_min` is used by `screen_dh` only."""
    ionic_strength: float # mol/L (1:1 electrolyte)
    temperature: float    # K
    eps_solvent: float    # relative permittivity of the solvent (uniform dielectric, screen and screen_dh)
    dist_min: float       # Å, screen_dh only: distances below this are clamped (avoids the 1/r singularity)

    # --------------------------------------------------------------------------
    def get_bjerrum_length(self) -> float:
        """Bjerrum length e^2 / (4 pi eps_0 eps_solvent kB T), in Å: one unit charge gives `bjerrum / r` (kT/e) at r Å."""
        return _M_TO_A * _E_CHARGE**2 / (4 * np.pi * _EPS_0 * self.eps_solvent * _K_BOLTZ * self.temperature)


    # --------------------------------------------------------------------------
    def get_debye_length(self) -> float:
        """Debye length (Å) of a 1:1 electrolyte of the given ionic strength (mol/L). Infinite if there are no ions."""
        if self.ionic_strength <= 0: return np.inf
        ions_per_m3 = self.ionic_strength * 1000 * _N_AVOG
        lambda_m = np.sqrt(self.eps_solvent * _EPS_0 * _K_BOLTZ * self.temperature / (2 * ions_per_m3 * _E_CHARGE**2))
        return _M_TO_A * lambda_m


# //////////////////////////////////////////////////////////////////////////////
