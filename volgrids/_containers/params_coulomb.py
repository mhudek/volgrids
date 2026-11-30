from dataclasses import dataclass

# //////////////////////////////////////////////////////////////////////////////
@dataclass
class ParamsScreenedCoulomb:
    ionic_strength: float # mol/L (1:1 electrolyte)
    temperature: float    # K
    eps_solvent: float    # long-range relative permittivity
    dist_min: float       # Å, distances below this are clamped (avoids the 1/r singularity)


# //////////////////////////////////////////////////////////////////////////////
