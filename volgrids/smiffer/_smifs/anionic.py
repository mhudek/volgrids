import volgrids as vg
import volgrids.smiffer as smf
import volgrids._vendors.molsimple as ms

from ._core.charged import SmifCharged

# //////////////////////////////////////////////////////////////////////////////
class SmifAnionic(SmifCharged):
    """SMIF around negatively charged groups (favourable regions for cationic partners)."""
    def get_atom_weight(self, atom: ms.Particle) -> float | None:
        return self.mm.get_charge_neg(atom)

    def get_params(self):
        return vg.CFG.param_neg_dist_mu, vg.CFG.param_neg_dist_sigma, smf.PARAMS_NEG

    def get_shell2_params(self):
        return vg.CFG.param_neg_dist2_mu, vg.CFG.param_neg_dist2_sigma, vg.CFG.param_neg_dist2_weight

    def get_occupancy_params(self):
        return vg.CFG.param_neg_occ_n0, vg.CFG.param_neg_occ_w

    def get_excess_params(self) -> tuple[float, float, float]:
        return vg.CFG.param_neg_excess_sbg, vg.CFG.param_neg_excess_sbg_prot, vg.CFG.param_neg_excess_delta
