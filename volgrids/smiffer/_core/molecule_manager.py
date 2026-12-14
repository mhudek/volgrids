import warnings
import numpy as np
from pathlib import Path

import volgrids as vg
import volgrids.smiffer as smf
from volgrids._vendors import freyacli as fy
from volgrids._vendors import molsimple as ms

# //////////////////////////////////////////////////////////////////////////////
class MoleculeManager:
    """Manages the molecular system, including the structure, (optional) trajectory, enclosing box, chemtable and selection queries."""

    # --------------------------------------------------------------------------
    def __init__(self, path_struct: Path, path_traj: Path = None):

        self.molname  : str                # name of the molecule
        self.chemtable: smf.ParserChemTable

        self.atoms_all: ms.ParticleGroup # all atoms in the molecular system, without any filtering (e.g. selection query, sphere, etc.)
        self.atoms_filter_trim: ms.ParticleGroup # atoms from the requested resname (from the chemtable) and with no hydrogens, to be used by Trimmer
        self.atoms_filter_smif: ms.ParticleGroup # same as `atoms_filter_trim` but further filtered to only include atoms part of the optional explicit filtering of custom residues (from the CLI)
        self.protonation_states: dict[tuple[str, int, str], str] # original protonation-state resnames (e.g. HIP) by (chainid, resid, inscode); those residues are standardized (HIP -> HIS)
        self.rna_terminal_names: dict[tuple[str, int, str], str] # original AMBER RNA chain-end resnames (e.g. G5) by (chainid, resid, inscode); those residues are standardized (G5 -> G)
        self.termini_pos: dict[tuple[str, int, str, str], float] # formal charges of protein chain termini by (chainid, resid, inscode, atom name): N-terminal N (+1)
        self.termini_neg: dict[tuple[str, int, str, str], float] # same, C-terminal carboxylate oxygens (-1 in total); both empty unless SMIF_CHARGED_TERMINI
        self.atoms_mg: ms.ParticleGroup # Mg2+ ions (resnames from MG_RESNAMES, empty unless SMIF_MG); not used for trimming, the box or the other SMIFs, only by pos/neg

        self.frame    : int  # current frame number
        self.nframes  : int  # total number of frames in the trajectory (1 if no trajectory is used)
        self._mda_traj: None # MDAnalysis Universe object for trajectories (None if no trajectory is used)

        self.box       : vg.Box      # current box (either enforced, sphere-based, or computed from the structure)
        self.box_common: vg.Box|None # box that can enclose all frames of a trajectory

        self.do_traj            : bool # whether this is a trajectory or a single structure (None if no structure is provided)
        self.do_use_sphere      : bool
        self.do_enforce_boxes   : bool
        self.do_use_common_box  : bool
        self.enforce_cmap_output: bool

        self.molname = path_struct.stem

        self.do_traj = path_traj is not None
        self.do_use_sphere = len(smf.SPHERES) > 0
        self.do_enforce_boxes = len(smf.BOXES_ENFORCED) > 0
        self.do_use_common_box = self.do_traj and not vg.CFG.box_tight_traj \
            and not self.do_use_sphere and not self.do_enforce_boxes
        self.enforce_cmap_output = self.do_traj # can get updated with other criteria too (e.g. --pack flag in app_smiffer.py)

        self.chemtable = self._init_chemtable()

        if path_struct.suffix.lower() in (".pdb", ".pqr"):
            self.init_atoms_pdb(path_struct)
        else: # use MDAnalysis to read other formats (e.g. .gro)
            u = vg.Utils.create_mda_universe_quiet(path_struct)
            self.atoms_all = ms.ParticleGroup([])
            self.atoms_all.set_positions(u.coord.positions)
            self.atoms_mg = ms.ParticleGroup([]) # no resnames available for these formats
            self.protonation_states = {}
            self.rna_terminal_names = {}
            self.termini_pos, self.termini_neg = {}, {}

        self.frame = 0
        if self.do_traj:
            self._mda_traj = vg.Utils.create_mda_universe_quiet(path_struct, path_traj)
            self.nframes = self._mda_traj.trajectory.n_frames
        else:
            self._mda_traj = None
            self.nframes = 1

        if self.do_use_sphere:
            vg.SphereInfo.assert_sphere_infos(smf.SPHERES, self.nframes)

        if self.do_enforce_boxes:
            vg.BoxInfo.assert_box_infos([box.info for box in smf.BOXES_ENFORCED], self.nframes)

        self.box_common = self._gen_box_common() if self.do_use_common_box else None
        self.box = self._get_current_box()


    # --------------------------------------------------------------------------
    def init_atoms_pdb(self, path_struct: Path, chains: list[str] = None):
        """Can add back the `chains` information that is empty in PQR files. `chains` should be of size (nresidues,)."""

        ###### PART 0: read the structure and standardize residue names
        ### note that in the case of multiple models `System.particles` is always the first model
        ### so `self.atoms_all` shouldn't be concerned with multiple-models PDBs or with altlocs
        system = ms.System.read_pdb(path_struct)
        if len(system.models) > 1: print(
            fy.Color.red("WARNING: ") +\
            f"'{path_struct}' contains {len(system.models)} models. volgrids will consider just the first model."
        )
        self.atoms_all = system.particles.select_first_altloc()


        ###### PART 1: re-assign chain information if needed (e.g. when reloading atoms from a PQR file that has no chain information)
        if chains is not None:
            residues = self.atoms_all.split_residues()
            chains_per_atom = [
                chains[i] for i,residue in enumerate(residues) for _ in residue
            ]
            self.atoms_all.set_chainids(chains_per_atom)


        ###### PART 1b: remember protonation-state names (e.g. HIP) and AMBER RNA chain-end names (e.g. G5) for the charges,
        ###### then standardize residue names (HIP -> HIS, G5 -> G)
        ### done after PART 1 so that the keys use the final chain IDs
        self.protonation_states = smf.ResnameStandard.get_protonation_states(self.atoms_all)
        self.rna_terminal_names = smf.ResnameStandard.get_rna_terminal_names(self.atoms_all)
        smf.ResnameStandard.standardize_particle_group(self.atoms_all)


        ###### PART 1c: formal charges of the protein chain termini (by chain ID), used by pos/neg/screen
        self.termini_pos, self.termini_neg = self._find_termini_charges() \
            if vg.CFG.smif_charged_termini else ({}, {})


        ###### PART 2: initialize self.atoms_filter_trim
        self.atoms_filter_trim = self.atoms_all\
            .select_resname(*self.chemtable.resnames)\
            .select_non_hydrogens()


        ###### PART 2b: initialize self.atoms_mg (a view of atoms_all, so its positions follow the trajectory frames)
        ### empty unless SMIF_MG is enabled, which disables all the Mg handling downstream
        self.atoms_mg = self.atoms_all.select_resname(*str(vg.CFG.mg_resnames).split()) \
            if vg.CFG.smif_mg else ms.ParticleGroup([])


        ###### PART 3: initialize self.atoms_filter_smif
        self.atoms_filter_smif = self.atoms_filter_trim

        if smf.CUSTOM_RESIDUES:
            chainresids = (ms.ChainResid.from_dotstr(s) for s in smf.CUSTOM_RESIDUES.split())
            self.atoms_filter_smif = self.atoms_filter_smif.select_chain_resid(*chainresids)

        if len(self.atoms_filter_smif) == 0: warnings.warn(
            f"\n\n... {fy.Color.red('Empty atom selection')}."
        )


    # --------------------------------------------------------------------------
    def switch_frame(self, frame_idx: int):
        if self.do_traj:
            ### when dealing with trajectories, simply update atoms_all with the coordinates of the current frame (MDA is used here)
            ### the other "atoms_" attributes will also have their positions updated, as they are simply views of atoms_all (with the same particles instances)
            self._mda_traj.trajectory[frame_idx]
            self.atoms_all.set_positions(self._mda_traj.coord.positions)

        self.frame = frame_idx
        self.box = self._get_current_box()


    # --------------------------------------------------------------------------
    def get_min_coords(self): return self.box.min_coords
    def get_max_coords(self): return self.box.max_coords
    def get_resolution(self): return self.box.resolution
    def get_deltas(self):     return self.box.deltas
    def get_cog(self):        return self.box.cog
    def get_radius(self):     return self.box.radius


    # --------------------------------------------------------------------------
    def get_atoms_insphere(self, extra_dist: float = 0.0) -> "ms.ParticleGroup":
        """
        Same as `atoms_filter_smif` but further filtered to only include atoms inside an (optional) sphere.
        It must be calculated at every frame if the sphere is moving (e.g. when using a trajectory).
        """
        atoms = self.atoms_filter_smif
        if self.do_use_sphere:
            sphere = smf.SPHERES[self.frame]
            atoms = sphere.filter_particles(atoms, extra_dist)
        return atoms


    # --------------------------------------------------------------------------
    def get_charge_pos(self, atom: ms.Particle) -> float | None:
        """Cationic weight of `atom`: chemtable (row chosen by `get_charge_resname`, e.g. HIP) plus the N-terminal charge."""
        weight = self.chemtable.get_atom_pos(atom, self.get_charge_resname(atom, self.chemtable.has_row_pos))
        return self._add_terminus(weight, self.termini_pos, atom)

    def get_charge_neg(self, atom: ms.Particle) -> float | None:
        """Anionic weight of `atom`: chemtable (row chosen by `get_charge_resname`, e.g. CYM or G5) plus the C-terminal charge."""
        weight = self.chemtable.get_atom_neg(atom, self.get_charge_resname(atom, self.chemtable.has_row_neg))
        return self._add_terminus(weight, self.termini_neg, atom)

    def get_charge_resname(self, atom: ms.Particle, has_row) -> str | None:
        """Chemtable row for the charges of the atom's residue in one charge section (`has_row`: that section's row check),
        or None (then the standard resname is used).
        - protonation state (e.g. HIP): its own row; a state without a row is neutral there (e.g. HID, ASH).
        - AMBER RNA chain end (e.g. G5): its own row if the section has one (terminal hydroxyl O), else the standard row."""
        key = (atom.chainid, atom.resid, atom.inscode)
        state = self.protonation_states.get(key)
        if state is not None: return state
        terminal = self.rna_terminal_names.get(key)
        if terminal is not None and has_row(terminal): return terminal
        return None

    @staticmethod
    def _add_terminus(weight: float | None, termini: dict, atom: ms.Particle) -> float | None:
        extra = termini.get((atom.chainid, atom.resid, atom.inscode, atom.name))
        if extra is None: return weight
        return (weight or 0.0) + extra

    def get_state_resname(self, atom: ms.Particle) -> str | None:
        """Original protonation-state resname of the atom's residue (e.g. HIP), or None (then the standard resname is used).
        Charges: a state without a row in a charge section is neutral there (e.g. HID, ASH).
        H-bonds: a state without its own row falls back to the standard residue's row."""
        return self.protonation_states.get((atom.chainid, atom.resid, atom.inscode))


    # --------------------------------------------------------------------------
    CAPS_N = ("ACE",)        # N-terminal caps: no NH3+ when one directly precedes the first protein residue
    CAPS_C = ("NME", "NH2")  # C-terminal caps: no COO- when one directly follows the last protein residue
    NAMES_CTERM_O = ("O", "OXT", "OT1", "OT2", "OC1", "OC2") # C-terminal carboxylate oxygens: PDB/AMBER, CHARMM, GROMACS

    def _find_termini_charges(self) -> tuple[dict, dict]:
        """
        Formal charges of the protein chain termini, keyed by (chainid, resid, inscode, atom name):
        - N-terminal N: +1 (`termini_pos`)
        - C-terminal carboxylate oxygens: -1 in total (`termini_neg`), split equally over the ones present
          (O/OXT, CHARMM OT1/OT2 or GROMACS OC1/OC2; all on O if the file has no second oxygen).
          They form one group in `SmifCharged.GROUP_ATOM_NAMES`, so the terminus counts once.
        ASSUMPTION: one protein chain per chain ID. The termini are the first and last protein residue of each
        chain ID in file order (waters, ions and ligands are skipped); gaps inside a chain are not termini. Two chains
        sharing a chain ID: with continuous numbering only the outer termini are found; with repeated numbering the
        keys coincide, so the matching N/C-terminal atoms of every copy are charged. An adjacent cap (ACE before the first residue,
        NME/NH2 after the last) cancels that terminus. Assigned once from the structure (fixed over a trajectory).
        """
        residues_per_chain: dict[str, list[tuple[tuple, str, set[str]]]] = {} # chain -> [(key, resname, atom names)] in file order
        for atom in self.atoms_all:
            key = (atom.chainid, atom.resid, atom.inscode)
            residues = residues_per_chain.setdefault(atom.chainid, [])
            if not residues or residues[-1][0] != key:
                residues.append((key, atom.resname, set()))
            residues[-1][2].add(atom.name)

        termini_pos, termini_neg = {}, {}
        for residues in residues_per_chain.values():
            iprot = [i for i, (_, resname, _) in enumerate(residues) if smf.ResnameStandard.is_prot(resname)]
            if not iprot: continue
            i_first, i_last = iprot[0], iprot[-1]

            key, _, names = residues[i_first]
            capped = i_first > 0 and residues[i_first - 1][1] in self.CAPS_N
            if not capped and "N" in names:
                termini_pos[(*key, "N")] = 1.0

            key, _, names = residues[i_last]
            capped = i_last + 1 < len(residues) and residues[i_last + 1][1] in self.CAPS_C
            oxygens = [name for name in self.NAMES_CTERM_O if name in names]
            if not capped and oxygens:
                for name in oxygens:
                    termini_neg[(*key, name)] = 1.0 / len(oxygens)

        return termini_pos, termini_neg


    # --------------------------------------------------------------------------
    def get_residue_chains(self) -> list[str]:
        """Returns a list of chain IDs for each residue in the molecular system, size: (nresidues,)"""
        return [residue[0].chainid for residue in self.atoms_all.split_residues()]


    # --------------------------------------------------------------------------
    def _get_current_box(self) -> vg.Box:
        ### Priority 1: Box to be used is specifically requested by the user (via CLI)
        if self.do_enforce_boxes:
            return smf.BOXES_ENFORCED[self.frame]

        ### Priority 2: Box to be used is based on a user-provided sphere (via CLI)
        if self.do_use_sphere:
            sphere = smf.SPHERES[self.frame]
            box = vg.Box(None, None, None, do_init = False)
            box.cog = np.array(sphere.get_pos())
            box.min_coords = box.cog - sphere.radius
            box.max_coords = box.cog + sphere.radius
            box.radius = sphere.radius
            box.infer_deltas_resolution()
            if vg.CFG.box_force_equilateral: box.enforce_equilateral()
            return box

        ### Priority 3: dealing with a trajectory and the user requested the box
        ### to be inferred from the structure at every frame (via config `BOX_TIGHT_TRAJ=True`)
        if not self.do_use_common_box:
            return self._gen_box()

        ### Priority 4 (default): a common box that can enclose the structure in all frames is used (via config `BOX_TIGHT_TRAJ=False`)
        return self.box_common


    # --------------------------------------------------------------------------
    def _gen_box(self) -> vg.Box:
        positions  = self.atoms_filter_smif.get_positions_numpy()
        min_coords = positions.min(axis = 0)
        max_coords = positions.max(axis = 0)
        return self._padded_box(min_coords, max_coords)


    # --------------------------------------------------------------------------
    def _gen_box_common(self) -> vg.Box:
        """
        In the case of trajectories and when `vg.CFG.box_tight_traj=False`, a box that can enclose all frames is computed.
        This behavior is overridden if the user explicitly requests a box (via CLI) or a sphere (via CLI) to be used.
        """
        min_coords = np.full(3,  np.inf)
        max_coords = np.full(3, -np.inf)
        for _ in self._mda_traj.trajectory:
            positions = self._mda_traj.coord.positions
            np.minimum(min_coords, positions.min(axis = 0), out = min_coords)
            np.maximum(max_coords, positions.max(axis = 0), out = max_coords)
        self._mda_traj.trajectory[0] # rewind to frame 0
        return self._padded_box(min_coords, max_coords)


    # --------------------------------------------------------------------------
    @staticmethod
    def _padded_box(min_coords: np.ndarray, max_coords: np.ndarray) -> vg.Box:
        box = vg.Box.from_min_max(
            min_coords = min_coords - vg.CFG.box_padding,
            max_coords = max_coords + vg.CFG.box_padding,
        )
        if vg.CFG.box_force_equilateral: box.enforce_equilateral()
        return box


    # --------------------------------------------------------------------------
    def _init_chemtable(self) -> "smf.ParserChemTable":
        if smf.PATH_CHEM_LIGAND:
            return smf.ParserChemTable(smf.PATH_CHEM_LIGAND)

        folder_default_tables = vg.Utils.resolve_path_package("_data/smiffer_tables")
        chem = smf.ParserChemTable(folder_default_tables / "default.chem")

        if vg.CFG.smif_hb_only_nbase:
            ini = vg.ParserIni.from_file(folder_default_tables / "nucl_simple_hb.chem")
            chem.parse_names_hbacceptors(ini)
            chem.parse_names_hbdonors(ini)

        return chem


# //////////////////////////////////////////////////////////////////////////////
