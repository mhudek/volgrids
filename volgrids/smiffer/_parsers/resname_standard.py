from volgrids._vendors import molsimple as ms

# //////////////////////////////////////////////////////////////////////////////
class ResnameStandard:
    ### [WIP] add a more comprehensive mapping of aliases
    ### see: https://github.com/MDAnalysis/mdanalysis/blob/develop/package/MDAnalysis/core/selection.py
    ALIASES_RNA = {
         "U": "U",  "C": "C",  "A": "A",  "G": "G", # standard RNA residue names
        "RU": "U", "RC": "C", "RA": "A", "RG": "G", # alternative RNA residue names
    }
    ### AMBER RNA.OL3 chain-end names (tleap, pdb4amber): 5 = 5' end (no 5' phosphate, 5'-OH),
    ### 3 = 3' end (3'-OH), N = single-nucleotide chain (both ends). Read as the standard residue by all channels.
    RNA_TERMINI = {
        "A5": "A", "A3": "A", "AN": "A",
        "C5": "C", "C3": "C", "CN": "C",
        "G5": "G", "G3": "G", "GN": "G",
        "U5": "U", "U3": "U", "UN": "U",
    }
    ALIASES_RNA = ALIASES_RNA | RNA_TERMINI
    ALIASES_DNA = {
        "DT": "DT", "DC": "DC", "DA": "DA", "DG": "DG", # standard DNA residue names
    }
    ALIASES_PROT = {
        "ALA": "ALA", "ARG": "ARG", "ASN": "ASN", "ASP": "ASP", "CYS": "CYS",
        "GLU": "GLU", "GLN": "GLN", "GLY": "GLY", "HIS": "HIS", "ILE": "ILE",
        "LEU": "LEU", "LYS": "LYS", "MET": "MET", "PHE": "PHE", "PRO": "PRO",
        "SER": "SER", "THR": "THR", "TRP": "TRP", "TYR": "TYR", "VAL": "VAL",
    }
    ### AMBER protonation-state names (e.g. written by pdb4amber). For every channel they are read as the
    ### standard residue; the original name is remembered (`get_protonation_states`) only to pick the charge
    PROTONATION_STATES = {
        "HID": "HIS", "HIE": "HIS", "HIP": "HIS", # His: neutral (H on ND1), neutral (H on NE2), +1
        "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", # neutral Asp, Glu, Lys
        "CYX": "CYS", "CYM": "CYS",               # Cys: disulfide (neutral), thiolate (-1)
    }
    ALIASES_PROT = ALIASES_PROT | PROTONATION_STATES

    # --------------------------------------------------------------------------
    @classmethod
    def standardize_particle_group(cls, atoms: ms.ParticleGroup) -> None:
        atoms.set_resnames([
            cls.standardize_resname(resname) for resname in atoms.get_resnames()
        ])

    # --------------------------------------------------------------------------
    @classmethod
    def get_protonation_states(cls, atoms: ms.ParticleGroup) -> dict[tuple[str, int, str], str]:
        """
        Original protonation-state residue names (e.g. 'HIP'), keyed by (chainid, resid, inscode).
        Must be called before `standardize_particle_group`, which renames them to the standard residue.
        """
        return {
            (atom.chainid, atom.resid, atom.inscode): atom.resname
            for atom in atoms if atom.resname in cls.PROTONATION_STATES
        }


    # --------------------------------------------------------------------------
    @classmethod
    def get_rna_terminal_names(cls, atoms: ms.ParticleGroup) -> dict[tuple[str, int, str], str]:
        """
        Original AMBER RNA chain-end residue names (e.g. 'G5'), keyed by (chainid, resid, inscode).
        Must be called before `standardize_particle_group`, which renames them to the standard residue.
        """
        return {
            (atom.chainid, atom.resid, atom.inscode): atom.resname
            for atom in atoms if atom.resname in cls.RNA_TERMINI
        }


    # --------------------------------------------------------------------------
    @classmethod
    def standardize_resname(cls, resname: str) -> str:
        if cls.is_rna (resname): return cls.ALIASES_RNA [resname]
        if cls.is_dna (resname): return cls.ALIASES_DNA [resname]
        if cls.is_prot(resname): return cls.ALIASES_PROT[resname]
        return resname

    # --------------------------------------------------------------------------
    @classmethod
    def is_rna(cls, resname: str) -> bool:
        return resname in cls.ALIASES_RNA

    # --------------------------------------------------------------------------
    @classmethod
    def is_dna(cls, resname: str) -> bool:
        return resname in cls.ALIASES_DNA

    # --------------------------------------------------------------------------
    @classmethod
    def is_nucleic(cls, resname: str) -> bool:
        return cls.is_rna(resname) or cls.is_dna(resname)

    # --------------------------------------------------------------------------
    @classmethod
    def is_prot(cls, resname: str) -> bool:
        return resname in cls.ALIASES_PROT


# //////////////////////////////////////////////////////////////////////////////
