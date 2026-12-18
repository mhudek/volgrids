# Changelog

## 15.12.2026
- New channel **screen_dh** (`SMIF_SCREEN_DH`, on by default; output `<name>.screen_dh.<ext>`): the `screen` calculation used until 14.12.2026 (Mehler–Solmajer distance-dependent dielectric × Debye–Hückel screening, stamped near part + far part on a 1 Å coarse grid, 1 Å clamp), restored unchanged as a separate channel. The Gaussian-sum `screen` stays as it is. Both use the same charges, the same `PARAM_SCREEN_IONIC_STRENGTH` / `TEMPERATURE` / `EPS_SOLVENT` and the same smooth trimming at 3.5 Å.
- `PARAM_SCREEN_SPLIT_RADIUS` (10.0) and `PARAM_SCREEN_DIST_MIN` (1.0) are back, used by `screen_dh` only. `KernelScreenedCoulomb` is exported again; `ParamsScreenedCoulomb` has `dist_min` again.
- `screen_dh` accepts `PARAM_SCREEN_IONIC_STRENGTH = 0` (no ionic screening); `screen` still needs it > 0, so set `SMIF_SCREEN = false` for unscreened `screen_dh`.
- `screen_dh` has two evaluation methods, `SMIF_SCREEN_DH_METHOD`:
    - `SMOOTH` (default): differentiable (C² in space and in the atom coordinates). Smooth near/far split at 6 Å with a 2 Å blend; the near part is evaluated at the exact atom positions, the far part by FFT on a 1 Å grid with cubic B-spline charge spreading and interpolation (smooth particle-mesh style). R, the blend width and the coarse spacing are constants in the code. Error vs the exact Debye–Hückel sum ≤ 0.09 kT/e at ≥ 3.5 Å from the atoms (1AKX, 1EHZ, 1GID chain A).
    - `STAMPED`: the previous scheme (stamped near part within `PARAM_SCREEN_SPLIT_RADIUS`, linear interpolation of the far part); not differentiable. `PARAM_SCREEN_SPLIT_RADIUS` is only used by this method.
- `screen_dh` now uses a constant dielectric (`PARAM_SCREEN_EPS_SOLVENT`, 78.4) instead of the Mehler–Solmajer distance-dependent dielectric: φ(r) = ℓ_B e^{−r/λ_D}/r per unit charge, the same Debye–Hückel potential the Gaussian `screen` is matched to. `screen_dh` values change (weaker near the molecule, e.g. median −2.2 instead of −4.1 kT/e at 3.5–5 Å on 1AKX). The near/far scheme is unchanged.


## 14.12.2026
- `screen` is now a signed sum of Gaussians over the chemtable charges: `sum_a q_a A exp(-r²/2σ²)`, with σ = Debye length / √2 (5.55 Å at 0.15 M) and A such that one unit charge equals the point-charge Debye–Hückel potential (uniform dielectric `PARAM_SCREEN_EPS_SOLVENT`) at 3.5 Å. It is evaluated exactly over all charges and grid points (no cut-off) and is smooth in space and in the atom coordinates. This replaces the previous kernel (Mehler–Solmajer distance-dependent dielectric × Debye–Hückel, near/far split, 1 Å clamp), so `screen` values change. The charges are unchanged.
- `PARAM_SCREEN_IONIC_STRENGTH` must now be > 0 (it sets the Gaussian width). `PARAM_SCREEN_SPLIT_RADIUS` and `PARAM_SCREEN_DIST_MIN` are removed: a config file or `-c` option that still sets them now stops with "Unknown configuration". The old kernel `KernelScreenedCoulomb` is no longer part of the package; the Debye and Bjerrum lengths are now methods of `ParamsScreenedCoulomb`, which no longer has `dist_min`.


## 10.12.2026
- AMBER RNA chain-end residue names (`A5`/`A3`/`AN`, `C5`/`C3`/`CN`, `G5`/`G3`/`GN`, `U5`/`U3`/`UN`, as written by tleap/pdb4amber for RNA.OL3) are now recognised by all channels and by occupancy trimming, and read as the standard residue. Previously these residues were ignored everywhere: not trimmed, and they could even fall outside the grid box. This changes the published channels for inputs that use these names.
- For these chain-end residues, the terminal hydroxyl oxygens now carry a `neg` weight like O2′ (O5′ of 5′ ends 0.12, O3′ of 3′ ends 0.13; new `[ANIONIC]` rows `A5`, `A3`, `AN`, … in `default.chem`). `screen` reads the same weights. A chain-end name without its own row in a charge section uses the standard row.
- `screen` now uses 0.15 M monovalent salt by default (`PARAM_SCREEN_IONIC_STRENGTH` 0.0 → 0.15; Debye length 7.85 Å), matching the 0.15 M APBS reference. `PARAM_SCREEN_IONIC_STRENGTH=0` restores the previous, unscreened potential.


## 03.12.2026
- Added three electrostatic SMIF channels to `smiffer` (enabled by default). They replace APBS as the production electrostatics; APBS is kept as a reference only.
    - **pos** / **neg**: hotspots around positively / negatively charged groups, read from the new `[CATIONIC]` / `[ANIONIC]` chemtable sections. Each charged group counts once, and only regions where charged groups converge beyond a background level light up (`SMIF_CHARGED_OUTPUT`, default `EXCESS`; `LANGMUIR` and `RAW` also available).
    - **screen**: long-range screened Coulomb potential (kT/e) from the formal charges.
    - For RNA, base and sugar partial-charge sites contribute besides the phosphates.
    - Optional water-mediated second shell for **pos** / **neg** (`SMIF_CHARGED_TWO_SHELLS`, off by default).
- Separate `EXCESS` background for nucleic-acid and protein structures (`PARAM_*_EXCESS_SBG`, `PARAM_*_EXCESS_SBG_PROT`). Assumes a structure is never a protein-nucleic acid complex.
- Protein chain termini carry formal charges in the electrostatic channels (`SMIF_CHARGED_TERMINI`, on by default).
- Groundwork for structural Mg2+ handling (`SMIF_MG`, off by default; not yet used by **pos** / **neg**).
- **pos**, **neg** and **screen** use smooth occupancy trimming (`TRIM_OCC_SOFT_WIDTH`, default 0.5 Å; 0 restores hard trimming). All other channels keep the hard trimming.
- AMBER protonation-state residue names (HID/HIE/HIP, ASH, GLH, LYN, CYX/CYM) are now recognised by all channels, with state-specific charges and H-bond sites; previously these residues were ignored. This changes the published channels for inputs that use these names.
- Development version label `1.1.2+esmiffer.dev`.
- **Note: `screen` has not been tested.**


## [1.1.2] - 2026-11-20
- Fixed issue for hydrogen bond SMIFs where many residues were sometimes being ignored.
- Updated `freyacli` and `molutils` vendors.


## [1.1.1] - 2026-10-19
- Updated `molutils` vendor.
- Added a minimal version of `rnapolis` as a new vendor.
- Smiffer will now notify when calculating grids for a file with multiple models.
    - It will still calculate the SMIFs just for the first model (as it was doing before).


## [1.1.0] - 2026-10-08
- Added a method for initializing coordinate grids: `vg.Grid.init_coords_grid`.
    - These are the grids whose voxels correspond to the spatial coordinates indicated by their respective box.
    - Prefer using this method instead of the backend `vg.Math.get_coords_array` directly.
        - `vg.Math.get_coords_array` interface was modified slightly (`min_coords` argument is no longer optional).
- Added negation, logical inverse and XOR grid operations to `vgtools op`.
- Added possibility to export blob positions for `vgtools segment` into a JSON file.
    - This is done via the flags `--cog` or `--com` for center of geomety / center of mass respectively.


## [1.0.0] - 2026-07-07
- Major refactorings for the code implementations.
    - `smiffer`
        - Renamed `MolSystem` to `MoleculeManager` for better clarity of its purpose.
        - Replaced MDAnalysis as main pdb parser, using the new vendor `molsimple` instead.
            - `molsimple` ensures that atoms with repeated positions (i.e. altlocs) are now removed (only the altloc A is kept).
                - It also considers only the first model of a PDB file.
            - `MDAnalysis` is still kept for some uses:
                - As a fallback when reading structure files different than PDB.
                - Used for anything related with trajectories.
                - Some other utilities still use it.
        - (chemtable) replaced `SELECTION_QUERY` with `RESIDUE_NAMES`.
            - Instead of an arbitrary MDA query,  the chemtables now will specify just the residues that are to be selected.
    - Several other cleanups in the code.
- Added hydrophilic occupancy grid.
- Fixed a bug that was present since at least version `0.12.0` (probably even earlier) where hydrogen bond donors were being processed twice when generating their SMIFs.
- Some adjustments in the boolean kernels.

- There are no more large refactorings expected for the UI (i.e. CLI, configs and chemtables), so this version will mark the beginning of `1.0.0`.
    - There is still plenty of work to do, including cleaning up parts of the code, fixing potential bugs, documenting/adding tests, considering new features...
    - There might still be some internal refactorings when cleaning up / adding features, so watch out for any new release of a new `1.x.0`.


## [0.20.1] - 2026-06-30
- Fixed bug when dividing a grid by an integer.


## [0.20.0] - 2026-06-29
- Renamed most of the configs.
    - Commonly used configs have shorter names now.
    - Rarely used configs have longer, more detailed names.
    - The first word of the config names (i.e. the suffix, right before the first underscore) should be consistent and help to group configs by categories.
- Config values are now stored and handled by `ConfigManager`.
    - A single `ConfigManager` instance is made global as `vg.CFG`.
        - All configs are stored as attributes of this global instance.
        - These attributes are lowercase to denote that they aren't class attributes, while the `vg.CFG` instance remains in uppercase to remind that these values are still global via this instance.
- Added `volgrids config` subcommand to list all available configs.
    - This display now also includes the current default value for the configs as well as their description.
    - Smiffer's `-c` flag can no longer be used without values to achieve this effect.


## [0.19.1] - 2026-06-27
- All flags that receive number lists can also now receive an analogous CSV file.
- `vgtools convert` now unpacks CMAP input files.
- Disabled `OUT_WARNING_NPOINTS` for now (by assigning its default to a high value).


## [0.19.0] - 2026-06-25
- `volgrids`
    - Modified some box related configs:
        - Renamed `USE_FIXED_DELTAS` to `BOX_FROM_DELTAS`
        - Renamed `ENSURE_EQUILATERAL` to `BOX_FORCE_EQUILATERAL`
        - Renamed `EXTRA_BOX_SIZE` to `BOX_PADDING`
        - Added `BOX_TIGHT_TRAJ` config for automatically generating a tight box for every frame of a trajectory.

- `smiffer`
    - The `--box` flag now accepts either space separated values for 1 or n_frames via the CLI, or a single argument referring to the path of a CSV file. This file would contain the same box values but in comma-separated rows.
    - Added more contol over the behavior of the box when dealing with trajectories. The current options are listed below, in order of priority (higher to lowest):
        - **1**: Box to be used is specifically requested by the user (via CLI)
        - **2**: Box to be used is based on a user-provided sphere (via CLI)
        - **3**: Dealing with a trajectory and the user requested the box to be inferred from the structure at every frame (via config `BOX_TIGHT_TRAJ=True`)
        - **4 (default)**: A common box that can enclose the structure in all frames is used (via config `BOX_TIGHT_TRAJ=False`)
    - Some additional metadata is now saved into the CMAP headers, namely command use and time of execution.

- `vgtools`
    - The `summary` subcommand now displays the box information for every grid in a CMAP.


## [0.18.0] - 2026-06-24
- Added `NumberLists` class to handle common parsing of lists of numbers.
- Added `BoxInfo` to contain values for reconstructing boxes (i.e. box minimum and maximum coordinates).
- Reworked `smutils box_dim` into `smutils box`. This new subcommand provides two children subcommands:
    - `info`: print the min and max coordinates of the box as `x_min x_max y_min y_max z_min z_max`.
    - `size`: print the size of the enclosing box for a molecular structure as `x_size y_size z_size`.


## [0.17.1] - 2026-06-23
- **Hotfix:** fixed bug introduced in `0.17.0` for trajectory smifs outputs.


## [0.17.0] - 2026-06-23
- `volgrids`
    - Removed `GridIO.write_auto` and consolidated `Grid.save` instead.
        - From now on, all grid saving operations should be done through the `Grid.save()` method (although the `GridIO` export methods remain available).
    - Removed `GridIO.read_auto` and consolidated `Grid.load` instead.
        - From now on, all grid loading operations should be done through the `Grid.load()` method (although the `GridIO` import methods remain available).
    - Removed `CMAP_PACKED` as a grid format. `CMAP` will now be used for files with both one or multiple grids.

- `smiffer`
    - SMIF and OG grids are now saved with a shorter suffix to indicate their type.
        - *hbacceptors* --> **hba**
        - *hbdonors* --> **hbd**
        - *stacking* --> **stk**
        - *hydrophobic* --> **hphob**
        - *hydrophilic* --> **hphil**
        - *trimming* --> **trim**
        - *cavities* --> **cav**
    - Removed the `REMOVE_OLD_CMAP_OUTPUT` config and reworked automatic file cleanup instead.
    - `MRC` is now the default output format.
    - If `CMAP` is chosen outside trajectory mode, grids will be stored in separate cmap files.
        - Added a `--pack` flag for saving the output to a single `.all.cmap` file, disregarding the previously chosen format.

- `apbs`
    - Fixed bug in `volgrids apbs` when using the `--mrc` flag.

- `vgtools`
    - Added an `extract` operation for extracting the unique values of a grid file into separate files.
    - `segment` now considers absolute values above the isovalue (this allows for segmentation of negative fields e.g. apbs).


## [0.16.1] - 2026-06-22
- Fixed bug where smifer's -r flag couldn't be used when APBS is run.
    - Note that because APBS is run beforehand, it's not straightforward to select the gridpoints that are only related to the desired residues, so it's currently not implemented.


## [0.16.0] - 2026-06-14
- Smiffer for trajectories now receives list of spheres for the -s flag.
    - This way, it has a similar usage as `smutils sphere grid` (where the spheres are simply the output from `smutils sphere find`).
- Fixed bug where APBS in trajectories was always using the coordinates of the first frame.
- Fixed trimming issue in smifer trajectory mode with pockets.
- `mm.frame` is now 0-based (indexing).


## [0.15.0] - 2026-06-11
- `smiffer`
    - Can now specify the box used for building the grid with the `-b`/`--box` flag.
        - Box information has the format: `x_min x_max y_min y_max z_min z_max`.
- `smutils`
    - `box_dim` subcommand now prints the min and max coords of the box.
        - Box information has the format: `x_min x_max y_min y_max z_min z_max`.
- `vgtools`
    - Can now specify output format when unpacking a CMAP file with the `-f`/`--format` flag.
    - The `convert` subcommand had a similar change, now using the `-f`/`--format` flag instead of multiple flags for every format.


## [0.14.1] - 2026-06-09
- Added `segment` subcommand for vgtools.
    - It segments the regions of space enclosed by a certain isovalue and saves their cluster labels into a new grid.
- Added `box_dim` subcommand for smutils.
    - It prints the size of the enclosing box for a molecular structure. This corresponds to the box that would be used to generate a SMIF grid.


## [0.14.0] - 2026-06-02
- Refactored and cleaned up `.chem` tables.
    - Added distinction between RNA and DNA residues.
    - Simplified header names.
        - ATOM_HPHOBICITY -> HYDROPHOBICITY
        - NAMES_STACKING -> STACKING
        - NAMES_HBACCEPTORS -> HBACCEPTORS
        - NAMES_HBDONORS -> HBDONORS

    - Atoms of a stacking group are now to be provided separated by a `-` character.
    - For residues with multiple stacking groups, they are to be provided in the same row, separated by spaces.

    - Removed the `*` wildcard for hydrophobicity atoms.
        - Names for atoms with the same hydrophobicity value can now be more conveniently grouped using the `,` char as delimiter, e.g.: `URA: O5',P,OP1,OP2,O3'=-2.02 C1',C2',C3',C4',C5',O2',O4'=-0.13 N1,C2,N3,C4,C5,C6,O2,O4=1.13`.
    - Removed the generic hydrophobicity scale for whole residues (now it's always specificed for individual atoms of a given residue).
    - Default hydrophobicity scale for proteins now ignores the common peptide atoms (i.e. `N CA C O`).

- Moved imports of some rare/heavy dependencies to inside relevant methods.
    - This way, the heavy overhead of libraries like MDAnalysis can be avoided when performing simple operation that doesn't need them (e.g. running `volgrids -h`).


## [0.13.1] - 2026-06-01
- Added `BIN` format for grids.
    - `BIN` is a straightforward binary format that packs a grid in the following way (little-endian):
        3 unsigned ints: resolution (nx, ny, nz); 3 floats: deltas; 3 floats: origin; nx*ny*nz float32 values: flattened array in C-order
    - it's meant for easy parsing in lower level languages


## [0.13.0] - 2026-05-28
- Added new subcommand group for `smutils`: `sphere`.
    - `smutils sphere find`: Find the sphere information (x,y,z,radius) for the smallest sphere that encloses all the atoms inside a selection query.
    - `smutils sphere grid`: Create a grid with a single boolean sphere. The grid encloses completely the provided structure file.
    - These subcommands are meant to be used together (see example usage in `calc_spheres()` inside `examples/spheres/run.sh`).
    - They can also consider trajectory files (for considering a single sphere moving in time).
- Some code improvements.


## [0.12.1] - 2026-05-27
- Fixed bug where trimming was considering water and other unwanted atoms.
    - This bug was introduced in `0.12.0` when the default chem files were refactored.
- Fixed bug where HBDonor OGs were including unwanted atoms.
    - The special cases for RNAs and proteins were not being taken into account.
- Added `std_dev` subcommand to `vgtools`.
    - Similar to the `average` subcommand, it allows to obtain the standard deviation grid for multiple grids in a CMAP file.


## [0.12.0] - 2026-05-22
- CLI changes in `smiffer` (**IMPORTANT**: breaks compatibility with calls to older versions of the smiffer's command).
    - Renamed the `-b`/`--table` flag to `-e`/`--chem` to better represent its intent (i.e. use it for passing a custom `.chem` file).
    - Removed the `prot`/`rna`/`macro`/`ligand` subcommand for using smiffer.
        - Motivation: the subcommand was cumbersome and error prone.
        - Now, a single `default.chem` file contains the data for both protein and nucleic structures. By default, SMIFs will be calculated for all peptide and nucleic acids found in the provided PDB (the user must perform any relevant preprocessing if they want to focus on only one macromolecule type).
            - Ligand mode is achieved by simply using the `-e`/`--chem` flag.

- CLI changes in `vgtools` / `smutils`.
    - moved `histogram` subcommand to vgtools.
    - reorganized vgtools and smutils subcommands order.


## [0.11.2] - 2026-05-19
- Added new experimental features to `smutils`.
    - `chemgen` subcommand for automatic generation of `.chem` files given a molecule's 3D structure (e.g. PDB file).
        - Its goal is to enable the automatization of SMIFs pipelines for ligands.
        - Currently only implemented for stacking interactions, following a heuristic geometrical approach.
    - `pwoverlap` subcommand for calculation of point-wise overlaps between two biomolecular structures.
        - Motivation: SMIF grid approach can be sensitive to resolution/coordinate system of the grid when evaluating SMIF values at precise points in space.
        - A **point-wise (PW)** overlap is proposed instead, where the same underlying model from SMIFs is used, but at concrete points in space instead of a discrete grid.


## [0.11.1] - 2026-05-12
- Added option to run smiffer on both protein and nucleic atoms at the same time, by using the `macro` subcommand (in place of `prot` or `rna`).
- Fixed bug in `smutils occupancy`.
- Fixed bug where only one stacking group was considered per residue name from the chemtable files.
- Set default *Occupancy Grid* radii back to 2.0.


## [0.11.0] - 2026-05-07
- Important refactorings in some internal implementations (mostly for smiffer and the APBS wrapper).
    - Improved memory usage.
    - Moved `log_apbs` to an independent smutils tool.
    - Removed *SMIF_HYDRODIFF*, as it is now unnecesary.
        - This operation can now be performed very easily as postprocessing by using `vgtools op sub` (e.g. `volgrids vgtools op sub hphob.mrc hphil.mrc hdiff.mrc`)
    - All SMIF and trimming operations are now ensured to use the same molecular system information.
        - This can be either the input structure directly, or use atom data from the pertinent intermediary PQR file (in case `SMIF_APBS=true`).
    - Other internal refactorings.

- Added `vgtools points` for getting the grid values at specific points in space.
- Trajectory grids now base their box on the global minimum/maximum coordinates accross all frames (instead of just the first one).
- Standard DNA residue names (**DT**, **DC**, **DA**, **DG**) and alternative RNA residue names (**RU**, **RC**, **RA**, **RG**) should now be recognized by smiffer.
    - **DT** will be considered as analogous to **U** for SMIF operations.


## [0.10.0] - 2026-05-04
- General:
    - Trajectory mode can now be handled with optional multiprocessing (`-n` flag).
    - `GridIO.read_auto` now accepts an optional "key" argument (to be used when reading CMAP files).
    - `GridIO.write_auto` now takes an optional key argument for saving CMAP.
    - OG radius config can now be individually set for every OG kind.

- Bug fixes:
    - Fixed bug in `ResiduesNucleic` (bad parsing of rnapolis results).
    - Fixed bug where `GridIO.get_cmap_keys()` was crashing if its input file didn't exist.
    - `_warning_big_grid()` was incorrectly placed as a method for `Box`, when it should be a method for `Grid`.

- Vendors:
    - Updated vendor `freyacli` to v0.4.0.
    - Updated vendor `molutils` to v0.4.0.
    - **NOTE**: These updates break compatibility with previous versions.
    - Added automatic generation of a `versions.txt` file to register the intended vendor versions for a given volgrids version.

- VGTools:
    - Internal `average` and `rotate` methods now return the grid instead of saving it.
        - The saving is performed inside `AppVGTools`. That way, the operation methods can be used by other scripts without the intermediary saving step.
    - Split internal `op` method into two: unary and binary operations.
        - Both internal methods are now iterators that yield the resulting grids (CMAP case) instead of saving them.


## [0.9.0] - 2026-04-29
- General:
    - Fixed compatibility issues with older versions of Python and rnapolis.
    - Changed default configuration to `OUT_OVERWRITE_OK=true` until evaluating if the overwrite safeguard is properly implemented (mostly in terms of convenience).
    - Vendor packages now consider only the local copy.
        - It should be clear now that they're a light dependency and don't need to be pip installed.

- New features `vgtools`:
    - Added `AND` and `OR` operations to `vgtools op`.
        - This operation chooses the points between two grids according to which one has the maximum absolute value.
    - Added option to `vgtools op` (with the flag `-b`) for interpolating to smallest enclosing box.
        - This is useful for for keeping all the points between the two grids involved in an operation, in case they aren't perfectly overlaping (e.g. one completely enclosing the other one).

- Residue calculations (`smiffer`, `smutils`):
    - Residue-specific calculations now follow the syntax **chain_id.resid** (insted of simply **resid**).
    - Changed flags and subcommands to reflect this new behavior:
        - `smiffer`'s `-i/--resids` changed to `-r/--residues`.
        - `smutils`'s `resids_nonbp` changed to `res_nobp`.
    - Path to a list with residues is no longer accepted as a value for the `-r` flag.
    - Added `res_nostk` to `smutils`.
        - `res_nostk` is similar to `res_nobp`: it selects residues that are not already participating in at least 2 stacking interactions.
        - This will also work for DNA structures (thanks to a temporary fix in the RNA .chem tables).

- For future use:
    - Added new `KOperation` `ABSMAX` for internal usage (eventually).
    - Added AMBER charges and radius data, as used by `pdb2pqr`
        - This might be useful later on for a possible way of implementing `OgAPBS`, or with any other application that needs those partial charges.


## [0.8.2] - 2026-04-24
- Occupancy grids:
    - OGs are now stamped with OR operation (instead of addition)
    - Stacking OG now considers a sphere for every stacking atom, instead of a single sphere in the center of geometry
- Operations from `vgtools op` can now handle CMAP files with multiple grids.
- Attempting to overwrite existing file now asks for confirmation.
    - This behavior can be disabled with by setting the config `OUT_OVERWRITE_OK=true`
- Added `smutils histogram` utility.
- Updated packaged freyacli vendor to version `0.3.0`.


## [0.8.1] - 2026-04-22
- Started implementing new features relevant for an *interfaces* pipeline.
    - Added a generic `op` to `vgtools`.
        - **op** stands for arithmetic *operation*. Currently implemented are: `abs`, `add`, `sub`, `mul`, `div`
    - Added `occupancy` grids to `smutil`.
- Reorganized the files containing the SMIF classes.


## [0.8.0] - 2026-04-21
- Massive refactoring of the CLI logic.
    - Delegating the CLI parsing and management to the [freyacli](https://github.com/DiegoBarMor/freyacli) package.
        - Help strings are no longer awkwardly hardcoded, but automatically generated by freyacli instead.
        - Argument rules should be more robust now too.
    - Added some colors to the displayed outputs via the `freyacli.Color` methods.
    - Simplified the CLI for some of the `vgtools`.
- Freyacli is included as a vendor when distributing to pip, so it's not necessary to install it.
    - If volgrids isn't installed via pip, then freyacli is automatically fetched the first time volgrids is executed.


## [0.7.0] - 2026-04-16
- New features:
    - Started the **Smiffer Utilities** application. Use it via `volgrids smutils`.
        - First utility: `volgrids smutils resids_nonpb`.
            - Use it to print a space-separated list of RNA residue indices for nucleotides that are not currently engaged in a canonical base-pairing interaction.
            - Requires **rnapolis** to be installed (`pip install rnapolis`).
    - Added `--resids` (`-i`) flag to **Smiffer**.
        - A custom list of residue indices can now be specified. SMIFs will be calculated for only those residues.
        - Trimming and APBS remain unaffected.

- Tweaks:
    - Renamed `DO_SIMPLE_HBONDS_RNA` to `SMIF_HB_ONLY_NBASE`.
    - An error is now raised for invalid configuration keys.
    - A list of known configuration keys can be printed by passing the -c flag with no values following.
        - It still needs to have the required arguments behind. So use it like e.g. `volgrids smiffer rna 1akx.pdb -c`.


## [0.6.1] - 2026-04-10
- Cavities can now also be used to *weight* the smifs instead of trimming them.
    - The `CAV_WEIGHT` configuration controls how much the smifs inside cavities should be taken into account.
    - Positive `CAV_WEIGHT` values give more weight to smifs inside cavities; negative values give more weight to smifs outside.
- Added `DO_SIMPLE_HBONDS_RNA` configuration (default: false)
    - When set to true, the RNA hbonds will only consider atoms from the nucleobases.
    - It can remove a significant amount of noise from the grid, at the cost of some relevant interactions lost.


## [0.6.0] - 2026-04-10
- Added a `vgtools` utility for rotating grids.
- Implemented config option for ensuring *equilateral grids*.
    - These are grids that have the same amount of points in every dimension i.e. an homogeneous resolution. This is independent from the deltas.
    - Equilateral grids are naturally heavier, but they could be convenient for some operations.
- Improved the naive cavities finder by adding the possibility to perform multiple passes in evenly spaced rotations (controlled by the `CAV_NPASSES` configuration)
- The `--config` (`-c`) flag can now also take a list of either config files or *keyword=value* pairs, or a mix of both.
- the **apbs** application and the `apbs.sh` utility now displayer errors properly.
- Some general code improvements.


## [0.5.1] - 2026-04-07
- INI parser now considers the standard `;` as comment start character.
    - This affects the `config.ini` files for the parameters and the `.chem` tables.


## [0.5.0] - 2026-04-05
- Implemented experimental **cavities** trimming operation.
- Added a `vgtools` utility for summarizing grids.


## [0.4.2] - 2026-04-03
- Bugfixes:
    - Fixed trimming mask being saved with an incorrect name.
    - When installing with pip, required packages should now be installed automatically corectly.
- New QOL features:
    - Volgrids version is now displayed with e.g. `volgrids --help` (or simply `volgrids`).
    - Old cmap output is now cleared when running smiffer.


## [0.4.1] - 2026-01-27
- Fixed bug where APBS grids weren't trimmed properly.
    - Cause: in the `APBS` pipeline, an intermediary `PQR` file is generated by `pdb2pqr`, which can add extra atoms in an attempt to fix the structures. Such atoms can include whole functional groups that weren't being considered before by `smiffer`'s trimmers.
- The intermediary `PQR` file is now saved as an output when dealing with a single structure (i.e. outside trajectory mode).


## [0.4.0] - 2026-01-16
- Bug fixes:
    - Fixed `config_volgrids.ini` never being used.
    - Fixed `ParserIni` parsing commented headers as uncommented.
- `ParserIni` now captures the text preceding the first header into an empty string key.
- Configuration files no longer use headers (headers can still be placed in the files for clarity, but they will be inconsequential).
- Added a separate timer for APBS subprocesses.


## [0.3.0] - 2026-01-15
- Fixed compatibility issue with Python 3.14.
- Added `GridIO.write_auto` method for generic output operations (format infered from path's suffix).
- Package requirements are now automatically checked/installed when installing volgrids with PIP.
- Changed the way volgrids should be run from the root directory of VolGrid's repo (when not installed). Instead of having separate entry scripts for every "application" (e.g. `smiffer.py`, `vgtools.py`...), these can be accessed by running `python3 volgrids` followed by the application name as an argument. For example, `python3 volgrids smiffer`.
- Similarly, if volgrids is installed as a package, it can be called as an independent command from anywere. The previous example would correspond to `volgrids smiffer` instead.
- Added an **apbs** app to volgrids. It intends to simplify the process of running APBS on structures without having to worry about intermediary files. Run by `volgrids apbs`.
- Changed the behavior of the `-a` flag for `smiffer`. Once again, it's only valid if an APBS output files follows; in such a case, than this file is used to generate the electrostatic SMIF. If the flag is not used, the application falls back to automatically calculating the APBS output as a temporary file.


## [0.2.0] - 2026-01-13
- APBS can now be automatically computed by Smiffer.
- Electrostatic smifs (APBS) can now be also generated in trajectory mode.


## [0.1.0] - 2026-01-13
- Initial upload to PyPI.
