PDBTools.jl Changelog
===========================
  
[badge-breaking]: https://img.shields.io/badge/BREAKING-red.svg
[badge-deprecation]: https://img.shields.io/badge/Deprecation-orange.svg
[badge-feature]: https://img.shields.io/badge/Feature-green.svg
[badge-experimental]: https://img.shields.io/badge/Experimental-yellow.svg
[badge-enhancement]: https://img.shields.io/badge/Enhancement-blue.svg
[badge-bugfix]: https://img.shields.io/badge/Bugfix-purple.svg
[badge-fix]: https://img.shields.io/badge/Fix-purple.svg
[badge-info]: https://img.shields.io/badge/Info-gray.svg

Version 4.5.2-DEV
------------- 

Version 4.5.1
------------- 
- ![INFO][badge-info] The `Accessibility` model, the default of `transfer_free_energy` and `mvalue`, is now published ([Protein Science, 2027](https://doi.org/10.1002/pro.70903)), and is no longer marked as experimental in the documentation.

Version 4.5.0
------------- 
- ![FEATURE][badge-feature] `animation(frames)` animates a vector of secondary structure diagrams, helical wheels or Hammer-Aitoff maps (e.g. with values that change along a simulation), with the same color scale in all frames (or, with `color_normalization = :frame`, a color scale per frame). With an interactive Makie backend (`GLMakie`, `WGLMakie`), it returns a figure with a slider that selects the frame; otherwise (`CairoMakie`), a video, that is saved with `save` (e.g. as MP4 or GIF).
- ![FEATURE][badge-feature] `plot(::SecondaryStructureDiagram)`: without values, the residues are colored by their secondary structure class ("Structure" coloring of VMD), with a legend, instead of in grey. The colors are set with the new `ss_colors` keyword, and the legend is removed with `legend = false`.
- ![FEATURE][badge-feature] `secondary_structure_diagram(atoms; property = nothing)` computes a diagram without values (colored by secondary structure class when plotted).
- ![FEATURE][badge-feature] `helical_wheel`, `hydrophobic_moment` and `mean_hydrophobicity` accept the sequence as a vector of one- or three-letter residue codes, such as the output of `getseq`.
- ![FIX][badge-fix] `heatmap(::HammerAitoffMap)`: the axis shows the whole ellipse of the projection, also when some regions of the map have no values.

Version 4.4.0
------------- 
- ![FEATURE][badge-feature] `plot(::SecondaryStructureDiagram)`: new `residues_per_row` (default 50) and `row_height` (default 60 pt) keywords, to set the number of residues in each row and the height of the rows (e.g. for thinner diagrams).

Version 4.3.0
------------- 
- ![FEATURE][badge-feature] `secondary_structure` computes the secondary structure of proteins, with the method given by the `method` keyword: `:dssp` (default), `:stride`, or `:sirah`, for structures represented with the SIRAH coarse-grained force field (Darré et al., 2015). `dssp_run` and `stride_run` are kept for backward compatibility.
- ![FEATURE][badge-feature] Helical wheel diagrams: `helical_wheel` computes the helical wheel of a helix (a `HelicalWheel`), with one value per residue of any property, given as values or computed from a structure; `plot(wheel)` draws it, with the residues colored by their values and the hydrophobic moment (requires a Makie backend, e.g. `using CairoMakie`). `hydrophobic_moment` computes the hydrophobic moment of a helix (as a 2D vector), and `mean_hydrophobicity` the mean hydrophobicity of its residues.
- ![FEATURE][badge-feature] Hammer-Aitoff projection of structures: `hammer_aitoff_projection` projects the atoms onto a plane, preserving areas, as seen from the center of the structure (a `HammerAitoffProjection`); `hammer_aitoff_map` computes a map of a per-atom property on the projection (a `HammerAitoffMap`), from the atoms or from a projection, and `heatmap(map)` plots it, optionally with contours around chains or groups of atoms (requires a Makie backend, e.g. `using CairoMakie`).
- ![FEATURE][badge-feature] Secondary structure diagrams: `secondary_structure_diagram` computes the secondary structure of the residues of a protein, with one value per residue (a `SecondaryStructureDiagram`), given as values or computed from a structure; `plot(diagram)` draws it, with helices as ribbons, strands as arrows and loops as bars, colored by the values (requires a Makie backend, e.g. `using CairoMakie`).
- ![FEATURE][badge-feature] Plots with Makie: the plots of PDBTools are made with Makie, in the new MakiePlotting extension (Makie weak dependency: works with any Makie backend, e.g. `CairoMakie` or `GLMakie`). Contact maps (`heatmap(map)`) and Ramachandran plots (`scatter(ram)`) are available with Makie. Each plot returns a complete figure, with its color bar; the plots can also be drawn into a position of a figure (`plot(fig[i, j], x)`) or into an existing axis (`plot!(ax, x)`), as described in the new "Advanced plotting" section of the manual.
- ![DEPRECATION][badge-deprecation] The plots of contact maps and Ramachandran plots with `Plots.jl` (PlotsPlotting extension) are deprecated: they are kept, without new features, and will be removed in a future breaking release. Use a Makie backend instead.
- ![INFO][badge-info] "Contributing" page in the documentation, with the conventions followed by the functions of the package (interface, names, code organization, tests, documentation and changelog).
- ![ENHANCEMENT][badge-enhancement] `dssp_run` and `stride_run` return one element per protein residue: residues that DSSP or STRIDE skip (e.g. with missing backbone atoms) are added back as loop (DSSP) or coil (STRIDE), with a warning. `dssp_run` warns that only the first model is considered, for structures with more than one model.
- ![FIX][badge-fix] `stride_run`: the original (non-standard) chain names were restored to the wrong residues when STRIDE skipped a residue.
- ![ENHANCEMENT][badge-enhancement] Calling a function defined in a package extension without loading the package (`PDBTools.test_file` without `LazyArtifacts`) shows which package to load.
- ![INFO][badge-info] The test files shared with PDBToolsBase (`pdbtools` set) are referenced in the `Artifacts.toml` of PDBTools, such that the tests do not depend on the version of PDBToolsBase. `structure.pdb` now has B-factors in its protein atoms.

Version 4.2.0
------------- 
- ![FEATURE][badge-feature] `visualize` takes a `rotate` keyword: rotations of the initial view, as `(axis, angle)` pairs about the axes of the screen (degrees), e.g. `rotate=[(:x, -60), (:y, 30)]`, to show a system in perspective. The view starts along `z`.
- ![INFO][badge-info] The plotting extension requires Plots 1.40.8 or later (was 1.39): earlier versions use GR 0.72, which does not load on recent Linux systems (Ubuntu 26) that no longer provide `libxml2.so.2`.
- ![DEPRECATION][badge-deprecation] `gmx_delta_sasa_per_restype`, which computes the SASA with GROMACS, is deprecated and will be removed in a future breaking release. Use `delta_sasa_per_restype`, which uses the internal SASA implementation. Its tests run only if GROMACS is available, and GROMACS is no longer installed in CI.

Version 4.1.0
------------- 
- ![FEATURE][badge-feature] `read_xyz` and `write_xyz` read and write files in the xyz format (from PDBToolsBase 1.1), with support for selection strings. The first column is read into, and written from, the `name` field of the atoms. Multiple frames are read as, and written from, different models.
- ![FEATURE][badge-feature] `connectivity` property of `Structure`s: the bonds read from the `CONECT` records of PDB files or the `_geom_bond` fields of mmCIF files (`connectivity[i]` contains the indices of the atoms bonded to the atom with index `i`). `write_pdb` and `write_mmcif` write the connectivity of structures, unless `connectivity=false`.
- ![FEATURE][badge-feature] `title` property of `Structure`s: the title read from the `TITLE` records of PDB files, the `_struct.title` field of mmCIF files, or the comment line of xyz files, and written by `write_pdb`, `write_mmcif` and `write_xyz`.
- ![ENHANCEMENT][badge-enhancement] `write_pdb` numbers the atoms sequentially in the file (serial numbers 1, 2, ...), as `write_mmcif` does, instead of writing their indices.
- ![INFO][badge-info] Requires PDBToolsBase 1.1.

Version 4.0.1
------------- 
- ![INFO][badge-info] The default model of `transfer_free_energy` and `mvalue` is now `Accessibility` (it was `AutonBolen`), which we currently consider to provide the best estimates. The default model may change in future versions: set `model` explicitly for results that do not depend on the version of the package. The `"urea-app"` and `"urea-mh"` cosolvents are available only with `model=AutonBolen`.

Version 4.0.0
------------- 
- ![BREAKING][badge-breaking] `read_pdb`, `read_mmcif` and `wget` return a `Structure`, which behaves as a vector of atoms and carries the unit cell read from the file (`CRYST1` or `_cell` fields). Selections, indexing with ranges, `filter` and `copy` of structures return structures, preserving the unit cell. Code that requires a concrete `Vector{<:Atom}` (instead of `AbstractVector{<:Atom}`) must be adapted, and the printed output of structures changed.
- ![BREAKING][badge-breaking] The `unitcell` keyword argument of `contact_map`, `hydrogen_bonds`, `sasa_particles`, `visualize` and of the transfer free energy functions accepts `false` (default, no periodic boundary conditions), `true` (use the unit cell of the `Structure`), or a `UnitCell`. Matrices and vectors of box sides must be converted with `UnitCell(...)`.
- ![BREAKING][badge-breaking] Requires Julia 1.11.
- ![BREAKING][badge-breaking] The legacy names were removed: `readPDB` (use `read_pdb`), `writePDB(atoms, file)` (use `write_pdb(file, atoms)`), `coor` (use `positions`, or `position` for a single atom) and `atomic_sasa` (use `sasa_particles`).
- ![BREAKING][badge-breaking] The test files are no longer distributed with the package: they are lazy artifacts (from m3g/MolSimTestFiles), downloaded when needed, and accessed with `PDBTools.test_file(name)`, available after `using LazyArtifacts` (a package extension, so LazyArtifacts, and Pkg, are not loaded with the package). The constants `PDBTools.TESTPDB`, `PDBTools.SMALLPDB`, `PDBTools.test_dir`, etc. were removed. This reduces the size of the installation by about 70 MB.
- ![INFO][badge-info] The core data structures and input/output functions are now defined in PDBToolsBase.jl (which also replaces MolSimToolkitShared.jl), and re-exported by PDBTools. See the "Migrating to 4.0" page of the documentation for the changes that may require updating existing code.
- ![FEATURE][badge-feature] `UnitCell` type, constructed from lattice parameters (`UnitCell(a, b, c, α, β, γ)`, or with keyword arguments), from the sides of orthorhombic boxes, or from a matrix.
- ![FEATURE][badge-feature] `write_pdb` and `write_mmcif` write the unit cell of structures.
- ![ENHANCEMENT][badge-enhancement] Faster and type-stable reading and writing of PDB and mmCIF files.
- ![ENHANCEMENT][badge-enhancement] The show method of `SASA` objects displays only the radii type.

Version 3.41.0
--------------
- ![FEATURE][badge-feature] `visualize` accepts groups of atoms with different representations, as `atoms => (style=..., color_by=..., ...)` pairs, or as `selection => (...)` pairs of a single vector of atoms. Each group is a separate model in the view.
- ![FEATURE][badge-feature] `style=:dots` representation in `visualize` (small spheres, without bonds).
- ![FEATURE][badge-feature] `opacity` option in `visualize`, to set the opacity of the atoms (of each group).
- ![FEATURE][badge-feature] `VolumetricData` type, and `read_dx` and `write_dx` functions, to read and write volumetric data in the OpenDX (`.dx`) format.
- ![FEATURE][badge-feature] `visualize` displays isosurfaces of volumetric data, given as `VolumetricData => (isovalue=..., color=..., opacity=...)` pairs.

Version 3.40.0
--------------
- ![FEATURE][badge-feature] Visualization of structures with 3DMol.js.

Version 3.39.1
--------------
- ![ENHANCEMENT][badge-enhancement] Improve performance of cativity search in `sasa_particles` with `exclude_cavities=true`. 

Version 3.39.0
--------------
- ![FEATURE][badge-feature] Add `exclude_cavities` (and `cavity_dot_cutoff`) keyword to `sasa_particles`: optionally excludes surface dots that sit in a solvent-sealed interior cavity (not reachable from bulk solvent), reproducing the ASA convention used by SurfaceRacer (as opposed to the plain Shrake-Rupley default, shared with GROMACS's `gmx sasa` and VMD's `measure sasa`, which does not make this distinction). Implemented in the new `tools/sasa/cavity_exclusion.jl`, by reconstructing connectivity directly on the already-computed exposed-dot cloud (union-find + spatial hashing), not on a resampled voxel grid. Off by default for `sasa_particles` in general.
- ![FIX][badge-fix] `MTRecord`'s `transfer_free_energy`/`mvalue`/`MTRecordDenaturedModel` now default to `radii_set=:set1` (Richards, 1977) and `exclude_cavities=true`, instead of `sasa_particles`'s own defaults (`:set2`, no cavity exclusion). This combination was found to much better reproduce Knowles et al. 2015's own Table 2 predictions (validated on the 3CNA tetramer/dimer benchmark for glycerol, tetraEG, urea, proline, and betaine); the previous default underpredicted these same *m*-values by 17-66%. Pass `radii_set=:set2, exclude_cavities=false` explicitly to recover the previous behavior.
- ![FIX][badge-fix] Fix 4 atom types (ARG NE, ASN ND2, GLN NE2, PRO N) that were assigned the wrong Richards/Creamer hybridization class, found by comparing against SurfaceRacer's own per-atom radius assignment; affects `radii_set=:set1`/`:set3` (no effect on `:set2` or `CreamerUnitedAtomRadii`, whose corresponding radii happen to coincide for the affected pair of classes).

Version 3.38.0
--------------
- ![FEATURE][badge-feature] Add `assembly` keyword to `wget`, to download a numbered biological assembly (e.g. `wget("3CNA"; assembly=1)` for the crystallographic tetramer) instead of the default asymmetric unit.
- ![FEATURE][badge-feature] Add `record_type_contributions(::SASA)` to decompose a SASA into per-Record-surface-type area and fraction.
- ![FEATURE][badge-feature] Support `temperature` parameter in Record model.
- ![ENHANCEMENT][badge-enhancement] N-terminal and C-terminal nitrogen and oxygen atoms are classified as cationic and carboxylate in Record models. 
- ![ENHANCEMENT][badge-enhancement] Avoid an O(N^2) SASA lookup in the Record model's transfer free energy computation.
- ![INFO][badge-info] Clarify in the docs that `MTRecord`'s surface potentials come from model-compound data, not from the extended-chain denatured-state model, and document the relation between the `alpha` keyword and Hong & Xiong's ΔASA correction factor `f`.
- ![INFO][badge-info] `record_surface_type` now throws instead of silently defaulting an unrecognized O or N atom to an amide type.
- ![FEATURE][badge-feature] Add `:set3` (Chothia, 1976) Richards united-atom radii, matching SurfaceRacer's own "Chothia" option; validated directly against a local SurfaceRacer run on the 3CNA tetramer.
- ![INFO][badge-info] Add regression tests pinning `MTRecord`/`record_type_contributions` output for PDB 1OSL (lacDBD) and 3CNA (concanavalin A tetramer/dimers).

Version 3.37.0
--------------
- ![FEATURE][badge-feature] Add `tetraeg` and `glycerol` parameters for `MTRecord` model.
- ![FEATURE][badge-feature] Implement Richard's radii.
- ![FIX][badge-fix] Use Richard's radii in the computations of TFEs using MTRecord models.

Version 3.36.0
--------------
- ![FEATURE][badge-feature] Support "tmao", "proline" and "trehalose" as new cosolvents in `MTRecord` model.
- ![INFO][badge-info] The hydrogen-bonds are returned sorted by donor and then acceptor. 

Version 3.35.1
--------------
- ![FIX][badge-fix] Fix `in` comparison of two residues, which now returns true if the `residue` identifier differs. 

Version 3.35.0
--------------
- ![FEATURE][badge-feature] Generalize the type parameters of `MTRecordDenaturedModel` so that its native and extended chains (and their SASAs) need not share the same concrete type, allowing `MTRecordDenaturedModel` to be built directly from a `Model`, `Chain`, or other `AbstractVector{<:Atom}` subtype.

Version 3.34.0
--------------
- ![FEATURE][badge-feature] Add `set_phi!` and `set_psi!` to set backbone dihedral angles of a protein structure.
- ![FEATURE][badge-feature] Add `extended_chain` and `extended_chain!` to build the fully-extended (all-trans) conformation of a protein.
- ![FEATURE][badge-feature] Add `*`, `+`, and `-` to scale and combine `TransferFreeEnergy` objects, used to simplify the `mvalue(::MTRecordDenaturedModel, ...)` implementation.
- ![EXPERIMENTAL][badge-experimental] Implement `MTRecord` transfer model to compute m-values and transfer free energies, in urea or betaine.
- ![EXPERIMENTAL][badge-experimental] Document the `MTRecord` model.

Version 3.33.2
--------------
- ![INFO][badge-info] Import `save` and `load` from MolSimToolkitShared.jl (v1.6) to share the name with ComplexMixtures.jl.

Version 3.33.1
--------------
- ![FIX][badge-fix] `mvalue(::CreamerDenaturedModel)` now returns a proper `MValue` object instead of a tuple of dicts.

Version 3.33.0
--------------
- ![FEATURE][badge-feature] Add `save` and `load` functions for `MValue`, `TransferFreeEnergy`, and `SASA` objects. 
- ![INFO][badge-info] The `MValue`, `TransferFreeEnergy`, and `SASA` types are now exported.

Version 3.32.2
--------------
- ![EXPERIMENTAL][badge-experimental] Document the `Accessibility` model.

Version 3.32.1
--------------
- ![FIX][badge-fix] When providing a selection to `mvalue` or `transfer_free_energy`, do not run over all the residues of the object (structure of SASA), but only on the residues of the selection.

Version 3.32.0
--------------
- ![FEATURE][badge-feature] Allow computation of `mvalue`s and `transfer_free_energy`s from precomputed SASA values. For that, dispatch on the `CreamerUnitedAtomRadii` type the SASA calculation, for consistency. Otherwise, an error is thrown.  
- ![FEATURE][badge-feature] Support for `unitcell` keyword argument in `transfer_free_energy` and `mvalue` functions, which will compute SASAs with periodic boundary conditions. 

Version 3.31.2
--------------
- ![ENHANCEMENT][badge-enhancement] Faster `transfer_free_energy` and `mvalue` calculations with faster Creamer data fetching.

Version 3.31.1
--------------
- ![DEPRECATION][badge-deprecation]![][badge-fix] Remove inputs of `mvalue` and `transfer_free_energy` functions with sasa data, because the SASA method cannot be changed while preserving consistency among models.
- ![ENHANCEMENT][badge-enhancement] Use united atom in the parameterization of `Accessibility` model.
- ![INFO][badge-info] Organize code of `Accessibility` implementation.

Version 3.31.0
--------------
- ![EXPERIMENTAL][badge-experimental] Add `Accessibility` model to transfer free energy calculations.
- ![DEPRECATION][badge-deprecation] The `MoeserHorinekApp` model was discontinued.
- ![INFO][badge-info] Organize mvalue model code. Increase modularity of model codes.
- ![INFO][badge-info] Add `urea-mh` to `AutonBolen` model solvent list.

Version 3.30.0
--------------
- ![EXPERIMENTAL][badge-experimental] Add `MoeserHorinekApp` model to use the Gly-activity free `MoeserHorinek` model, with all cosolvents.
- ![DEPRECATION][badge-deprecation] This is breaking but is also a bug fix: the `MoeserHorinekFit` model was discontinued, because it was not physically meaningful. 

Version 3.29.0
--------------
- ![FEATURE][badge-feature] Add `:cath_s20` and `:original` (default - unchanged) options to `creamer_sasas` and `CreamerDenaturedModel`, to use the parameterization of the denatured SASAs from the original or CATH S20 model sets. 
- ![ENHANCEMENT][badge-enhancement] The `delta_sasa` of `CreamerDenaturedModel` is computed upon construction, avoiding repeated evaluations if mvalues are computed for the same model in different cosolvents. 

Version 3.28.0
--------------
- ![FEATURE][badge-feature] Add data tables for `trehalose` and `glycerol` for the computation of transfer free energies with `AutonBolen`.
- ![EXPERIMENTAL][badge-experimental] Add `MoeserHorinekFit` models.

Version 3.27.1
--------------
- ![EXPERIMENTAL][badge-experimental] Update glycine non-ideality corrections in `MoeserHorinekFit` model, after exhaustive fitting.

Version 3.27.0
--------------
- ![EXPERIMENTAL][badge-experimental] Add `MoeserHorinekFit` parameterizations, which introduce the Gly-activity correction to all models, by fitting the apparent TFEs to obtain the total predicted TFEs of Auton&Bolen.

Version 3.26.0
--------------
- ![FEATURE][badge-feature] `read_pdb` auto-detects if a file is of `mmCIF/PDBx` format and switches the parser. Therefore, `read_pdb` can be used instead of `read_mmcif` on all structures.

Version 3.25.2
--------------
- ![INFO][badge-info] Requires CellListMap 0.10.0.

Version 3.25.1
--------------
- ![ENHANCEMENT][badge-enhancement] Improve allocations and some performance of contact map and SASA computation.

Version 3.25.0
--------------
- ![FEATURE][badge-feature] Make `PDBTools.MacroKeyword`, `PDBTools.Keyword`, `PDBTools.macro_keywords`, and `PDBTools.keyword` public, to allow the user to define custom macros for the selection syntax. 

Version 3.24.2
--------------
- ![ENHANCEMENT][badge-enhancement] Improve error message associated with SASA atom types. Fix some typos.

Version 3.24.1
--------------
- ![FIX][badge-fix] Missing data is printed as dot in mmCIF files, avoiding missing columns, and the dot is recognized as a missing `pdb_element` field by the `element` function.

Version 3.24.0
--------------
- ![FEATURE][badge-feature] Support for `AbstractString` instead of `String` in several input signatures, notably for selections and file names.

Version 3.23.1
--------------
- ![FIX][badge-fix] Report the number of *protein* atoms for `CreamerDenaturedModel` show method.

Version 3.23.0
--------------
- ![FEATURE][badge-feature] Add `CreamerDenaturedModel` type, and `mvalue(::CreamerDenaturedModel)` to compute m-values associated with denaturation directly.

Version 3.22.0
--------------
- ![FEATURE][badge-feature] Add `isnucleoside`, `ispurine`, and `ispyrimidine` functions for atoms and residues, mirroring the existing protein-property predicates.
- ![FEATURE][badge-feature] Add `add_nucleoside_residue!`, `remove_custom_nucleoside_residues!`, and `custom_nucleoside_residues!(SIRAH)` to support custom and force-field-specific nucleoside residues (SIRAH DNA: DAX, DGX, DTX, DCX).
- ![FEATURE][badge-feature] Add `nucleoside`, `purine`, and `pyrimidine` as selection string keywords.
- ![ENHANCEMENT][badge-enhancement] Much faster string selection by type-stable queries.
- ![INFO][badge-info] Organize SASA docs.
- ![INFO][badge-info] Suppress GKS output in documentation generation.
- ![INFO][badge-info] `parse_query` returns a function, no need for `apply_query` anymore.

Version 3.21.0
--------------
- ![FEATURE][badge-feature] Rename `coor` to `positions` and `position` (keep `coor` as a legacy alias for backwards compatibility).
- ![INFO][badge-info] `get_atoms` is now imported from `MolSimToolkitShared`.

Version 3.20.2
--------------
- ![ENHANCEMENT][badge-enhancement] Improve printing of list of HBonds in compact form.
- ![ENHANCEMENT][badge-enhancement] `stride_run` supports computing secondary structure of models with up to 94 chains, so many more CIF files will be properly handled. An error message is printed otherwise.

Version 3.20.1
--------------
- ![FIX][badge-fix] Fix computation of secondary structures from mmcif files generated by the PDBTools.jl. 

Version 3.20.0
--------------
- ![FEATURE][badge-feature] Add support for `filter(f, ::HBonds)` and slicing `HBonds` objects with `hbonds[1:5]`, or with index vectors.
- ![FEATURE][badge-feature] Add iteration interface (`iterate`, `keys`, `eachindex`) for `HBonds` data structure, enabling `for` loops, `collect`, `findfirst`, etc.
- ![INFO][badge-info] Document comprehensively the hydrogen-bonds functionality.
- ![INFO][badge-info] Code formatting and small adjustments.
- ![INFO][badge-info] Replace BenchmarkTools.jl by Chairmarks.jl in allocation tests.

Version 3.19.2
--------------
- ![ENHANCEMENT][badge-enhancement] Use `scatter` instead `heatmap` under the hood to plot contact maps, to avoid memory issues. The API function continues to be `heatmap`.  

Version 3.19.1
--------------
- ![ENHANCEMENT][badge-enhancement] Use sparse arrays to store contact matrices, accelerating computations and saving a lot of memory, for large systems.

Version 3.19.0
--------------
- ![FEATURE][badge-feature] Add `parallel` option to contact and distance map calculations, set to false by default.
- ![ENHANCEMENT][badge-enhancement] Implement fast contact and distance map calculations using cell lists. 
- ![INFO][badge-info] Document properly all property getters. 

Version 3.18.0
--------------
- ![FEATURE][badge-feature] Numeric selection keywords accept "to" to define ranges, as in `residue 1 to 5`. 

Version 3.17.0
--------------
- ![FEATURE][badge-feature] Implement `transfer_free_energy` function to compute the TFE of a single structure to different solutions. 
- ![ENHANCEMENT][badge-enhancement] MValue object carries the `cosolvent` field, and shows the cosolvent.

Version 3.16.1
--------------
- ![ENHANCEMENT][badge-enhancement] Better support for mmCIF files when `ATOM` strings are found outside atom descriptors. 

Version 3.16.0
--------------
- ![FEATURE][badge-feature] Compute m-value of protein denaturation using Creamer denatured models.
- ![FEATURE][badge-experimental] Introduce `Structure` object, to contain atom arrays and meta-data.
- ![FEATURE][badge-experimental] `Atom` object equality is supported (all fields must be identical).

Version 3.15.1
--------------
- ![INFO][badge-info] Use `String15` to store names, chains, etc, to support very large CIF files.
- ![INFO][badge-info] The maximum string length for names, chains, etc, is defined by the constant global StringType.

Version 3.15.0
--------------
- ![FEATURE][badge-feature] Allow updating element properties when adding custom element.
- ![FEATURE][badge-feature] `sasa_particles(SIRAH, args...; kargs...)` computes SASAs with SIRAH parameters.
- ![ENHANCEMENT][badge-enhancement] Update vdW radii and masses of SIRAH elements.
- ![ENHANCEMENT][badge-enhancement] Add c-terminal and n-terminal SIRAH residues to custom residue list.

Version 3.14.0
--------------
- ![FEATURE][badge-feature] Append SIRAH backbone atoms to allow selection of backbone and sidechains with SIRAH pdbs.
- ![INFO][badge-info] Use julia-cations/cache

Version 3.13.0
--------------
- ![FEATURE][badge-feature] `ContactMap` objects can be summed or subtracted, to obtain the effect of transformations on contact maps.

Version 3.12.0
--------------
- ![FEATURE][badge-feature] add `parallel` keyword argument to `mvalue` function to enable parallel computation of residue contributions.
- ![ENHANCEMENT][badge-enhancement] Improve performance of mvalue calculations by avoiding unnecessary allocations.

Version 3.11.3
--------------
- ![ENHANCEMENT][badge-enhancement] Small improvements in performance, particularly of the mvalue calculations. 
- ![ENHANCEMENT][badge-enhancement] Cosolvent selection in `mvalue` is now case-insensitive.

Version 3.11.2
--------------
- ![ENHANCEMENT][badge-enhancement] The `MValue` data structure now contains a type parameter that indicates the model used, and a `Int` field with the number of residues in the selection.

Version 3.11.1
--------------
- ![ENHANCEMENT][badge-enhancement] Use `InlineStrings.String7` for `chain` in `Atom` struct to support longer chain IDs from mmCIF files.
- ![ENHANCEMENT][badge-enhancement] Faster `in` implementation for containment of atoms in residues, chains, models, segments.

Version 3.11.0
--------------
- ![FEATURE][badge-feature] add `stride_run` and `dssp_run` functions to compute secondary structure from vectors of atoms.

Version 3.10.0
--------------
- ![FEATURE][badge-feature] add `mvalue` function for computing *m*-values from protein structures.
- ![FEATURE][badge-feature] `in` is part of supported interface for iterators (e. g. `atoms[1] in residues[1]`)

Version 3.9.0
-------------
- ![FEATURE][badge-feature] add `get_atoms` getter for fetching the vector of atoms of residues, models, chains, segments.
- ![FEATURE][badge-feature] `hydrogen_bonds` accepts multiple pairs of selections, and is made stable.
- ![INFO][badge-info] Documentation updates.

Version 3.8.0
-------------
- ![FEATURE][badge-experimental] `hydrogen_bonds` function to compute h-bonds in structures (with Hydrogen atoms added).
- ![INFO][badge-info] Add tests to computing contact maps with PBCs.

Version 3.7.0
-------------
- ![FEATURE][badge-feature] `set_position!(::Atom, ::Union{Tuple,AbstractVector})` to conveniently set coordinates from a vector or tuple of coordinates.
- ![FEATURE][badge-feature] Support for periodic boundary conditions in `sasa_particles` with `unitcell` keyword argument.
- ![FEATURE][badge-feature] Add `read_unitcell`, `lattice_to_matrix`, and `lattice_to_matrix` functions to read and convert unitcells written in PDB or mmCIF files.

Version 3.6.0
-------------
- ![FEATURE][badge-feature] `output_dots` option to `sasa_particles` to return the dots of the surface. 
- ![ENHANCEMENT][badge-enhancement] return more compact SASA object. Rename `atomic_sasa` to `sasa_particles` (keep alias for compatibility).
- ![ENHANCEMENT][badge-enhancement] make the `AtomDots` of sasa calculation a contiguous memory block, to reduce GC pressure.
- ![INFO][badge-info] Set default `n_dots` of `atomic_sasa` computations to 512 instead of 500 such that it is a multiple of 16, the default `N_SIMD`.
- ![INFO][badge-info] add doc examples.

Version 3.5.5
-------------
- ![ENHANCEMENT][badge-enhancement] use Fibonacci lattice to generate exactly `n_dots` the dots in the sphere. Use default `n_dots=500`.

Version 3.5.4
-------------
- ![INFO][badge-info] Provide a better error message when a field in a CIF file does not fit in the fixed-size string to which it must be assigned.

Version 3.5.3
-------------
- ![ENHANCEMENT][badge-enhancement] precompile SASA functions. 

Version 3.5.2
-------------
- ![ENHANCEMENT][badge-enhancement] faster SASA calculation.

Version 3.5.1
-------------
- ![ENHANCEMENT][badge-enhancement] improve selection syntax for non-contiguous indexing in `sasa`. 

Version 3.5.0
-------------
- ![FEATURE][badge-feature] `atomic_sasa` and `sasa` functions to compute solvent accessible surface area.
- ![FEATURE][badge-feature] Add `vdw_radius` as element property, and `element_vdw_radius` function to fetch them.
- ![INFO][badge-info] The element symbol is returned as a `InlineStrings.String3`. 
- ![INFO][badge-info] Masses are returned as `Float32` values instead of `Float64`.

Version 3.4.0
-------------
- ![FEATURE][badge-feature] `Plots.scatter(::Ramachandran)` to plot Ramachandran objects.
- ![FEATURE][badge-feature] `Ramachandran` method and struct, to compute Ramachandran plots.
- ![FEATURE][badge-feature] `dihedral` method to compute directly dihedral given four Atom objects.

Version 3.3.0
-------------
- ![FEATURE][badge-feature] `zeta` and `zeta_check` functions to check for Calpha chirality of protein residues. 

Version 3.2.0
-------------
- ![FEATURE][badge-feature] Selection by coordinate values (e. g. `select(atoms,"x > 0")`) 

Version 3.1.1
-------------
- ![ENHANCEMENT][badge-enhancement] better handling of alternate conformations of protein residues. 
- ![INFO][badge-info] Set version to 3.1.1

Version 3.1.0
-------------
- ![FEATURE][badge-feature] Selection syntax now supports parenthesis and the shortcut for `or`, as in `resname ARG CYS ALA`. 
- ![INFO][badge-info] CYS is now classified as a polar residue, following the definition of VMD.
- ![INFO][badge-info] GLY is now classified as a polar residue, following the definition of VMD.
- ![INFO][badge-info] Set version to 3.1.0

Version 3.0.0
-------------
- ![FEATURE][badge-feature] `write_mmcif` and `write_pdb` support a third positional argument, `String` or `Function`, to write a selection of the atoms.
- ![ENHANCEMENT][badge-enhancement] `select_with_vmd` returns a vector of `Atom`s if the input was a vector of `Atom`s. 
- ![BREAKING][badge-breaking] `select_with_vmd`  returns a vector of `Atom`s if the input was a vector of `Atom`s. 
- ![BREAKING][badge-breaking] In all functions that accepted the `only` keyword parameter to define selections with a Julia function, the keyword parameter was dropped and now the function can be provided as a positional second argument, or third argument for `write_pdb` and `write_mmcif` functions.
- ![BREAKING][badge-breaking] `get_seq` functions do not support anymore the input of the file name. An array of `Atom`s must be provided. This is because internally it would be required to recognize PDB of mmCIF functions.
- ![INFO][badge-info] Dropped Julia 1.9 support (minimum requirement is 1.10)
- ![INFO][badge-info] Set version to 3.0.0 
