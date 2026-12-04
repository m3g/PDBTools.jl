```@meta
CollapsedDocStrings = true
```

# [Secondary structure](@id secondary-structure)

The [`secondary_structure`](@ref) function computes the secondary structure of proteins, from a
vector of `PDBTools.Atom`s, with the DSSP (default) or STRIDE algorithms, or with the SIRAH
method, for coarse-grained structures.

```@docs
secondary_structure
```

The output is a vector of `SSData` objects, as defined in [ProteinSecondaryStructures.jl](https://biojulia.dev/ProteinSecondaryStructures.jl), each containing the secondary structure assignment and backbone dihedral angles of a residue. The secondary structure assignment codes are available 
in the [ProteinSecondaryStructures.jl documentation](https://biojulia.dev/ProteinSecondaryStructures.jl/stable/overview/#Secondary-structure-classes).

!!! note
    With DSSP and STRIDE, non-standard residue or atom names may lead to incorrect secondary structure assignments. To ensure accurate results, it is recommended to replace non-standard names with their standard three-letter codes before running these functions, and to verify that all backbone atoms (N, CA, C, O) are present in each residue. Errors or warnings will be issued if residue names are not recognized or backbone atoms are missing.

## Example

```@example secondary-structure
using PDBTools, LazyArtifacts
atoms = read_pdb(PDBTools.test_file("structure.pdb"), "protein")
atoms[1458].name = "O" # Terminal residue has non-standard atom name
ss = secondary_structure(atoms)
```

To use STRIDE:

```@example secondary-structure
secondary_structure(atoms; method = :stride)
```

## Coarse-grained structures (SIRAH)

DSSP and STRIDE need the atoms of the backbone, so they cannot be used with coarse-grained
structures. For proteins represented with the [SIRAH](https://sirahff.github.io) force field, 
use `method = :sirah`:

```@example secondary-structure
sirah = read_pdb(PDBTools.test_file("sirah.pdb"))
secondary_structure(sirah; method = :sirah)
```

The residues are assigned as helix (`"H"`), extended (`"E"`) or coil (`"C"`), following
Darré et al. (J. Chem. Theory Comput. 11, 723, 2015), from the dihedral angles and the
hydrogen bond-like interactions of the backbone beads. Residues are considered connected if they 
belong to the same chain and have consecutive residue numbers, so check the chains and the 
numbering of structures written by simulation packages.

### Comparison with atomistic methods

The backbone beads of SIRAH (`GN`, `GC` and `GO`) are at the positions of the N, Cα and O atoms. 
Here, they are obtained from an atomistic structure, to compare the two methods. With SIRAH:

```@example secondary-structure
using CairoMakie
beads = Dict("N" => "GN", "CA" => "GC", "O" => "GO")
cg = copy.(select(atoms, at -> haskey(beads, name(at))))
foreach(at -> at.name = beads[name(at)], cg)
plot(secondary_structure_diagram(secondary_structure(cg; method = :sirah)))
```

and with DSSP:

```@example secondary-structure
plot(secondary_structure_diagram(secondary_structure(atoms)))
```

## Utility functions 

`PDBTools` also reexports the `ss_composition` , `ss_name`, `ss_code`, `ss_number` of `ProteinSecondaryStructures.jl`, which can be used to analyze the secondary structure assignment results. For example, to compute the secondary structure composition from the `ss` vector obtained above:

```@example secondary-structure
ss_composition(ss)
```

```@example secondary-structure
ss_name(ss[1]) # name of the secondary structure of the first residue
```

For further information, refer to the [ProteinSecondaryStructures.jl documentation](https://biojulia.dev/ProteinSecondaryStructures.jl/stable/user_guide/#Retrieving-names,-codes,-and-numeric-codes).




