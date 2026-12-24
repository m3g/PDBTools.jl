```@meta
CollapsedDocStrings = true
```

# [Protein transfer free energy and m-values](@id mvalues)

These function compute the transfer free energies of proteins from water to different solvent, using 
the Tanford additive transfer models. 

*m*-values are the transfer free-energy difference, here in `kcal/mol`, between two structures from water
to a 1M solution of a cosolvent. Estimates of `m-values` for denaturation events can be computed
using the Creamer estimates for denatued accessible surface areas.

```@docs
transfer_free_energy
mvalue
```

Here we implement four additive transfer models: the established Auton/Bolen model, the universal-backbone
Moeser/Horinek model, and the
`Accessibility` model, which explicitly accounts for the mutual shielding between backbone and side-chain
groups ([see this section](@ref accessibility_model)).
([1](https://doi.org/10.1021/jp409934q), 
[2](https://doi.org/10.1016/s0076-6879(07)28023-1), 
[3](https://www.pnas.org/doi/10.1073/pnas.0706251104),
[4](https://doi.org/10.1002/pro.70903)). 
Typically, these models are used to obtain the effect of cosolvent on the structural stability of proteins,
but the current implementation allows the practical use of these functions to compute *m*-values of 
more general transformations, as described in the examples.

!!! note "Default model"
    The default model of `transfer_free_energy` and `mvalue` is `Accessibility`, which we 
    currently consider to provide the best estimates. The default model may change in future 
    versions, as the models are improved. To obtain results that do not depend on the version
    of the package, set the model explicitly, with the `model` keyword argument (e.g. 
    `model=AutonBolen`).

The transfer free energy of a protein from water to a 1M solution of a cosolvent can be estimated
with the `transfer_free_energy` function:

```@example mvalue
using PDBTools, LazyArtifacts
native_state = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
tfe = transfer_free_energy(native_state, "urea")
```

The resulting `TransferFreeEnegy` object contains the information of the contribution of each residue
to the transfer free energy obtained, split into backbone and side-chain contributions:
```@example mvalue
tfe.residue_contributions_bb[1]
```
```@example mvalue
tfe.residue_contributions_sc[1]
```

When multiple protein conformations are of interest, the `mvalue` methods provide a direct way to compute the 
variations in transfer free energies associated to the states involved, as shown in the following examples.

## Combining transfer free energies

`TransferFreeEnergy` objects (total, backbone, side-chain, and per-residue contributions) can be scaled and
combined directly with `*`, `+`, and `-`. Adding or subtracting two of them requires both to share the same
model type and cosolvent, or an `ArgumentError` is thrown:

```@docs
*(::Real, ::TransferFreeEnergy)
+(::TransferFreeEnergy{T}, ::TransferFreeEnergy{T}) where {T}
-(::TransferFreeEnergy, ::TransferFreeEnergy)
```

This is convenient for models whose *m*-value is naturally defined as a difference (or scaled difference) of
transfer free energies of two independent structures, instead of a per-residue comparison of a single pair of
states. The [`MTRecord`](@ref record_model) model, for example, computes its *m*-value this way, from the
transfer free energies of the native structure and of its fully-extended chain:

```@example mvalue
tfe_native = transfer_free_energy(native_state, "urea"; model=MTRecord)
tfe_extended = transfer_free_energy(extended_chain(native_state), "urea"; model=MTRecord)
tfe_extended - tfe_native
```

## Save and load TFE/m-value data

`TransferFreeEnergy` or `MValue` objects can be saved to a json file with `save` and restored with `load`:

```@docs
save(::AbstractString, ::TransferFreeEnergy{T}) where {T<:PDBTools.MValueModel}
load(::Type{TransferFreeEnergy}, ::AbstractString)
```

```@example mvalue
outfile = tempname() * ".json"
save(outfile, tfe)
tfe_loaded = load(TransferFreeEnergy, outfile)
```

The saved file includes the transfer model name (for example, `AutonBolen` or `MoeserHorinek`),
which is used when loading to reconstruct the original parametric type:

```@example mvalue
typeof(tfe)
```

```@example mvalue
typeof(tfe_loaded)
```

The same interface can be used for `MValue` objects:

```@docs
save(::AbstractString, ::MValue{T}) where {T<:PDBTools.MValueModel}
load(::Type{MValue}, ::AbstractString)
```

```@example mvalue
desnat_state = read_pdb(PDBTools.test_file("1MJC_straight.pdb"), "protein")
m = mvalue(native_state, desnat_state, "urea")
save(outfile, m)
m_loaded = load(MValue, outfile)
```
