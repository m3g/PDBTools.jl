```@meta
CollapsedDocStrings = true
```

# [The Accessibility model for transfer free energies](@id accessibility_model)

`Accessibility` is the **default model** for transfer free energy (TFE) and *m*-value calculations in PDBTools:
it is the model used by [`transfer_free_energy`](@ref) and [`mvalue`](@ref) if the `model` keyword is not set.

It is an additive transfer model that explicitly accounts for the mutual shielding between the backbone and the
side chain of each residue, and is consistent with experimental denaturation *m*-values for both urea and
protecting osmolytes. The TFE of a protein is computed from its structure with

```math
\text{TFE}^\text{prot} = \sum_{i=1}^{N_r} \left[
\left(\frac{\text{TFE}^{i\text{-}sc}_{aa}}{\text{ASA}^{i\text{-}sc}_{aa}}\right)\text{ASA}^{sc}_{aa} +
\left(\frac{\text{TFE}^\text{bb}}{\text{ASA}^\text{bb}_\text{Gly}}\right)\text{ASA}^{bb}_{aa}
\right]
```

where the sum runs over the ``N_r`` residues, ``\text{ASA}^{sc}_{aa}`` and ``\text{ASA}^{bb}_{aa}`` are the
accessible surface areas of the side chain and backbone of each residue in the structure, and
``\text{TFE}^{i\text{-}sc}_{aa}`` and ``\text{ASA}^{i\text{-}sc}_{aa}`` are the TFE and accessible surface area
of the *isolated* side chain, that is, without the shielding by the backbone. The derivation, the parameters, and
the validation of the model are described in the [reference](@ref accessibility_reference) below.

## Computing *m*-values

The model is available for TMAO, sarcosine, betaine, proline, sorbitol, sucrose, urea, glycerol, and trehalose.
Since it is the default model, the `model` keyword can be omitted:

```@example mvalue
using PDBTools, LazyArtifacts
creamer_model = CreamerDenaturedModel(read_pdb(PDBTools.test_file("structure.pdb"), "protein"))
m = mvalue(creamer_model, "urea")
```

It can also be set explicitly, with `model=Accessibility`:

```@example mvalue
m = mvalue(creamer_model, "tmao"; model=Accessibility)
```

For protecting osmolytes, `Accessibility` predicts total *m*-values similar to those of `AutonBolen`, but with
a different partition: for strong protectants (TMAO, sarcosine, sucrose, trehalose, and sorbitol) the side chains
also contribute to the stabilization, with contributions that can be comparable to, or greater than, those of
the backbone.
For weaker protectants (proline, betaine, and glycerol), the backbone and side-chain contributions partially
cancel. For urea, the model recovers the balanced backbone and side-chain contributions of `MoeserHorinek`.

## [Reference](@id accessibility_reference)

If you use this model, please cite:

- A. F. Pereira, J. O. Araújo, W. A. Tárraga, and L. Martínez, **Extending the osmophobic effect to protein side chains with a physical transfer model across osmolyte classes**, *Protein Science* 36, e70903, 2027. [[Full Text]](https://doi.org/10.1002/pro.70903)
