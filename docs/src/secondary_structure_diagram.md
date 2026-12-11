```@meta
CollapsedDocStrings = true
```

# Secondary structure diagrams

A secondary structure diagram shows the secondary structure of each residue along the
sequence, with each residue colored by a value: helices as ribbons, β strands as arrows
and loops as thin bars. [`secondary_structure_diagram`](@ref) computes the secondary structure and the
values of the residues, and the resulting [`SecondaryStructureDiagram`](@ref) is plotted with `plot`
(a Makie backend must be loaded, e.g. `using CairoMakie`).

## Coloring by a property of the atoms

By default, the residues are colored by the mean B-factor of their atoms (in this test
structure, the B-factors grow from the core to the surface of the protein):

```@example ss-diagram
using PDBTools, LazyArtifacts, CairoMakie
atoms = read_pdb(PDBTools.test_file("structure.pdb"), "protein")
d = secondary_structure_diagram(atoms)
```

```@example ss-diagram
plot(d; colorbar_title = "B-factor")
```

The secondary structure is computed with DSSP (`ss_method = :dssp`, default), STRIDE
(`ss_method = :stride`) or, for SIRAH coarse-grained structures, `ss_method = :sirah`. Helices shorter than 4 residues and strands shorter than 3
residues are drawn as loops. Each row has up to 50 residues (`residues_per_row = 50`), and
each chain starts a new row, labeled on the left (`chain_new_row = true`). The height of the
drawing area of each row is 60 pt; use a smaller `row_height` for thinner diagrams:

```@example ss-diagram
plot(d; residues_per_row = 35, row_height = 25, colorbar_title = "B-factor")
```

The value of each residue is computed from a per-atom property (`property`, by default the
`beta` field of the atoms), combined for each residue by `aggregate`, as
`aggregate(property, residue)`:

- the mean (default): for intensive properties, such as B-factors or RMSF;
- `aggregate = sum`: for additive per-atom values, such as atomic contributions to a
  coordination number from [ComplexMixtures.jl](https://github.com/m3g/ComplexMixtures.jl).

`property` can be any function of the atom. Here, each residue is colored by the mean
distance of its atoms to the center of mass:

```@example ss-diagram
c = center_of_mass(atoms)
distance_to_center(at) = sqrt((at.x - c[1])^2 + (at.y - c[2])^2 + (at.z - c[3])^2)
plot(secondary_structure_diagram(atoms; property = distance_to_center); colorbar_title = "distance to center (Å)")
```

## Coloring by custom values

The values can also be given directly, one per residue, in the order of
`eachresidue(atoms)`:

```@example ss-diagram
nres = length(eachresidue(atoms))
values = [sin(i / 10) for i in 1:nres]
plot(secondary_structure_diagram(atoms, values); colorbar_title = "sin of residue index")
```

## Using a precomputed secondary structure

To avoid computing the secondary structure again, the output of 
[`secondary_structure`](@ref) can be given directly. Without values, the residues are
colored by their secondary structure class, following the "Structure" coloring of VMD
(alpha helix purple, 3-10 helix blue, π helix red, β strand yellow, β bridge tan, turn
cyan, and loop or coil white), with a legend below the rows:

```@example ss-diagram
ss = secondary_structure(atoms)
plot(secondary_structure_diagram(ss))
```

The colors are set with `ss_colors`: a `Dict` replaces the colors of the given classes
(e.g. `ss_colors = Dict("H" => :red, "E" => :blue)`), and a single color (e.g.
`ss_colors = :grey85`) is used for all residues. The same diagram, without values, is obtained
from the atoms with `property = nothing`, e.g. `secondary_structure_diagram(atoms; property = nothing)`. The legend is removed with `legend = false`.

The values are then given as a second argument, one per element of the output of 
`secondary_structure`, which has one element per protein residue (residues that DSSP
or STRIDE cannot classify, e.g. with missing backbone atoms, are assigned as loop or coil):

```@example ss-diagram
values = [sum(beta, r) / length(r) for r in eachresidue(atoms)]
plot(secondary_structure_diagram(ss, values); colorbar_title = "B-factor")
```

## Saving

The figure has a fixed layout (by default, rows of 50 residues, ≈ 24 cm wide, and a 12 pt font), so
that all diagrams come out identical. To keep the sizes in typographic points, save it as
SVG with CairoMakie and `pt_per_unit = 1` (with another backend, call 
`CairoMakie.activate!()` before saving). With `pt_per_unit = 2/3`, the figure has the width
of a full page (≈ 16 cm), with an 8 pt font:

```julia
fig = plot(d; colorbar_title = "B-factor")
CairoMakie.save("diagram.svg", fig; pt_per_unit = 1) # `save` is also exported by PDBTools
CairoMakie.save("diagram_page_width.svg", fig; pt_per_unit = 2/3)
```

The background is white by default; use `background_color = :transparent` for a
transparent background.

To set the size of the figure, use `size = (width, height)` (in pt). The rows are then
stretched to fill the figure, and the font size is kept:

```julia
fig = plot(d; size = (800, 600))
```

## Color scale

When some values are negative, the color scale is symmetric around zero and uses a
diverging color map (`:balance`); otherwise it goes from zero to the maximum and uses a
sequential color map (`:tempo`). This can be changed with `range_mode`
(`:auto`, `:symmetric` or `:positive`) and `colormap`.

The keyword `color_scale` defines how the values are mapped to colors:

- `:robust` (default): linear, with the upper limit at the 99% quantile of the absolute
  values (`clip_quantile`), so that a few extreme residues do not wash out the others;
- `:linear`: linear, with the upper limit at the maximum absolute value;
- `:asinh`: linear for small values and logarithmic for large ones, for values that
  span several orders of magnitude.

To compare several structures on the same scale, fix the limit (and, for `:asinh`, the
scale) in the units of the values, with the same values in all figures:

```julia
fig1 = plot(secondary_structure_diagram(atoms1, values1); color_limit = 2.0)
fig2 = plot(secondary_structure_diagram(atoms2, values2); color_limit = 2.0)
```

With `normalize_per_chain = true`, the values of each chain are divided by the maximum
absolute value of that chain.

## Animations

A vector of diagrams, for example with values that change along a simulation, is animated
with [`animation`](@ref). All frames share the same color scale (`color_normalization = :global`),
computed from the values of all frames, such that the colors of different frames can be
compared; with `color_normalization = :frame`, each frame has its own color scale.

With CairoMakie, `animation` returns a video, which is saved with `CairoMakie.save`, as MP4
or GIF. Here, a wave travels along the sequence, and the frames are labeled by the phase of
the wave (the secondary structure, `ss`, is computed only once):

```@example ss-diagram
phases = range(0, 2π; length = 25)[1:end-1]
frames = [secondary_structure_diagram(ss, [sin(i / 10 - t) for i in 1:nres]) for t in phases]
video = animation(frames;
    frame_labels = ["phase = $(round(t; digits = 2))" for t in phases],
    framerate = 6,
    colorbar_title = "value",
)
CairoMakie.save("ss_animation.mp4", video)
nothing # hide
```

```@raw html
<video src="../ss_animation.mp4" width="700" controls autoplay loop muted></video>
```

With an interactive backend (`GLMakie`, or `WGLMakie` in notebooks), the same call returns a
figure with a slider, which selects the frame shown:

```julia
using GLMakie
fig = animation(frames; colorbar_title = "value")
```

The keyword arguments of `plot` (e.g. `colormap`, `color_scale`, `residues_per_row`) are
used in all frames, and the color limits given (e.g. `color_limit`) apply to all frames.

## Reference

```@docs
secondary_structure_diagram
SecondaryStructureDiagram
plot(::SecondaryStructureDiagram)
animation
```
