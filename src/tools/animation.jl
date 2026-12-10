export animation

"""
    animation(frames::AbstractVector; kwargs...)

Animation of a sequence of plots, one for each element of `frames`, with the same color
scale in all frames. Each element is a result that can be plotted, for example a
[`SecondaryStructureDiagram`](@ref) computed with different values (or from different
snapshots of a trajectory).

!!! note
    This function requires a Makie backend, e.g. `using GLMakie` or `using CairoMakie`.

What is returned depends on the Makie backend:

- With an interactive backend (`GLMakie`, `WGLMakie`): a `Makie.Figure`, with a slider
  that selects the frame shown.
- With other backends (`CairoMakie`): a `Makie.VideoStream`, that is displayed as a video
  (e.g. in VS Code or Jupyter), and saved with `save`:
  `CairoMakie.save("animation.mp4", animation(frames))` (or `.gif`, `.webm`, `.mkv`).

# Keyword arguments
- `color_normalization = :global`: `:global` uses the same color scale (computed with the
  values of all frames) in all frames, such that the colors of different frames can be
  compared; `:frame` computes the color scale of each frame separately, as in a plot of
  that frame alone.
- `frame_labels = nothing`: labels of the frames, shown above the plot (one per frame,
  e.g. times). By default, the frames are labeled `"Frame i"`. Use `frame_labels = false`
  to omit the labels.
- `interactive = nothing`: `true` returns the figure with the slider, and `false` the
  video, independently of the backend. By default, the figure with the slider is returned
  with `GLMakie` and `WGLMakie`.
- `framerate = 10`: frames per second of the video.

The other keyword arguments are those of the plot of the elements of `frames`
(`plot(::SecondaryStructureDiagram)`, `plot(::HelicalWheel)` or
`heatmap(::HammerAitoffMap)`), and are used in all frames. The color limits given
(`color_limit` or `clims`) apply to all frames. With `color_normalization = :global`, the
normalizations of the values (`normalize_per_chain` of the secondary structure diagrams,
`normalize` of the helical wheels) use the values of all frames.

Supported types: [`SecondaryStructureDiagram`](@ref), [`HelicalWheel`](@ref) and
[`HammerAitoffMap`](@ref).

# Example

```julia-repl
julia> using PDBTools, LazyArtifacts, CairoMakie

julia> atoms = read_pdb(PDBTools.test_file("structure.pdb"), "protein");

julia> nres = length(eachresidue(atoms));

julia> frames = [secondary_structure_diagram(atoms, [sin(i / 10 + t) for i in 1:nres]) for t in 0:0.2:2π];

julia> vs = animation(frames; colorbar_title = "sin");

julia> CairoMakie.save("animation.mp4", vs)
```

With `GLMakie`, the same call returns a figure, in which the frame is chosen with a slider.

"""
function animation end
