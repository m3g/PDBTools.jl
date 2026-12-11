#
# Animations: animation(frames), for vectors of plottable results.
#
# Each frame is drawn into the same layout: the content of the previous frame is removed,
# and the next frame is drawn with the same color scale; or, if possible, the previous
# frame is updated in place (e.g. only the colors are changed), which is much faster (for
# the slider). Each supported type implements the methods:
#
# - `_animation_setup(frames, color_normalization; kwargs...)`: returns `(frames, kwargs)`,
#   with the keyword arguments of the plot that fix the same color scale in all frames
#   (for `color_normalization = :global`).
# - `_animation_figure(x; kwargs...)`: returns `(fig, resize, kwargs)`: the figure, whether
#   it must be resized to its content after the first frame, and the keyword arguments
#   of `_draw_frame!`.
# - `_draw_frame!(gl, x; kwargs...)`: draws the frame `x` directly into the layout `gl`
#   (without nested layouts, which are not removed between frames), and returns
#   what `_update_frame!` needs to update it (anything, e.g. the plot objects).
# - `_update_frame!(drawn, x; kwargs...)` (optional): updates the frame drawn (`drawn`, as
#   returned by `_draw_frame!`) to show `x`, if possible, and returns `true`; returns
#   `false` if the frame must be drawn again.
#

# By default, frames are drawn again
_update_frame!(drawn, x; kwargs...) = false

# Backends with which the figure with the slider is returned by default
const INTERACTIVE_BACKENDS = (:GLMakie, :WGLMakie)

_interactive_backend() = nameof(Makie.current_backend()) in INTERACTIVE_BACKENDS

function _animation_setup(frames::AbstractVector, ::Symbol; kwargs...)
    throw(ArgumentError("""\n
        animation is not available for frames of type $(eltype(frames)).
        Supported types: SecondaryStructureDiagram, HelicalWheel, HammerAitoffMap.

    """))
end

function _frame_label_function(frame_labels, n::Int)
    frame_labels === false && return nothing
    isnothing(frame_labels) && return i -> "Frame $i"
    frame_labels isa AbstractVector || throw(ArgumentError(
        "frame_labels must be a vector of labels, nothing or false, got $(typeof(frame_labels))"))
    length(frame_labels) == n || throw(ArgumentError(
        "frame_labels has $(length(frame_labels)) elements, but there are $n frames"))
    return i -> string(frame_labels[i])
end

# Remove the content of the frame drawn in `gl`: the blocks of the figure that are not
# in `keep` (axes, color bars, ...). The frames are drawn directly into `gl`, without
# nested layouts.
function _clear_frame!(fig::Figure, gl::GridLayout, keep)
    for block in filter(b -> !any(k -> k === b, keep), fig.content)
        delete!(block)
    end
    Makie.trim!(gl)
    return gl
end

function PDBTools.animation(frames::AbstractVector;
    color_normalization::Symbol = :global,
    frame_labels = nothing,
    interactive::Union{Nothing,Bool} = nothing,
    framerate::Integer = 10,
    kwargs...,
)
    n = length(frames)
    n > 0 || throw(ArgumentError("frames is empty"))
    color_normalization in (:global, :frame) || throw(ArgumentError(
        "color_normalization must be :global or :frame, got :$color_normalization"))
    framerate > 0 || throw(ArgumentError("framerate must be positive, got $framerate"))
    label = _frame_label_function(frame_labels, n)
    interactive = isnothing(interactive) ? _interactive_backend() : interactive

    # A concrete vector, such that the methods of the type are selected (e.g. from a Vector{Any})
    frames = [x for x in frames]
    frames, kwargs = _animation_setup(frames, color_normalization; kwargs...)
    fig, resize, draw_kwargs = _animation_figure(first(frames); kwargs...)

    # Layout: label of the frame, the plot, and the slider (in the interactive figure)
    row = isnothing(label) ? 1 : 2
    gl = GridLayout(fig[row, 1])
    frame_text = Makie.Observable(isnothing(label) ? "" : label(1))
    isnothing(label) || Makie.Label(fig[1, 1], frame_text; tellwidth = false)
    slider = interactive ? Makie.Slider(fig[row+1, 1]; range = 1:n, startvalue = 1, tellwidth = false) : nothing
    keep = copy(fig.content)

    current = Ref(0)
    drawn = Ref{Any}(nothing)
    function show_frame!(i)
        i == current[] && return
        if current[] == 0 || !_update_frame!(drawn[], frames[i]; draw_kwargs...)
            _clear_frame!(fig, gl, keep)
            drawn[] = _draw_frame!(gl, frames[i]; draw_kwargs...)
        end
        isnothing(label) || (frame_text[] = label(i))
        current[] = i
        return
    end
    show_frame!(1)
    # The size of the figure is set by the first frame, and kept in the others
    resize && resize_to_layout!(fig)

    if interactive
        Makie.on(show_frame!, slider.value)
        return fig
    end
    return Makie.Record(show_frame!, fig, 1:n; framerate)
end

@testitem "animation" begin
    using PDBTools, LazyArtifacts
    import CairoMakie
    atoms = read_pdb(PDBTools.test_file("structure.pdb"), "protein")
    nres = length(eachresidue(atoms))
    frames = [secondary_structure_diagram(atoms, [sin(i / 10 + t) for i in 1:nres]) for t in 0:0.5:2]

    # video, with CairoMakie
    vs = animation(frames; colorbar_title = "sin")
    @test vs isa CairoMakie.Makie.VideoStream
    for ext in (".mp4", ".gif")
        file = tempname() * ext
        CairoMakie.save(file, vs)
        @test filesize(file) > 0
    end
    @test animation(frames; frame_labels = string.(1:5), color_normalization = :frame) isa CairoMakie.Makie.VideoStream
    @test animation(Any[f for f in frames]; frame_labels = false) isa CairoMakie.Makie.VideoStream

    # figure with the slider: the frame changes with the slider, the size is kept
    fig = animation(frames; interactive = true)
    @test fig isa CairoMakie.Figure
    slider = only(filter(b -> b isa CairoMakie.Slider, fig.content))
    label = only(filter(b -> b isa CairoMakie.Label, fig.content))
    nblocks = length(fig.content)
    sz = fig.scene.viewport[].widths
    @test label.text[] == "Frame 1"
    CairoMakie.set_close_to!(slider, 3)
    @test label.text[] == "Frame 3"
    @test length(fig.content) == nblocks
    @test fig.scene.viewport[].widths == sz

    @test_throws ArgumentError animation(frames; color_normalization = :none)
    @test_throws ArgumentError animation(frames; frame_labels = ["a"])
    @test_throws ArgumentError animation(frames; framerate = 0)
    @test_throws ArgumentError animation(typeof(frames)())
    @test_throws ArgumentError animation([1, 2, 3])
    # by default, frames are drawn again (not updated in place)
    @test !Base.get_extension(PDBTools, :MakiePlotting)._update_frame!(nothing, 1)
end
