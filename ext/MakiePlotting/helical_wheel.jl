#
# Helical wheels: plot(::HelicalWheel)
#

# Color of a text label drawn over a marker of color `c`: white for dark colors, black for
# light ones (relative luminance of the color).
function _label_color(c)
    c = Makie.to_color(c)
    return 0.299 * c.r + 0.587 * c.g + 0.114 * c.b < 0.5 ? :white : :black
end

"""
    plot(wheel::HelicalWheel; kwargs...)

Plot a helical wheel, as computed by [`helical_wheel`](@ref), with each residue colored
by its value. Returns a `Makie.Figure`.

!!! note
    This function requires a Makie backend, e.g. `using CairoMakie`.

# Keyword arguments
- `normalize = true`: apply min-max normalization of the values to `[0, 1]`.
- `colormap = :tempo`: color map of the values.
- `clims = nothing`: fixed limits of the color scale, e.g. `(0, 1)`.
  Use (with `normalize = false`) to compare several helices on the same scale.
- `show_moment = true`: draw the arrow of the hydrophobic moment.
- `residue_numbers = :default`: residue numbers shown next to the residues: `:default` (the
  first and last residues), `:all` or `:none`.
- `label_position = :subscript`: position of the residue numbers, drawn in small circles
  with the background color of the plot: `:subscript` (lower right of the marker),
  `:superscript` (upper right of the marker) or `:radial` (along the radial direction;
  outward on the outer ring and inward on the inner rings).
- `colorbar = true`, `colorbar_title = ""`, `title = ""`: color bar and title of the plot.
- `size = (500, 420)`, `font = nothing`, `fontsize = 14`: size of the figure, font
  (default: New Computer Modern, distributed with Makie) and font size.

The residues are placed at 100° from each other; after 18 residues (5 turns) a new ring
starts, with a larger radius. The wheel is rotated such that the hydrophobic moment points
down. By default, the first and last residues are labeled with their residue numbers.

# Example

```julia-repl
julia> using PDBTools, CairoMakie

julia> wheel = helical_wheel("LKKLLKLLKKLLKL", rand(14));

julia> plot(wheel; colorbar_title = "property")
```
"""
function Makie.plot(wheel::HelicalWheel; size = (500, 420), font = nothing, fontsize = 14, kwargs...)
    fig = _figure(; size, font, fontsize)
    Makie.plot(fig[1, 1], wheel; kwargs...)
    return fig
end

function Makie.plot(gp::GridPos, wheel::HelicalWheel; kwargs...)
    gl = GridLayout(gp)
    _draw_wheel!(gl, wheel; kwargs...)
    return gl
end

# Draws the wheel and its color bar into the layout `gl`. Returns the axis and the plot
# of the markers of the residues.
function _draw_wheel!(gl::GridLayout, wheel::HelicalWheel;
    colorbar::Bool = true,
    colorbar_title::AbstractString = "",
    title::AbstractString = "",
    kwargs...,
)
    ax = Axis(gl[1, 1]; title, aspect = DataAspect())
    hidedecorations!(ax)
    plt = Makie.plot!(ax, wheel; kwargs...)
    colorbar && Colorbar(gl[1, 2], plt; label = colorbar_title)
    return ax, plt
end

# Values of the colors of the residues (optionally normalized to [0, 1]), and limits of the
# color scale: if all values are equal, the limits are widened, such that the markers
# have the color of the center of the scale.
function _wheel_weights(wheel::HelicalWheel; normalize::Bool = true, clims = nothing, _...)
    weights = copy(wheel.values)
    if normalize
        min_w, max_w = extrema(weights)
        weights = (weights .- min_w) ./ (max_w - min_w + 1e-9)
    end
    lo, hi = isnothing(clims) ? extrema(weights) : clims
    if lo == hi
        lo, hi = lo - 0.5, hi + 0.5
    end
    return weights, (lo, hi)
end

# Colors of the labels of the residues: white on dark markers, black on light ones. The
# color of each marker is that of its value in the color gradient, within the limits.
_wheel_label_colors(weights, gradient, (lo, hi)) =
    [_label_color(gradient[clamp((w - lo) / (hi - lo), 0, 1)]) for w in weights]

# Offsets (in pixels) of the circles with the residue numbers relative to the centers of
# the markers of the residues. Each circle is placed along a direction, with its border at
# `gap` pixels from the border of the marker (radius `marker_radius`); a negative `gap`
# overlaps them. The direction depends on `label_position`:
# - :subscript: lower right of the marker (diagonal);
# - :superscript: upper right of the marker (diagonal);
# - :radial: along the radial direction, outward on the outer ring and inward on the
#   inner rings.
function _badge_offsets(label_position, x, y, radii, ib, diameters;
    marker_radius = 14.0f0, gap = -5.5f0,
)
    outer_radius = maximum(radii)
    return map(zip(ib, diameters)) do (i, d)
        u = if label_position == :subscript
            Vec2f(1, -1) / sqrt(2.0f0)
        elseif label_position == :superscript
            Vec2f(1, 1) / sqrt(2.0f0)
        else # :radial
            r = hypot(x[i], y[i])
            v = Vec2f(x[i] / r, y[i] / r)
            radii[i] == outer_radius ? v : -v
        end
        u * (marker_radius + gap + d / 2)
    end
end

function Makie.plot!(ax::Axis, wheel::HelicalWheel;
    normalize::Bool = true,
    colormap = :tempo,
    clims = nothing,
    show_moment::Bool = true,
    residue_numbers::Symbol = :default,
    label_position::Symbol = :subscript,
)
    residue_numbers in (:default, :all, :none) || throw(ArgumentError(
        "residue_numbers must be :default, :all or :none, got :$residue_numbers"))
    label_position in (:subscript, :superscript, :radial) || throw(ArgumentError(
        "label_position must be :subscript, :superscript or :radial, got :$label_position"))
    seq = collect(wheel.sequence)
    n = length(seq)
    μx, μy = wheel.μx, wheel.μy

    # Values (with the optional min-max normalization) and limits of the color scale, used
    # both for the markers and for the colors of their labels
    weights, (lo, hi) = _wheel_weights(wheel; normalize, clims)

    # Geometry: 100° per residue; new ring every 18 residues (5 turns)
    turn_residues = 18
    radius_step = 0.25
    angles = PDBTools._helical_wheel_angles(n)
    radii = [1 + div(i, turn_residues) * radius_step for i in 0:n-1]

    # Rotate the diagram so that the moment points down
    rotation_angle = atan(μy, μx) + π / 2
    rotated_angles = angles .- rotation_angle
    μx_rot = μx * cos(rotation_angle) + μy * sin(rotation_angle)
    μy_rot = -μx * sin(rotation_angle) + μy * cos(rotation_angle)

    x = cos.(rotated_angles) .* radii
    y = sin.(rotated_angles) .* radii

    gradient = cgrad(colormap)
    lines!(ax, x, y; color = (:gray10, 0.6), linewidth = 1)
    plt = scatter!(ax, x, y;
        color = weights,
        colormap = gradient,
        colorrange = (lo, hi),
        markersize = 28,
        strokewidth = 0.5,
        strokecolor = :gray30,
    )
    # Residue labels: white on dark markers, black on light ones
    label_colors = _wheel_label_colors(weights, gradient, (lo, hi))
    text!(ax, x, y; text = string.(seq), color = label_colors, align = (:center, :center), fontsize = 14)
    if show_moment
        arrows2d!(ax, [Point2f(0, 0)], [Vec2f(μx_rot, μy_rot)]; color = :gray30, shaftwidth = 1.5)
    end

    # Residue numbers in small circles with the background color, next to the markers of
    # the residues, at the position given by `label_position` (see `_badge_offsets`), drawn
    # over the lines of the wheel. The sizes and offsets are in pixels, as the size of the
    # markers.
    if residue_numbers != :none
        ib = residue_numbers == :all ? collect(1:n) : unique([1, n])
        labels = string.(wheel.residue_numbers[ib])
        # width of the number proportional to its number of digits; the diameter of the
        # circle fits the number
        h = 11.0f0
        widths = [4.6f0 * length(l) + 4 for l in labels]
        diameters = [max(w, h) for w in widths]
        badge_offsets = _badge_offsets(label_position, x, y, radii, ib, diameters)
        scatter!(ax, x[ib], y[ib];
            marker = :circle, markersize = diameters,
            marker_offset = badge_offsets,
            color = ax.backgroundcolor, strokewidth = 0,
        )
        text!(ax, x[ib], y[ib];
            text = labels, offset = badge_offsets, color = :gray10, align = (:center, :center), fontsize = 7)
    end

    lim = maximum(radii) + 0.4
    limits!(ax, -lim, lim, -lim, lim)
    return plt
end

#
# Animations of helical wheels (see animation.jl)
#
function _animation_setup(frames::AbstractVector{<:HelicalWheel}, color_normalization::Symbol;
    normalize::Bool = true,
    clims = nothing,
    kwargs...,
)
    color_normalization == :frame && return frames, (; normalize, clims, kwargs...)
    # Same color scale in all frames: the min-max normalization uses the minimum and
    # maximum of all frames, and the limits are those of the values of all frames.
    if normalize
        min_w, max_w = extrema(Iterators.flatten(w.values for w in frames))
        frames = map(frames) do w
            HelicalWheel(w.sequence, (w.values .- min_w) ./ (max_w - min_w + 1e-9), w.residue_numbers,
                w.mean_hydrophobicity, w.μ, w.μx, w.μy)
        end
    end
    clims = isnothing(clims) ? extrema(Iterators.flatten(w.values for w in frames)) : clims
    return frames, (; normalize = false, clims, kwargs...)
end

function _animation_figure(::HelicalWheel; size = (500, 420), font = nothing, fontsize = 14, kwargs...)
    return _figure(; size, font, fontsize), false, (; kwargs...)
end

# Draws the frame, and returns what is needed to update its colors in place
function _draw_frame!(gl::GridLayout, wheel::HelicalWheel; colormap = :tempo, kwargs...)
    ax, markers = _draw_wheel!(gl, wheel; colormap, kwargs...)
    _, limits = _wheel_weights(wheel; kwargs...)
    labels = first(filter(p -> p isa Makie.Text, ax.scene.plots)) # residue names
    return (; sequence = wheel.sequence, residue_numbers = wheel.residue_numbers, limits,
        gradient = cgrad(colormap), markers, labels)
end

# If the helix and the limits of the color scale are those of the frame drawn, only the
# colors of the residues and of their labels are updated
function _update_frame!(drawn, wheel::HelicalWheel; normalize::Bool = true, clims = nothing, _...)
    (wheel.sequence == drawn.sequence && wheel.residue_numbers == drawn.residue_numbers) || return false
    weights, limits = _wheel_weights(wheel; normalize, clims)
    limits == drawn.limits || return false
    drawn.markers.color = weights
    drawn.labels.color = _wheel_label_colors(weights, drawn.gradient, limits)
    return true
end

@testitem "plot(::HelicalWheel)" begin
    using PDBTools, LazyArtifacts
    import CairoMakie

    seq = "LKKLLKLLKKLLKL"
    n = length(seq)
    fig = CairoMakie.plot(helical_wheel(seq, collect(1.0:n)); colorbar_title = "CN")
    @test fig isa CairoMakie.Figure
    tmpfile = tempname() * ".png"
    CairoMakie.save(tmpfile, fig)
    @test isfile(tmpfile)
    # more than 18 residues (second ring), fixed color limits, no arrow, no color bar
    fig = CairoMakie.plot(helical_wheel(repeat(seq, 2), rand(2n)); normalize = false, clims = (0, 1),
        show_moment = false, colorbar = false, size = (400, 400))
    @test Tuple(fig.scene.viewport[].widths) == (400, 400)
    # all values equal (e.g. zero B-factors), with and without normalization
    @test CairoMakie.plot(helical_wheel(seq, zeros(n))) isa CairoMakie.Figure
    @test CairoMakie.plot(helical_wheel(seq, zeros(n)); normalize = false) isa CairoMakie.Figure
    # residue numbers: first and last (default), all or none
    for residue_numbers in (:default, :all, :none)
        @test CairoMakie.plot(helical_wheel(seq, rand(n)); residue_numbers) isa CairoMakie.Figure
    end
    @test_throws ArgumentError CairoMakie.plot(helical_wheel(seq, rand(n)); residue_numbers = :first)
    # positions of the residue numbers, with three rings (54 residues)
    for label_position in (:subscript, :superscript, :radial)
        @test CairoMakie.plot(helical_wheel(repeat(seq, 4)[1:54], rand(54)); residue_numbers = :all, label_position) isa CairoMakie.Figure
    end
    @test_throws ArgumentError CairoMakie.plot(helical_wheel(seq, rand(n)); label_position = :left)
    # labels are white on dark markers and black on light ones
    label_color = Base.get_extension(PDBTools, :MakiePlotting)._label_color
    gradient = CairoMakie.cgrad(:tempo)
    @test label_color(gradient[0.0]) == :black
    @test label_color(gradient[1.0]) == :white
    @test label_color(:black) == :white
    @test label_color(:white) == :black

    # from a selection of atoms
    pdb = read_pdb(PDBTools.test_file("structure.pdb"), "protein")
    atoms = select(pdb, at -> resnum(at) <= 18)
    @test CairoMakie.plot(helical_wheel(atoms); colorbar_title = "B-factor") isa CairoMakie.Figure
    # into a position of a figure, and into an axis
    fig = CairoMakie.Figure()
    @test CairoMakie.plot(fig[1, 1], helical_wheel(atoms)) isa CairoMakie.GridLayout
    @test CairoMakie.plot!(CairoMakie.Axis(fig[1, 2]), helical_wheel(atoms)) isa CairoMakie.AbstractPlot
end

@testitem "animation(::Vector{HelicalWheel})" begin
    using PDBTools
    import CairoMakie
    ext = Base.get_extension(PDBTools, :MakiePlotting)
    seq = "LKKLLKLLKKLLKL"
    n = length(seq)
    frames = [helical_wheel(seq, k .* collect(1.0:n)) for k in (1, 2)]

    # global color scale: normalization with the minimum and maximum of all frames
    fs, kw = ext._animation_setup(frames, :global)
    @test !kw.normalize
    @test minimum(fs[1].values) ≈ 0 atol = 1e-8
    @test maximum(fs[2].values) ≈ 1 atol = 1e-8
    @test maximum(fs[1].values) ≈ (n - 1) / (2n - 1) atol = 1e-8
    @test kw.clims == extrema(vcat(fs[1].values, fs[2].values))
    @test fs[1].μ == frames[1].μ
    _, kw = ext._animation_setup(frames, :global; normalize = false)
    @test kw.clims == (1.0, 2.0 * n)
    _, kw = ext._animation_setup(frames, :global; normalize = false, clims = (0, 5))
    @test kw.clims == (0, 5)
    fs, kw = ext._animation_setup(frames, :frame)
    @test fs === frames && kw.normalize && isnothing(kw.clims)

    @test animation(frames; colorbar_title = "value") isa CairoMakie.Makie.VideoStream
    # slider: with the same color scale in both frames (global, or given limits), only the
    # colors are updated (same axis); otherwise, the frame is drawn again
    for (kw, same_axis) in (
        ((; color_normalization = :global), true),
        ((; color_normalization = :frame, normalize = false, clims = (0, 2n)), true),
        ((; color_normalization = :frame, normalize = false), false),
    )
        fig = animation(frames; interactive = true, kw...)
        ax = only(filter(b -> b isa CairoMakie.Axis, fig.content))
        c1 = copy(ax.scene.plots[2].color[])
        CairoMakie.set_close_to!(only(filter(b -> b isa CairoMakie.Slider, fig.content)), 2)
        ax2 = only(filter(b -> b isa CairoMakie.Axis, fig.content))
        @test (ax2 === ax) == same_axis
        @test ax2.scene.plots[2].color[] != c1
    end
    # different helices: drawn again
    fig = animation([frames[1], helical_wheel(reverse(seq), collect(1.0:n))]; interactive = true)
    ax = only(filter(b -> b isa CairoMakie.Axis, fig.content))
    CairoMakie.set_close_to!(only(filter(b -> b isa CairoMakie.Slider, fig.content)), 2)
    @test only(filter(b -> b isa CairoMakie.Axis, fig.content)) !== ax
    @test_throws ArgumentError animation(frames; residue_numbers = :first)
end
