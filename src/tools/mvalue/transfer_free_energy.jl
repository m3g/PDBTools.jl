export TransferFreeEnergy, transfer_free_energy

struct TransferFreeEnergy{T}
    nresidues::Int
    tot::Float32
    bb::Float32
    sc::Float32
    residue_contributions_bb::Vector{Float32}
    residue_contributions_sc::Vector{Float32}
    cosolvent::String
end
function Base.show(io::IO, ::MIME"text/plain", t::TransferFreeEnergy)
    print(io, chomp("""
    $(typeof(t)) - $(t.nresidues) residues to 1M \"$(t.cosolvent)\".
        Total transfer free energy: $(t.tot) kcal mol⁻¹
        Backbone contributions: $(t.bb) kcal mol⁻¹
        Side-chain contributions: $(t.sc) kcal mol⁻¹
    """))
end

import Base: *, +, -

"""
    *(alpha::Real, t::TransferFreeEnergy)

Scales a `TransferFreeEnergy` (total, backbone, side-chain, and per-residue contributions)
by `alpha`, keeping the same model type and cosolvent.

"""
function *(alpha::Real, t::TransferFreeEnergy{T}) where {T}
    return TransferFreeEnergy{T}(
        t.nresidues,
        alpha * t.tot,
        alpha * t.bb,
        alpha * t.sc,
        alpha * t.residue_contributions_bb,
        alpha * t.residue_contributions_sc,
        t.cosolvent,
    )
end

"""
    +(t1::TransferFreeEnergy, t2::TransferFreeEnergy)

Adds two `TransferFreeEnergy` objects computed for the same model and cosolvent,
element-wise (total, backbone, side-chain, and per-residue contributions). Throws an
`ArgumentError` if `t1` and `t2` have different numbers of residues or cosolvents.

"""
function +(t1::TransferFreeEnergy{T}, t2::TransferFreeEnergy{T}) where {T}
    if t1.nresidues != t2.nresidues
        throw(ArgumentError("""\n
            The number of residues of the added TransferFreeEnergy objects differ:
            $(t1.nresidues) vs $(t2.nresidues).

        """))
    end
    if t1.cosolvent != t2.cosolvent
        throw(ArgumentError("""\n
            The cosolvents of the added TransferFreeEnergy objects differ:
            "$(t1.cosolvent)" vs "$(t2.cosolvent)".

        """))
    end
    return TransferFreeEnergy{T}(
        t1.nresidues,
        t1.tot + t2.tot,
        t1.bb + t2.bb,
        t1.sc + t2.sc,
        t1.residue_contributions_bb .+ t2.residue_contributions_bb,
        t1.residue_contributions_sc .+ t2.residue_contributions_sc,
        t1.cosolvent,
    )
end

"""
    -(t1::TransferFreeEnergy, t2::TransferFreeEnergy)

Subtracts two `TransferFreeEnergy` objects computed for the same model and cosolvent
(equivalent to `t1 + (-1)*t2`).

"""
-(t1::TransferFreeEnergy, t2::TransferFreeEnergy) = t1 + (-1 * t2)

#
# MTRecord was parameterized against, and expects, Richards united-atom radii (to match
# SurfaceRacer, which was used to compute its ASA reference values); every other model
# was parameterized with, and expects, Creamer united-atom radii.
#
_radii_of_model(::Type{MTRecord}) = RichardsUnitedAtomRadii
_radii_of_model(::Type{<:MValueModel}) = CreamerUnitedAtomRadii

"""
    transfer_free_energy(atoms::AbstractVector{<:PDBTools.Atom}, cosolvent::AbstractString; kargs...)

Calculates the transfer free energy (in 1M solution, in `kcal/mol`) using the Tanford transfer model,
with the `Accessibility` model [1] (default), or as implemented by Moeser and Horinek [2] or by Auton and Bolen [3,4].

# Positional Arguments

- `atoms`:: Atoms of the system (a vector of PDBTools.Atom objects)
- `cosolvent::AbstractString`: The cosolvent to consider. 

$(_available_cosolvents())

# Keyword Arguments (optional)

- `model::Type{<:MValueModel}=Accessibility`: The model to use for the calculation. 
- `sel::Union{String,Function}=all`: Selection of atoms to consider in the calculation. Can be a selection string or a function that takes an `Atom` and returns a `Bool`.
- `backbone::Function = PDBTools.isbackbone`: Function to identify backbone atoms.
- `sidechain::Function = PDBTools.issidechain`: Function to identify side chain atoms.
- `parallel:Bool = true`: Set parallelization, requires starting Julia multithreaded.
- `unitcell=false`: `false`: no periodic boundary conditions; `true`: use the unit cell of the [`Structure`](@ref);
  or a [`UnitCell`](@ref).
- `exclude_cavities::Union{Nothing,Bool}=nothing`: forwarded to `sasa_particles`; excludes
  surface dots that sit in a solvent-sealed interior cavity (see [Excluding solvent-sealed
  cavities](@ref)). Defaults to `true` for `model=MTRecord` and to `false` for every other
  model (not validated for those).
- `cavity_dot_cutoff::Union{Nothing,Real}=nothing`: forwarded to `sasa_particles`; only has
  an effect when `exclude_cavities=true`.
- `radii_set::Union{Nothing,Symbol}=nothing`: only meaningful for `model=MTRecord` (defaults
  to `:set1` there); passing it for any other model throws an `ArgumentError`.

# Returns

A `TransferFreeEnergy` object, with fields:

- `ntatoms::Int`: Number of atoms considered.
- `tot::Float32`: Total m-value (kcal/mol/M).
- `bb::Float32`: Backbone contribution to the m-value (kcal/mol/M).
- `sc::Float32`: Side chain contribution to the m-value (kcal/mol/M).
- `residue_contributions_bb::Vector{Float32}`: Backbone contributions of each residue to the m-value.
- `residue_contributions_sc::Vector{Float32}`: Side-chain contributions of each residue to the m-value.
- `cosolvent::String`: The cosolvent considered.

## Example

```julia
using PDBTools
prot = read_pdb("native.pdb")
transfer_free_energy(prot, "urea")
```
## References

1. https://doi.org/10.1002/pro.70903
2. https://doi.org/10.1021/jp409934q
3. https://doi.org/10.1016/s0076-6879(07)28023-1
4. https://www.pnas.org/doi/10.1073/pnas.0706251104

"""
function transfer_free_energy(
    atoms::AbstractVector{<:Atom},
    cosolvent::AbstractString;
    model::Type{<:MValueModel}=Accessibility,
    backbone::F1=isbackbone,
    sel::Union{String,Function}=all,
    sidechain::F2=issidechain,
    parallel::Bool=true,
    unitcell::Union{Bool,UnitCell}=false,
    radii_set::Union{Nothing,Symbol}=nothing,
    exclude_cavities::Union{Nothing,Bool}=nothing,
    cavity_dot_cutoff::Union{Nothing,Real}=nothing,
) where {F1<:Function,F2<:Function}
    if model == MTRecord
        # Delegate entirely to the MTRecord-specific method: it is the one that knows
        # the model's own defaults (radii_set=:set1, exclude_cavities=true) and how to
        # handle exclude_cavities together with unitcell; duplicating that logic here
        # would risk the two entry points silently drifting apart.
        return transfer_free_energy(
            MTRecord, atoms, cosolvent;
            backbone, sel, sidechain, parallel, unitcell,
            radii_set=something(radii_set, :set1),
            exclude_cavities, cavity_dot_cutoff,
        )
    else
        if !isnothing(radii_set)
            throw(ArgumentError("radii_set is only meaningful for model=MTRecord (got model=$model)."))
        end
        sasa_ats = sasa_particles(
            _radii_of_model(model), atoms;
            unitcell, exclude_cavities=something(exclude_cavities, false), cavity_dot_cutoff,
        )
        return transfer_free_energy(
            sasa_ats, cosolvent;
            model, backbone, sel, sidechain, parallel
        )
    end
end

function transfer_free_energy(sasa_ats::SASA{T1}, cosolvent; kargs...) where {T1}
    model = get(kargs, :model, Accessibility)
    expected = nameof(_radii_of_model(model))
    throw(ArgumentError("""\n
        To compute transfer free energies with the $(modelname(model)) model, the SASA computation
        must use $expected. For example, use:

            s = sasa_particles($expected, atoms)

        (every model requires CreamerUnitedAtomRadii, except MTRecord, which requires
        RichardsUnitedAtomRadii.)

        Got atomic radii type: $(nameof(T1))

    """))
end

"""
    transfer_free_energy(
        sasa_ats::SASA{CreamerUnitedAtomRadii},
        cosolvent::AbstractString;
        model::Type{<:MValueModel}=Accessibility,
        backbone::F1=isbackbone,
        sel::Union{String,Function}=all,
        sidechain::F2=issidechain,
        parallel::Bool=true,
    )
    

Compute transfer free energies from precomputed solvent accessible surface areas. The SASAs must
have been computed with `CreamerUnitedAtomRadii` radii.

"""
function transfer_free_energy(
    sasa_ats::SASA{CreamerUnitedAtomRadii},
    cosolvent::AbstractString;
    model::Type{<:MValueModel}=Accessibility,
    backbone::F1=isbackbone,
    sel::Union{String,Function}=all,
    sidechain::F2=issidechain,
    parallel::Bool=true,
) where {F1,F2}
    if model == MTRecord
        return transfer_free_energy(
            MTRecord,
            sasa_ats,
            cosolvent;
            backbone,
            sel,
            sidechain,
            parallel,
        )
    end

    selector = Select(sel)
    residues = collect(eachresidue(select(sasa_ats.particles, selector)))
    cosolvent = lowercase(cosolvent)
    residue_contributions_bb = zeros(Float32, length(residues))
    residue_contributions_sc = zeros(Float32, length(residues))
    nchunks = parallel ? Threads.nthreads() : 1
    @sync for inds_chunk in ChunkSplitters.index_chunks(residues; n=nchunks)
        Threads.@spawn for iresidue in inds_chunk
            sel_at_bb = _AtomSelector(at -> backbone(at) & selector(at))
            sel_at_sc = _AtomSelector(at -> sidechain(at) & selector(at))
            res = residues[iresidue]
            rtype = threeletter(resname(res)) # convert non-standard residue names in types (e. g. HSD -> HIS)
            sel_at_sc.residue[] = res
            sel_at_bb.residue[] = res
            bb_res = sasa(sasa_ats, sel_at_bb) 
            sc_res = sasa(sasa_ats, sel_at_sc)
            bb_type, sc_type = tfe_asa(model, cosolvent, rtype)
            residue_contributions_bb[iresidue] = bb_type * bb_res
            residue_contributions_sc[iresidue] = sc_type * sc_res
        end
    end
    bb = sum(residue_contributions_bb)
    sc = sum(residue_contributions_sc)
    tot = bb + sc
    return TransferFreeEnergy{model}(length(residues), tot, bb, sc, residue_contributions_bb, residue_contributions_sc, cosolvent)
end

"""
    save(filename::AbstractString, tfe::TransferFreeEnergy)

Save `TransferFreeEnergy` object data to `filename` (json format). 
Load with `load(TransferFreeEnergy, filename)`.

"""
function save(filename::AbstractString, tfe::TransferFreeEnergy{T}) where {T<:MValueModel}
    data = Dict(
        "model" => modelname(T),
        "nresidues" => tfe.nresidues,
        "tot" => tfe.tot,
        "bb" => tfe.bb,
        "sc" => tfe.sc,
        "residue_contributions_bb" => tfe.residue_contributions_bb,
        "residue_contributions_sc" => tfe.residue_contributions_sc,
        "cosolvent" => tfe.cosolvent,
    )
    open(expanduser(filename), "w") do io
        JSON.print(io, data)
    end
    return filename
end

"""
    load(TransferFreeEnergy, filename::AbstractString)

Creates a `TransferFreeEnergy` object from the data saved to `filename`, with the 
`save(filename, tfe)` function.

"""
function load(::Type{TransferFreeEnergy}, filename::AbstractString)
    data = open(expanduser(filename), "r") do io
        JSON.parse(io)
    end
    required_keys = (
        "model",
        "nresidues",
        "tot",
        "bb",
        "sc",
        "residue_contributions_bb",
        "residue_contributions_sc",
        "cosolvent",
    )
    for k in required_keys
        haskey(data, k) || throw(ArgumentError("Invalid TransferFreeEnergy file: missing key \"$k\"."))
    end
    T = _model_type(String(data["model"]))
    return TransferFreeEnergy{T}(
        Int(data["nresidues"]),
        Float32(data["tot"]),
        Float32(data["bb"]),
        Float32(data["sc"]),
        Float32.(data["residue_contributions_bb"]),
        Float32.(data["residue_contributions_sc"]),
        String(data["cosolvent"]),
    )
end