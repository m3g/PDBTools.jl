import ChunkSplitters

export MValue, mvalue
export MoeserHorinek, AutonBolen, MoeserHorinekApp, MTRecord

abstract type MValueModel end
modelname(m::Type{<:MValueModel}) = replace(string(m), "PDBTools." => "")

# Used to load saved files
function _model_type(s::String)
    s == "AutonBolen" && return AutonBolen
    s == "MoeserHorinek" && return MoeserHorinek
    s == "MoeserHorinekApp" && return MoeserHorinekApp
    s == "Accessibility" && return Accessibility
    s == "MTRecord" && return MTRecord
    throw(ArgumentError("Invalid MValueModel"))
end

include("./creamer.jl")
include("./richards.jl")
include("./models/data.jl")
include("./models/MoeserHorinek.jl")
include("./models/AutonBolen.jl")
include("./models/MoeserHorinekApp.jl")
include("./models/Accessibility.jl")
include("./models/Record.jl")

# Available-cosolvents string for docstring entries:
function _available_cosolvents() 
    s = """ 
    Available models and cosolvents for each model:
    
    """
    s = s * """
        - `$(modelname(Accessibility))`: $(join('"' .* sort!(unique(keys(PDBTools.cosolvent_column_Accessibility)) .* '"'; by=lowercase),", ")) 
    """
    s = s * """
        - `$(modelname(AutonBolen))`: $(join('"' .* sort!(unique(keys(PDBTools.cosolvent_column_AutonBolen)) .* '"'; by=lowercase),", ")) 
    """
    s = s * """
        - `$(modelname(MoeserHorinek))`: $(join('"' .* sort!(unique(keys(PDBTools.cosolvent_column_MoeserHorinek)) .* '"'; by=lowercase),", ")) 
    """
    s = s * """
        - `$(modelname(MoeserHorinekApp))`: $(join('"' .* sort!(unique(keys(PDBTools.cosolvent_column_MoeserHorinekApp)) .* '"'; by=lowercase),", ")) 
    """
    s = s * """
        - `$(modelname(MTRecord))`: $(join('"' .* sort!(unique(keys(PDBTools.cosolvent_column_MTRecord)) .* '"'; by=lowercase),", ")) 
    """

    return s
end

struct MValue{T}
    nresidues::Int
    tot::Float32
    bb::Float32
    sc::Float32
    residue_contributions_bb::Vector{Float32}
    residue_contributions_sc::Vector{Float32}
    cosolvent::String
end
function Base.show(io::IO, ::MIME"text/plain", m::MValue)
    print(io, chomp("""
    $(typeof(m)) - $(m.nresidues) residues - cosolvent: \"$(m.cosolvent)\"
        Total m-value: $(m.tot) kcal mol⁻¹
        Backbone contributions: $(m.bb) kcal mol⁻¹
        Side-chain contributions: $(m.sc) kcal mol⁻¹
    """))
end

#=

This functor avoids allocating a new selection function at each
iteration of the mvalue calculation, by replacing the residue to
be compared instead of defining a new anonymous function.

=#
struct _AtomSelector{F<:Function} <: Function
    f::F
    residue::Ref{Residue}
end
_AtomSelector(f::Function) = _AtomSelector(f, Ref{Residue}())
(a::_AtomSelector)(at::Atom) = (at in a.residue[]) && a.f(at)

"""
    mvalue(
        initial_state::AbstractVector{<:Atom},
        final_state::AbstractVector{<:Atom},
        cosolvent::AbstractString;
        sel::Union{String,Function}=all,
        model::Type{<:MValueModel}=Accessibility,
        backbone::Function = isbackbone,
        sidechain::Function = issidechain,
        parallel:Bool = true,
        unitcell=false,
        sasa_particles::Function = sasa_particles with Creamer united atom radii and no hydrogens.
    )

Calculates the m-value (transfer free energy of a protein in 1M solution, in `kcal/mol`) using the Tanford transfer model,
with the `Accessibility` model [1] (default), or as implemented by Moeser and Horinek [2] or by Auton and Bolen [3,4].

# Positional Arguments

- `initial_state`: Structure of the initial state, as a vector of Atom objects.
- `final_state`: Structure of the final state, as a vector of Atom objects (e. g. the denatured sate).
- `cosolvent::AbstractString`: The cosolvent to consider (case insensitive).

$(_available_cosolvents())

# Keyword Arguments

- `sel::Union{String,Function}=all`: Selection of atoms to consider in the calculation. Can be a selection string or a function that takes an `Atom` and returns a `Bool`.
- `model::Type{<:MValueModel}=Accessibility`. 
- `backbone::Function = PDBTools.isbackbone`: Function to identify backbone atoms.
- `sidechain::Function = PDBTools.issidechain`: Function to identify side chain atoms.
- `parallel:Bool = true`: Set parallelization, requires starting Julia multithreaded.
- `unitcell=false`: `false`: no periodic boundary conditions; `true`: use the unit cell of the [`Structure`](@ref);
  or a [`UnitCell`](@ref).

# Returns

A `MValue` object, with fields:

- `ntatoms::Int`: Number of atoms considered.
- `tot::Float32`: Total m-value (kcal/mol/M).
- `bb::Float32`: Backbone contribution to the m-value (kcal/mol/M).
- `sc::Float32`: Side chain contribution to the m-value (kcal/mol/M).
- `residue_contributions_bb::Vector{Float32}`: Backbone contributions of each residue to the m-value.
- `residue_contributions_sc::Vector{Float32}`: Side-chain contributions of each residue to the m-value.
- `cosolvent::AbstractString`: The cosolvent considered.

## Example

```julia
using PDBTools

initial_state = read_pdb("native.pdb")
final_state = read_pdb("desnat.pdb")

mvalue(inital_state, final_state; model=AutonBolen, cosolvent="TMAO")
```

## References

1. https://doi.org/10.1002/pro.70903
2. https://doi.org/10.1021/jp409934q
3. https://doi.org/10.1016/s0076-6879(07)28023-1
4. https://www.pnas.org/doi/10.1073/pnas.0706251104

"""
function mvalue(
    initial_state::AbstractVector{<:Atom},
    final_state::AbstractVector{<:Atom},
    cosolvent::AbstractString;
    sel::Union{String,Function}=all,
    model::Type{<:MValueModel}=Accessibility,
    backbone::F1=isbackbone,
    sidechain::F2=issidechain,
    parallel::Bool=true,
    unitcell::Union{Bool,UnitCell}=false,
) where {F1<:Function,F2<:Function}
    sasa_initial = sasa_particles(CreamerUnitedAtomRadii, initial_state; unitcell)
    sasa_final = sasa_particles(CreamerUnitedAtomRadii, final_state; unitcell)
    return mvalue(
        sasa_initial,
        sasa_final,
        cosolvent;
        sel,
        model,
        backbone,
        sidechain,
        parallel,
    )
end

function mvalue(
    sasa_initial::SASA{T1},
    sasa_final::SASA{T2},
    cosolvent; kargs...
) where {T1,T2}
    throw(ArgumentError("""\n
        To computie m-values or transfer free energies the SASA computation 
        must use CreamerUnitedAtomRadii. For example, use:

            s = sasa_particles(CreamerUnitedAtomRadii, atoms)

        Got atomic radii types: $T1 and $T2

    """))
end

"""
    mvalue(
        sasa_initial::SASA{CreamerUnitedAtomRadii},
        sasa_final::SASA{CreamerUnitedAtomRadii},
        cosolvent::AbstractString;
        sel::Union{String,Function}=all,
        model::Type{<:MValueModel}=Accessibility,
        backbone::F1=isbackbone,
        sidechain::F2=issidechain,
        parallel::Bool=true,
    ) where {F1<:Function,F2<:Function}

Compute m-values from precomputed solvent accessible surface areas. The SASAs must
have been computed with `CreamerUnitedAtomRadii` radii.

"""
function mvalue(
    sasa_initial::SASA{CreamerUnitedAtomRadii},
    sasa_final::SASA{CreamerUnitedAtomRadii},
    cosolvent::AbstractString;
    sel::Union{String,Function}=all,
    model::Type{<:MValueModel}=Accessibility,
    backbone::F1=isbackbone,
    sidechain::F2=issidechain,
    parallel::Bool=true,
) where {F1<:Function,F2<:Function}
    selector = Select(sel)
    residues_initial = collect(eachresidue(select(sasa_initial.particles, selector)))
    residues_final = collect(eachresidue(select(sasa_final.particles, selector)))
    cosolvent = lowercase(cosolvent)
    if length(residues_initial) != length(residues_final)
        throw(ArgumentError("""\n
            Initial and final states do not have the same number of residues.
            Got $(length(residues_initial)) and $(length(residues_final)) residues.

        """
        ))
    end
    residue_contributions_bb = zeros(Float32, length(residues_initial))
    residue_contributions_sc = zeros(Float32, length(residues_initial))
    nchunks = parallel ? Threads.nthreads() : 1
    @sync for inds_chunk in ChunkSplitters.index_chunks(residues_initial; n=nchunks)
        Threads.@spawn for iresidue in inds_chunk
            sel_at_bb = _AtomSelector(at -> backbone(at) & selector(at))
            sel_at_sc = _AtomSelector(at -> sidechain(at) & selector(at))
            rinit = residues_initial[iresidue]
            rfinal = residues_final[iresidue]
            rtype = threeletter(resname(rinit)) # convert non-standard residue names in types (e. g. HSD -> HIS)
            if rtype != threeletter(resname(rfinal))
                throw(ArgumentError("""\n
                    The residues of the initial and final state must be of the same type.
                    Found residues at position $iresidue: $(resname(rinit)) and $(resname(rfinal))
    
                """))
            end
            sel_at_sc.residue[] = rinit
            sel_at_bb.residue[] = rinit
            bb_initial = sasa(sasa_initial, sel_at_bb) 
            sc_initial = sasa(sasa_initial, sel_at_sc)
            sel_at_sc.residue[] = rfinal
            sel_at_bb.residue[] = rfinal
            bb_final = sasa(sasa_final, sel_at_bb)
            sc_final = sasa(sasa_final, sel_at_sc)
            bb_type, sc_type = tfe_asa(model, cosolvent, rtype)
            residue_contributions_bb[iresidue] = bb_type * (bb_final - bb_initial)
            residue_contributions_sc[iresidue] = sc_type * (sc_final - sc_initial)
        end
    end
    bb = sum(residue_contributions_bb)
    sc = sum(residue_contributions_sc)
    tot = bb + sc
    return MValue{model}(length(residues_initial), tot, bb, sc, residue_contributions_bb, residue_contributions_sc, cosolvent)
end

#=
    tfe_asa(::Type{Urea}, restype::AbstractString)

Returns the transfer free energy per unit area (kcal/nm^2) for side chain and backbone
for a given amino acid type in cosolvent solution according to the Tanford transfer model,
as implemented by Auton and Bolen or Moeser and Horinek (https://pubs.acs.org/doi/10.1021/jp409934q#_i14).

=#
function tfe_asa(
    model::Type{<:MValueModel},
    cosolvent::AbstractString,
    restype::AbstractString;
)
    bb_contribution, sc_contribution = model_combination_rule(model, cosolvent, restype)
    return bb_contribution / 1000, sc_contribution / 1000
end

"""
    save(filename::AbstractString, m::MValue)

Save `MValue` object data to `filename` (json format).
Load with `load(MValue, filename)`.

"""
function save(filename::AbstractString, m::MValue{T}) where {T<:MValueModel}
    data = Dict(
        "model" => modelname(T),
        "nresidues" => m.nresidues,
        "tot" => m.tot,
        "bb" => m.bb,
        "sc" => m.sc,
        "residue_contributions_bb" => m.residue_contributions_bb,
        "residue_contributions_sc" => m.residue_contributions_sc,
        "cosolvent" => m.cosolvent,
    )
    open(expanduser(filename), "w") do io
        JSON.print(io, data)
    end
    return filename
end

"""
    load(MValue, filename::String)

Creates an `MValue` object from the data saved to `filename`, with the
`save(filename, m)` function.

"""
function load(::Type{MValue}, filename::AbstractString)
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
        haskey(data, k) || throw(ArgumentError("Invalid MValue file: missing key \"$k\"."))
    end
    T = _model_type(String(data["model"]))
    return MValue{T}(
        Int(data["nresidues"]),
        Float32(data["tot"]),
        Float32(data["bb"]),
        Float32(data["sc"]),
        Float32.(data["residue_contributions_bb"]),
        Float32.(data["residue_contributions_sc"]),
        String(data["cosolvent"]),
    )
end

include("./transfer_free_energy.jl")
include("./mvalue_exogenous.jl")
include("./gmx_deprecated.jl")
include("./testing/testing.jl")
