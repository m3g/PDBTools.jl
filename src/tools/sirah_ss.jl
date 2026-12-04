#
# Secondary structure of SIRAH coarse-grained proteins, as defined in
#
#   Darré L, Machado MR, Brandner AF, González HC, Ferreira S, Pantano S.
#   SIRAH: a structurally unbiased coarse-grained force field for proteins with
#   aqueous solvation and long-range electrostatics.
#   J. Chem. Theory Comput. 11, 723-739 (2015). DOI: 10.1021/ct5007746
#
# Implemented from the description of the method in the paper (section "Calculated
# Properties"). The treatment of the termini follows the convention of SIRAH Tools:
#
#   Machado MR, Pantano S. SIRAH tools: mapping, backmapping and visualization of
#   coarse-grained models. Bioinformatics 32, 1568-1570 (2016).
#   DOI: 10.1093/bioinformatics/btw020
#
# The backbone of each residue is represented by the beads GN, GC and GO,
# at the positions of the N, Cα and O atoms.
#

# H-bonds: beads of opposite charge within 0.4 nm. In the backbone, GO is negative
# (-0.225e) and GN and GC are positive (+0.125e and +0.10e) (Figure 2 of the paper).
const _SIRAH_HBOND_CUTOFF = 4.0 # Å

# Corrections of the CG dihedrals to the φ and ψ of the Ramachandran plot (degrees)
const _SIRAH_PHI_SHIFT = -20.0
const _SIRAH_PSI_SHIFT = 13.0

# Angle in the interval (-180, 180]
_wrap_angle(a) = a > 180 ? a - 360 : (a <= -180 ? a + 360 : a)

# Classification from the CG Ramachandran angles (degrees), as in the paper
function _sirah_ramachandran_class(phi, psi)
    if -180 <= phi <= 10 && -120 <= psi <= 45
        return "H"
    elseif (-180 <= phi <= 0 || phi > 135) && (-180 <= psi <= -120 || 45 <= psi <= 180)
        return "E"
    else
        return "C"
    end
end

# Protein residues, independently of the registration of the SIRAH residue names
_is_sirah_protein_residue(r) = any(at -> name(at) == "GC", r)

#=
Implementation of `secondary_structure(atoms; method = :sirah)`. Returns one `SSData` per
protein residue (residues with a `GC` bead), with the codes "H", "E" or "C".

The backbone beads define the angles

    φ = dihedral(GOᵢ₋₁, GNᵢ, GCᵢ, GOᵢ) - 20°
    ψ = dihedral(GNᵢ, GCᵢ, GOᵢ, GNᵢ₊₁) + 13°

which define the initial class of each residue (`_sirah_ramachandran_class`). The H and E
classes must be confirmed by hydrogen bond-like interactions (a `GO` bead within 4 Å of a
`GN` or `GC` bead), otherwise the residue is assigned to C:

- H: `GO` or `GN` interacts with the residue four positions after or before it;
- E: interaction with another residue of the E region, more than two positions away in the 
  chain, or in another segment.

Consecutive residues are connected if they belong to the same chain and their residue
numbers differ by one. The termini of each connected segment, for which φ or ψ is not 
defined (set to 360.0), take the class of their neighbor before the confirmation.
=#
function _sirah_ss(atoms::AbstractVector{<:Atom})
    # Protein residues: residues with a GC bead
    residues = [r for r in eachresidue(atoms) if _is_sirah_protein_residue(r)]
    n = length(residues)
    n > 0 || throw(ArgumentError("No residue with SIRAH backbone beads (GN, GC, GO) found."))

    function bead(r, beadname)
        for at in r
            name(at) == beadname && return position(at)
        end
        return nothing
    end
    GN = [bead(r, "GN") for r in residues]
    GC = [bead(r, "GC") for r in residues]
    GO = [bead(r, "GO") for r in residues]
    complete = [!isnothing(GN[k]) && !isnothing(GC[k]) && !isnothing(GO[k]) for k in 1:n]
    chains = [string(chain(first(r))) for r in residues]
    numbers = [Int(resnum(first(r))) for r in residues]

    # Connected segments: same chain, consecutive residue numbers, all backbone beads present
    connected_to_next = [k < n && complete[k] && complete[k+1] && chains[k] == chains[k+1] &&
                         numbers[k+1] - numbers[k] == 1 for k in 1:n]
    segment = zeros(Int, n)  # segment of each residue
    segment_position = zeros(Int, n) # position of each residue in its segment
    for k in 1:n
        if k > 1 && connected_to_next[k-1]
            segment[k] = segment[k-1]
            segment_position[k] = segment_position[k-1] + 1
        else
            segment[k] = (k > 1 ? segment[k-1] : 0) + 1
            segment_position[k] = 1
        end
    end
    # Residue at a given distance along the same segment (or nothing)
    function partner(k, offset)
        j = k + offset
        (1 <= j <= n && segment[j] == segment[k] && segment_position[j] == segment_position[k] + offset) ? j : nothing
    end

    # Ramachandran angles and first classification
    phi = fill(360.0, n)
    psi = fill(360.0, n)
    codes = fill("C", n)
    for k in 1:n
        complete[k] || continue
        has_previous = !isnothing(partner(k, -1))
        has_next = !isnothing(partner(k, 1))
        if has_previous
            phi[k] = _wrap_angle(dihedral(GO[k-1], GN[k], GC[k], GO[k]) + _SIRAH_PHI_SHIFT)
        end
        if has_next
            psi[k] = _wrap_angle(dihedral(GN[k], GC[k], GO[k], GN[k+1]) + _SIRAH_PSI_SHIFT)
        end
        if has_previous && has_next
            codes[k] = _sirah_ramachandran_class(phi[k], psi[k])
        end
    end

    # Termini (convention of SIRAH Tools, Machado & Pantano 2016): the first and last
    # residues of a segment, for which φ or ψ is not defined, take the class of their
    # neighbor. Two-residue segments are classified as E, so that they can pair with
    # strands. Single residues remain C. Termini are then confirmed by H-bonds as the others.
    for k in 1:n
        complete[k] || continue
        previous = partner(k, -1)
        next = partner(k, 1)
        if isnothing(previous) && !isnothing(next)
            codes[k] = isnothing(partner(next, 1)) ? "E" : codes[next]
        elseif !isnothing(previous) && isnothing(next)
            codes[k] = isnothing(partner(previous, -1)) ? "E" : codes[previous]
        end
    end

    hbond(acceptor, donor) = distance(acceptor, donor) <= _SIRAH_HBOND_CUTOFF

    # Helix: GO(i)⋯GN(i+4) or GN(i)⋯GO(i-4)
    helix = falses(n)
    for k in 1:n
        codes[k] == "H" || continue
        after = partner(k, 4)
        before = partner(k, -4)
        helix[k] = (!isnothing(after) && hbond(GO[k], GN[after])) ||
                   (!isnothing(before) && hbond(GO[before], GN[k]))
    end

    # Extended: GO of one residue within the cutoff of GN or GC of another, both in the
    # E region, more than two positions apart in the same segment (or in different segments)
    extended_candidates = findall(==("E"), codes)
    strand = falses(n)
    for (a, i) in enumerate(extended_candidates), j in extended_candidates[a+1:end]
        segment[i] == segment[j] && abs(segment_position[i] - segment_position[j]) <= 2 && continue
        if hbond(GO[i], GN[j]) || hbond(GO[i], GC[j]) || hbond(GO[j], GN[i]) || hbond(GO[j], GC[i])
            strand[i] = true
            strand[j] = true
        end
    end

    return [SSData(
        string(resname(first(residues[k]))),
        chains[k],
        numbers[k],
        helix[k] ? "H" : (strand[k] ? "E" : "C"),
        round(phi[k]; digits = 2),
        round(psi[k]; digits = 2),
    ) for k in 1:n]
end

@testitem "secondary_structure: SIRAH helpers" begin
    using PDBTools
    @test PDBTools._wrap_angle(190.0) ≈ -170.0
    @test PDBTools._wrap_angle(-190.0) ≈ 170.0
    @test PDBTools._wrap_angle(180.0) ≈ 180.0
    # Ramachandran regions
    @test PDBTools._sirah_ramachandran_class(-60.0, -45.0) == "H"
    @test PDBTools._sirah_ramachandran_class(-120.0, 130.0) == "E"
    @test PDBTools._sirah_ramachandran_class(150.0, -150.0) == "E"
    @test PDBTools._sirah_ramachandran_class(60.0, 30.0) == "C"
end

@testitem "secondary_structure: SIRAH" begin
    using PDBTools, LazyArtifacts

    # A SIRAH structure of the test files: one element per residue with a GC bead
    sirah = read_pdb(PDBTools.test_file("sirah.pdb"))
    ss = secondary_structure(sirah; method = :sirah)
    @test ss isa Vector{SSData}
    @test length(ss) == count(at -> name(at) == "GC", sirah)
    @test all(s -> s.sscode in ("H", "E", "C"), ss)
    # termini: undefined angles
    @test ss[1].phi == 360.0
    @test ss[end].psi == 360.0
    @test_throws ArgumentError secondary_structure(sirah[1:0]; method = :sirah)

    # Pseudo-SIRAH backbone built from an atomistic structure: the GN, GC and GO beads are
    # at the positions of the N, CA and O atoms. The assignment must agree with STRIDE for
    # most residues (the paper reports ~90% of agreement).
    prot = read_pdb(PDBTools.test_file("structure.pdb"), "protein")
    cg = [deepcopy(at) for at in prot if name(at) in ("N", "CA", "O")]
    for at in cg
        at.name = Dict("N" => "GN", "CA" => "GC", "O" => "GO")[name(at)]
    end
    ss_cg = secondary_structure(cg; method = :sirah)
    @test length(ss_cg) == length(eachresidue(prot))
    ss_stride = secondary_structure(prot; method = :stride)
    stride_class(code) = code in ("H", "G", "I") ? "H" : (code in ("E", "B") ? "E" : "C")
    stride_codes = Dict((s.chain, s.resnum) => stride_class(s.sscode) for s in ss_stride)
    matched = [stride_codes[(s.chain, s.resnum)] == s.sscode for s in ss_cg if haskey(stride_codes, (s.chain, s.resnum))]
    @test count(matched) / length(matched) > 0.75
    @test any(s -> s.sscode == "H", ss_cg)

    # Termini (SIRAH Tools convention): a short segment starting at a helix, whose ends
    # take the class of their neighbors
    helix_residues = findall(s -> s.sscode == "H", ss_cg)
    first_helix = ss_cg[first(helix_residues)]
    segment = filter(at -> chain(at) == first_helix.chain &&
                           first_helix.resnum <= resnum(at) <= first_helix.resnum + 7, cg)
    ss_segment = secondary_structure(segment; method = :sirah)
    @test ss_segment[1].phi == 360.0
    @test ss_segment[end].psi == 360.0
    @test all(s -> s.sscode in ("H", "E", "C"), ss_segment)
    # An isolated dipeptide is placed in the E region, but has no partner strand: coil
    dipeptide = filter(at -> chain(at) == first_helix.chain &&
                             first_helix.resnum <= resnum(at) <= first_helix.resnum + 1, cg)
    @test [s.sscode for s in secondary_structure(dipeptide; method = :sirah)] == ["C", "C"]
    # A single residue: coil
    single = filter(at -> chain(at) == first_helix.chain && resnum(at) == first_helix.resnum, cg)
    @test secondary_structure(single; method = :sirah)[1].sscode == "C"
end
