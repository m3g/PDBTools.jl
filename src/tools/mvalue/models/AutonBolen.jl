#=

Amino acid side-chain and peptide backbone unit transfer free energies (cal/mol) from water to 1M osmolyte
Supplementary Table 1 of https://doi.org/10.1073/pnas.0507053102

UreaWrong from GTFE* from Supplementary Table S1 of Moeser and Horinek and originally from https://doi.org/10.1073/pnas.0706251104

The "urea" column selection points to "UreaWrong" which is what is output from the server.

GdmCl data from Hofmann et al. (2012), Table S2 (https://doi.org/10.1073/pnas.1207719109).
=#

export AutonBolen
struct AutonBolen <: MValueModel end

# Do not user underscores (_) in the following names:
const cosolvent_column_AutonBolen = Dict(
    "tmao" => 1,
    "sarcosine"=> 2,
    "betaine"=> 3,
    "proline" => 4,
    "sorbitol" => 5,
    "sucrose" => 6,
    "glycerol" => 7,
    "trehalose" => 8,
    "urea" => 9, # UreaWrong: predicts the correct totals by error cancelation
    "urea-app" => 10, # Apparent: misses the Gly correction
    "urea-mh" => 11, # Correct Gly correction, but causes model failure
    "gdmcl" => 12,
)

const tfe_sc_bb_AutonBolen = Dict{String,NTuple{12,Float32}}(
#                TMAO   Sarcosine     Betaine     Proline    Sorbitol    Sucrose     Glycerol  Trehalose    UreaWrong   UreaAPP     UreaMH      GdmCl
    "ALA" => ( -14.64,      10.91,       4.77,      -0.07,      16.57,      22.05,       7.76,     33.25,      0.63,       -4.69,     1.01,     -10.00),
    "PHE" => (  -9.32,     -12.64,    -112.93,     -71.26,      26.38,     -96.35,      59.77,    -17.88,    -42.84,      -83.11,   -68.64,    -215.00),
    "LEU" => (  11.62,      38.33,     -17.73,       4.77,      39.07,      37.11,     -34.42,     96.18,    -14.30,      -54.57,   -40.10,    -150.00),
    "ILE" => ( -25.43,      39.98,      -1.27,      -2.72,      36.90,      28.12,      36.23,     79.66,      1.84,      -38.43,   -23.96,    -135.00),
    "VAL" => (  -1.02,      29.32,     -19.63,       7.96,      24.65,      33.92,      -1.37,     96.79,     18.62,      -21.65,    -7.18,     -85.00),
    "PRO" => (-137.73,     -34.23,    -125.16,     -63.96,      -4.48,     -73.02,     -60.55,    -94.67,     22.62,      -17.65,    -3.18,    -100.00),
    "MET" => (  -7.65,       8.18,     -14.16,     -35.12,      20.97,      -6.66,      13.87,     29.19,     -8.07,      -48.34,   -33.87,    -150.00),
    "TRP" => (-152.87,    -113.03,    -369.93,    -198.37,     -67.23,    -215.27,    -122.65,   -206.30,   -101.19,     -141.46,  -126.90,    -400.00),
    "GLY" => (      0,          0,          0,          0,          0,          0,       0.00,      0.00,      0.00,        0.00,     0.00,       0.00),
    "SER" => ( -39.04,     -27.98,     -41.85,     -33.49,      -1.58,      -2.79,       6.31,     -0.98,     19.71,      -20.56,    -6.09,     -65.00),
    "THR" => (   3.57,      -7.54,       0.33,     -18.33,      13.20,      20.82,      17.53,     26.32,     18.18,      -22.09,    -7.62,     -65.00),
    "TYR" => (-114.32,     -26.37,    -213.09,    -138.41,     -53.50,     -78.41,    -149.50,    -80.32,     -4.81,      -45.08,   -30.61,    -235.00),
    "GLN" => (  41.41,     -10.19,       7.57,     -32.26,     -23.98,     -40.87,      -2.76,    -36.34,    -14.54,      -54.81,   -40.34,    -135.00),
    "ASN" => (  55.69,     -40.93,      33.17,     -17.71,     -21.21,     -28.28,      51.57,     48.67,      1.48,      -38.79,   -24.32,    -200.00),
    "ASP" => ( -66.67,     -14.20,    -116.56,     -90.51,     -83.88,     -37.17,     -85.46,    -96.54,     43.82,        3.55,    18.02,    -200.00),
    "GLU" => ( -83.25,     -12.61,    -112.08,     -89.17,     -70.05,     -41.65,     -74.20,    -85.92,     40.89,        0.62,    15.09,    -135.00),
    "HIS" => (  42.07,     -20.80,     -35.97,     -45.10,     -42.45,    -118.66,     -17.17,    -98.75,    -10.24,      -50.51,   -36.04,    -180.00),
    "LYS" => (-110.23,     -27.42,    -171.99,     -59.87,     -32.47,     -39.60,     -34.01,    -50.07,     17.51,      -22.76,    -8.29,     -68.00),
    "ARG" => (-109.27,     -32.24,    -109.45,     -60.18,     -24.65,     -79.32,     -30.74,    -50.33,     19.10,      -21.17,    -6.70,     -42.00),
    "CYS" => (      0,          0,          0,          0,          0,          0,       0.00,      0.00,      0.00,        0.00,     0.00,    -150.00), # not reported except for GdmCl
    "BB"  => (     90,         52,         67,         48,         35,         62,         14,        62,       -39,         -39,      -39,     -83.00),
)

function model_combination_rule(::Type{AutonBolen}, cosolvent, restype)
    tfe_sc_bb = tfe_sc_bb_AutonBolen 
    col = cosolvent_column_AutonBolen[lowercase(cosolvent)]
    bb_contribution = tfe_sc_bb["BB"][col] / first(isolated_ASA[restype])
    sc_contribution = if restype == "GLY"
        0.0f0
    else
        sc_contribution = tfe_sc_bb[restype][col] / last(isolated_ASA[restype])
    end
    return bb_contribution, sc_contribution
end
