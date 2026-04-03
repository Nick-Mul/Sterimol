module Sterimol

using LinearAlgebra
using Printf

const ELEMENT_SYMBOLS = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"
]

const ELEMENT_NUMBERS = Dict{String, Int}()
for (i, sym) in enumerate(ELEMENT_SYMBOLS)
    ELEMENT_NUMBERS[sym] = i
end

const CRC_RADII = Dict{Int, Float64}(
    1 => 1.09,   # H
    2 => 1.40,   # He
    3 => 1.82,   # Li
    4 => 1.53,   # Be
    5 => 1.92,   # B
    6 => 1.70,   # C
    7 => 1.55,   # N
    8 => 1.52,   # O
    9 => 1.47,   # F
    10 => 1.54,  # Ne
    11 => 2.27,  # Na
    12 => 1.73,  # Mg
    13 => 1.84,  # Al
    14 => 2.10,  # Si
    15 => 1.80,  # P
    16 => 1.80,  # S
    17 => 1.75,  # Cl
    18 => 1.88,  # Ar
    19 => 2.75,  # K
    20 => 2.31,  # Ca
    26 => 2.04,  # Fe
    28 => 1.63,  # Ni
    29 => 1.40,  # Cu
    30 => 1.39,  # Zn
    35 => 1.85,  # Br
    53 => 1.98,  # I
    79 => 1.66,  # Au
)

function get_radii(elements::Vector{Int})::Vector{Float64}
    return [get(CRC_RADII, el, 2.0) for el in elements]
end

function convert_elements(elements)::Vector{Int}
    if isempty(elements)
        return Int[]
    end
    if elements[1] isa Int
        return Int[el for el in elements]
    elseif elements[1] isa String
        return [get(ELEMENT_NUMBERS, s, 0) for s in elements]
    else
        error("Elements must be integers or strings")
    end
end

function kabsch_rotation(P::Matrix{Float64}, Q::Matrix{Float64}; center::Bool=true)::Matrix{Float64}
    P = copy(P)
    Q = copy(Q)
    
    if center
        centroid_P = dropdims(mean(P, dims=1), dims=1)
        centroid_Q = dropdims(mean(Q, dims=1), dims=1)
        P .-= centroid_P'
        Q .-= centroid_Q'
    end
    
    H = P' * Q
    U, S, Vt = svd(H)
    
    d = sign(det(Vt' * U'))
    R = Vt' * diagm([1.0, 1.0, d]) * U'
    
    return R
end

function generate_plane_vectors(n_vectors::Int=3600)::Matrix{Float64}
    theta = range(0, 2*π, length=n_vectors+1)[1:end-1]
    x = zeros(length(theta))
    y = cos.(theta)
    z = sin.(theta)
    return hcat(x, y, z)
end

struct XYZData
    elements::Vector{Int}
    coordinates::Matrix{Float64}
end

function parse_xyz(io::IO)::XYZData
    lines = readlines(io)
    n_atoms = parse(Int, strip(lines[1]))
    elements = Int[]
    coordinates = zeros(Float64, n_atoms, 3)
    
    for i in 1:n_atoms
        parts = split(strip(lines[i+2]))
        elem_str = parts[1]
        elem = get(ELEMENT_NUMBERS, elem_str, 0)
        if elem == 0
            error("Unknown element: $elem_str")
        end
        push!(elements, elem)
        coordinates[i, 1] = parse(Float64, parts[2])
        coordinates[i, 2] = parse(Float64, parts[3])
        coordinates[i, 3] = parse(Float64, parts[4])
    end
    
    return XYZData(elements, coordinates)
end

function read_xyz(filename::String)::XYZData
    open(filename, "r") do io
        parse_xyz(io)
    end
end

struct SterimolResult
    L_value::Float64
    L_value_uncorrected::Float64
    L_vector::Vector{Float64}
    B1_value::Float64
    B1_vector::Vector{Float64}
    B5_value::Float64
    B5_vector::Vector{Float64}
    bond_length::Float64
    n_rot_vectors::Int
end

function L_value(s::SterimolResult)::Float64
    return s.L_value
end

function B1_value(s::SterimolResult)::Float64
    return s.B1_value
end

function B5_value(s::SterimolResult)::Float64
    return s.B5_value
end

function bond_length(s::SterimolResult)::Float64
    return s.bond_length
end

function Base.show(io::IO, s::SterimolResult)
    print(io, "SterimolResult(L=$(round(s.L_value, digits=2)), B1=$(round(s.B1_value, digits=2)), B5=$(round(s.B5_value, digits=2)))")
end

function print_report(s::SterimolResult; verbose::Bool=false)
    if verbose
        println("L         B_1       B_5       L_uncorr   d(a1-a2)")
        @printf("%-10.2f%-10.2f%-10.2f%-10.2f%-10.2f\n", s.L_value, s.B1_value, s.B5_value, s.L_value_uncorrected, s.bond_length)
    else
        println("L         B_1       B_5")
        @printf("%-10.2f%-10.2f%-10.2f\n", s.L_value, s.B1_value, s.B5_value)
    end
end

"""
    sterimol(elements, coordinates, dummy_idx, attached_idx; n_rot_vectors=3600)

Calculate Sterimol steric parameters (L, B1, B5) for a substituent.

# Arguments
- `elements`: Vector of element symbols (strings) or atomic numbers (integers)
- `coordinates`: Matrix of shape (n_atoms, 3) with coordinates in Angstroms
- `dummy_idx`: Index of the "dummy" atom (1-indexed) - typically the substituent atom
- `attached_idx`: Index of the attached atom (1-indexed) - typically the anchor point

# Keyword Arguments
- `n_rot_vectors`: Number of rotational vectors for B1/B5 calculation (default: 3600)

# Convention Note
This implementation uses the "dumb atom" convention where users explicitly specify 
which atoms form the axis via `dummy_idx` and `attached_idx`. Other options to investigate 
include detecting atoms automatically based on connectivity or using SMILES/structure input.

# Returns
- `SterimolResult` with fields: L_value, B1_value, B5_value, bond_length, etc.

# Example
```julia
using Sterimol

# From coordinates
elements = ["C", "H", "H", "H", "H"]
coords = [0.0 0.0 0.0; 0.63 0.63 0.63; ...]
result = sterimol(elements, coords, 1, 2)

L_value(result), B1_value(result), B5_value(result)
```
"""
function sterimol(elements, coordinates, dummy_idx::Int, attached_idx::Int; 
                 n_rot_vectors::Int=3600)::SterimolResult
    elements = convert_elements(elements)
    coords = Matrix{Float64}(coordinates)
    
    if 0 in (dummy_idx, attached_idx)
        error("Atom indices should be 1-indexed (not 0)")
    end
    
    radii = get_radii(elements)
    
    origin = coords[attached_idx, :]
    coords .-= origin'
    
    vector_2_to_1 = coords[attached_idx, :] - coords[dummy_idx, :]
    bond_length_val = norm(vector_2_to_1)
    unit_vector_2_to_1 = vector_2_to_1 / bond_length_val
    
    x_axis = [1.0, 0.0, 0.0]
    R = kabsch_rotation(reshape(unit_vector_2_to_1, 1, 3), reshape(x_axis, 1, 3), center=false)
    coords = (R * coords')'
    
    atom_1_coord = coords[dummy_idx, :]
    atom_2_coord = coords[attached_idx, :]
    
    active_mask = trues(size(coords, 1))
    active_mask[dummy_idx] = false
    
    active_coords = coords[active_mask, :]
    active_radii = radii[active_mask]
    
    unit_vector = (atom_2_coord - atom_1_coord) / norm(atom_2_coord - atom_1_coord)
    projected = active_coords * unit_vector .+ active_radii
    L_value_uncorrected = maximum(projected) + bond_length_val
    L_vector = unit_vector * L_value_uncorrected
    L_value_corrected = L_value_uncorrected + 0.40
    
    plane_vectors = generate_plane_vectors(n_rot_vectors)
    projections = plane_vectors * active_coords' .+ active_radii'
    max_c_values = maximum(projections, dims=2)[:]
    
    B1_idx = argmin(max_c_values)
    B1_val = max_c_values[B1_idx]
    B1_vec = plane_vectors[B1_idx, :] * B1_val
    
    B5_idx = argmax(max_c_values)
    B5_val = max_c_values[B5_idx]
    B5_vec = plane_vectors[B5_idx, :] * B5_val
    
    return SterimolResult(
        L_value_corrected,
        L_value_uncorrected,
        L_vector,
        B1_val,
        B1_vec,
        B5_val,
        B5_vec,
        bond_length_val,
        n_rot_vectors
    )
end

export sterimol, L_value, B1_value, B5_value, bond_length, print_report, XYZData, read_xyz, parse_xyz

end
