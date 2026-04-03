module Sterimol

using LinearAlgebra
using Printf

# Element data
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

# CPK radii in Angstroms (original Sterimol radii)
# Based on Verloop's atom-type definitions
const CPK_RADII = Dict{String, Float64}(
    "H" => 1.00,
    "C" => 1.50, "C2" => 1.60, "C3" => 1.60, "C4" => 1.50,
    "C5" => 1.70, "C6" => 1.70, "C7" => 1.70, "C8" => 1.50,
    "N" => 1.50, "N4" => 1.45, "N5" => 1.70, "N6" => 1.70,
    "O" => 1.35, "O2" => 1.35,
    "P" => 1.40,
    "S" => 1.70, "S1" => 1.00, "S4" => 1.40,
    "F" => 1.35, "Cl" => 1.80, "Br" => 1.95, "I" => 2.15,
)

# Bondi radii in Angstroms (from Bondi 1964)
const BONDI_RADII = Dict{Int, Float64}(
    1 => 1.09,   # H
    2 => 1.40,   # He
    3 => 1.82,   # Li
    6 => 1.70,   # C
    7 => 1.55,   # N
    8 => 1.52,   # O
    9 => 1.47,   # F
    14 => 2.10,  # Si
    15 => 1.80,  # P
    16 => 1.80,  # S
    17 => 1.75,  # Cl
    35 => 1.95,  # Br
    53 => 2.15,  # I
)

# CPK atom type definitions (for generating atom types from connectivity)
const STERIMOL_ATOM_TYPES = ["C", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "H", "N", "N4", "N5", "N6", "O", "O2", "P", "S", "S1", "S4", "F", "Cl", "Br", "I"]

# Covalent radii for coordination number calculation (from Pyykkö)
const COVALENT_RADII = [
    0.32, 0.46, 1.20, 0.94, 0.77, 0.75, 0.71, 0.63, 0.64, 0.67,
    1.40, 1.25, 1.13, 1.04, 1.10, 1.02, 0.99, 0.96, 1.76, 1.54,
    1.33, 1.22, 1.21, 1.10, 1.07, 1.04, 1.00, 0.99, 1.01, 1.09,
    1.12, 1.09, 1.15, 1.10, 1.14, 1.17, 1.89, 1.67, 1.47, 1.39,
    1.32, 1.24, 1.15, 1.13, 1.13, 1.08, 1.15, 1.23, 1.28, 1.26,
    1.26, 1.23, 1.32, 1.31, 2.09, 1.76, 1.62, 1.47, 1.58, 1.57,
    1.56, 1.55, 1.51, 1.52, 1.51, 1.50, 1.49, 1.49, 1.48, 1.53,
    1.46, 1.37, 1.31, 1.23, 1.18, 1.16, 1.11, 1.12, 1.13, 1.32,
    1.30, 1.30, 1.36, 1.31, 1.38, 1.42, 2.01, 1.81, 1.67, 1.58,
    1.52, 1.53, 1.54, 1.55
]

function element_symbol(z::Int)::String
    return ELEMENT_SYMBOLS[z]
end

function element_number(s::String)::Int
    return get(ELEMENT_NUMBERS, s, 0)
end

function get_radii(elements::Vector{Int}; radii_type::String="cpk")::Vector{Float64}
    if radii_type == "cpk"
        return [get(BONDI_RADII, el, 2.0) for el in elements]  # Default fallback
    elseif radii_type == "bondi"
        return [get(BONDI_RADII, el, 2.0) for el in elements]
    else
        error("Unknown radii type: $radii_type. Use 'cpk' or 'bondi'")
    end
end

function get_cpk_radii_from_connectivity(elements::Vector{Int}, coords::Matrix{Float64})::Vector{Float64}
    natoms = length(elements)
    conn = ncoord(natoms, elements, coords)
    st_types = generate_atom_types(elements, conn)
    radii = [get(CPK_RADII, t, 1.7) for t in st_types]
    return radii
end

function ncoord(natom::Int, elements::Vector{Int}, coords::Matrix{Float64})::Vector{Float64}
    k1 = 16.0
    k2 = 4.0 / 3.0
    cn = zeros(Float64, natom)
    
    for i in 1:natom
        xn = 0.0
        for j in 1:natom
            if i != j
                dx = coords[j, 1] - coords[i, 1]
                dy = coords[j, 2] - coords[i, 2]
                dz = coords[j, 3] - coords[i, 3]
                r = sqrt(dx*dx + dy*dy + dz*dz)
                
                Zi = elements[i]
                Zj = elements[j]
                
                if Zi <= length(COVALENT_RADII) && Zj <= length(COVALENT_RADII)
                    rco = COVALENT_RADII[Zi] + COVALENT_RADII[Zj]
                    rco *= k2
                    rr = rco / r
                    damp = 1.0 / (1.0 + exp(-k1 * (rr - 1.0)))
                    xn += damp
                end
            end
        end
        cn[i] = xn
    end
    return cn
end

function generate_atom_types(elements::Vector{Int}, cn::Vector{Float64})::Vector{String}
    st_types = Vector{String}(undef, length(elements))
    for i in 1:length(elements)
        elem = element_symbol(elements[i])
        cni = cn[i]
        
        if elem == "H"
            st_types[i] = "H"
        elseif elem == "P"
            st_types[i] = "P"
        elseif elem == "F"
            st_types[i] = "F"
        elseif elem == "Cl"
            st_types[i] = "Cl"
        elseif elem == "Br"
            st_types[i] = "Br"
        elseif elem == "I"
            st_types[i] = "I"
        elseif elem == "O"
            if cni < 1.5
                st_types[i] = "O2"
            else
                st_types[i] = "O"
            end
        elseif elem == "S"
            if cni < 2.5
                st_types[i] = "S"
            elseif cni < 5.5
                st_types[i] = "S4"
            else
                st_types[i] = "S1"
            end
        elseif elem == "N"
            if cni > 2.5
                st_types[i] = "N"
            else
                st_types[i] = "N6"
            end
        elseif elem == "C"
            if cni < 2.5
                st_types[i] = "C3"
            elseif cni < 3.5
                st_types[i] = "C6"  # aromatic
            else
                st_types[i] = "C"
            end
        else
            st_types[i] = elem  # fallback
        end
    end
    return st_types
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

function distance(a::Int, b::Int, coords::Matrix{Float64})::Float64
    dx = coords[a, 1] - coords[b, 1]
    dy = coords[a, 2] - coords[b, 2]
    dz = coords[a, 3] - coords[b, 3]
    return sqrt(dx*dx + dy*dy + dz*dz)
end

function vector(a::Int, b::Int, coords::Matrix{Float64})::Vector{Float64}
    return [coords[b, 1] - coords[a, 1], coords[b, 2] - coords[a, 2], coords[b, 3] - coords[a, 3]]
end

# 2D geometry functions for B1 calculation
function twod_vect(center::Vector{Float64}, a::Vector{Float64}, b::Vector{Float64})::Vector{Float64}
    # Calculate vector from center to the closest point on line ab
    # This is the perpendicular from center to the line
    ba = b - a
    len_ba_sq = ba[1]^2 + ba[2]^2
    if len_ba_sq < 1e-10
        return [0.0, 0.0]
    end
    t = max(0.0, min(1.0, dot(center - a, ba) / len_ba_sq))
    closest = a + t * ba
    return closest - center
end

function twod_dist(p::Vector{Float64}, line_start::Vector{Float64}, line_end::Vector{Float64})::Float64
    # Distance from point p to line segment defined by line_start and line_end
    d = line_end - line_start
    len_sq = d[1]^2 + d[2]^2
    if len_sq < 1e-10
        return norm(p - line_start)
    end
    t = max(0.0, min(1.0, dot(p - line_start, d) / len_sq))
    projection = line_start + t * d
    return norm(p - projection)
end

function twod_rot(v::Vector{Float64}, theta::Float64)::Vector{Float64}
    # Rotate 2D vector by theta
    cos_t = cos(theta)
    sin_t = sin(theta)
    return [cos_t * v[1] - sin_t * v[2], sin_t * v[1] + cos_t * v[2]]
end

function symcheck(carts::Matrix{Float64})::Int
    # Check if there are symmetric atoms
    center = [0.0, 0.0]
    distlist = Float64[10.0]
    n = size(carts, 1)
    for a in 1:n
        for b in 1:n
            if a != b
                d = twod_vect(center, carts[a, :], carts[b, :])
                dist = norm(d)
                push!(distlist, dist)
            end
        end
    end
    return minimum(distlist) < 1e-10 ? 1 : 0
end

function linearcheck(carts::Matrix{Float64})::Int
    # Check if atoms are collinear (all in a line through origin)
    if size(carts, 1) < 2
        return 0
    end
    xgrad = Float64[]
    ygrad = Float64[]
    for row in eachrow(carts)
        if length(row) > 1
            push!(xgrad, row[1])
            push!(ygrad, length(row) > 1 ? row[2] : 0.0)
        end
    end
    if isempty(xgrad) || isempty(ygrad)
        return 0
    end
    return (extrema(xgrad)[1] == extrema(xgrad)[2] && 
            extrema(ygrad)[1] == extrema(ygrad)[2]) ? 1 : 0
end

function angle_between(v1::Vector{Float64}, v2::Vector{Float64})::Float64
    dot = v1[1]*v2[1] + v1[2]*v2[2] + v1[3]*v2[3]
    n1 = norm(v1)
    n2 = norm(v2)
    val = dot / (n1 * n2)
    if val > 0.999999 val = 1.0 end
    if val < -0.999999 val = -1.0 end
    return acos(val)
end

function project_point_onto_vector(point::Vector{Float64}, axis::Vector{Float64})::Float64
    return dot(point, axis) / norm(axis)
end

function rotate_vector_around_axis(v::Vector{Float64}, axis::Vector{Float64}, theta::Float64)::Vector{Float64}
    # Rodrigues' rotation formula
    k = axis / norm(axis)
    cos_t = cos(theta)
    sin_t = sin(theta)
    
    return v * cos_t + cross(k, v) * sin_t + k * dot(k, v) * (1 - cos_t)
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

function parse_gjf(io::IO)::XYZData
    lines = readlines(io)
    elements = Int[]
    coordinates = Matrix{Float64}(undef, 0, 3)
    
    for line in lines
        parts = split(strip(line))
        if length(parts) >= 4
            elem_str = parts[1]
            elem = get(ELEMENT_NUMBERS, elem_str, 0)
            if elem > 0
                push!(elements, elem)
                x = parse(Float64, parts[2])
                y = parse(Float64, parts[3])
                z = parse(Float64, parts[4])
                coordinates = vcat(coordinates, [x y z])
            end
        end
    end
    
    if isempty(elements)
        error("No atoms found in file")
    end
    
    return XYZData(elements, coordinates)
end

function read_xyz(filename::String)::XYZData
    ext = last(splitext(filename))
    open(filename, "r") do io
        if ext == ".gjf" || ext == ".com" || ext == ".out" || ext == ".log"
            parse_gjf(io)
        else
            parse_xyz(io)
        end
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
    radii_type::String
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

function radii_type(s::SterimolResult)::String
    return s.radii_type
end

function Base.show(io::IO, s::SterimolResult)
    print(io, "SterimolResult(L=$(round(s.L_value, digits=2)), B1=$(round(s.B1_value, digits=2)), B5=$(round(s.B5_value, digits=2)), radii=$(s.radii_type))")
end

function print_report(s::SterimolResult; verbose::Bool=false)
    if verbose
        println("Radii type: $(s.radii_type)")
        println("L         B_1       B_5       L_uncorr   d(a1-a2)")
        @printf("%-10.2f%-10.2f%-10.2f%-10.2f%-10.2f\n", s.L_value, s.B1_value, s.B5_value, s.L_value_uncorrected, s.bond_length)
    else
        println("L         B_1       B_5")
        @printf("%-10.2f%-10.2f%-10.2f\n", s.L_value, s.B1_value, s.B5_value)
    end
end

"""
    sterimol(elements, coordinates, dummy_idx, attached_idx; radii_type="cpk")

Calculate Sterimol steric parameters (L, B1, B5) for a substituent.

# Arguments
- `elements`: Vector of element symbols (strings) or atomic numbers (integers)
- `coordinates`: Matrix of shape (n_atoms, 3) with coordinates in Angstroms
- `dummy_idx`: Index of the "dummy" atom (1-indexed) - typically the substituent atom
- `attached_idx`: Index of the attached atom (1-indexed) - typically the anchor point

# Keyword Arguments
- `radii_type`: Radii type - "cpk" (default, uses CPK radii with connectivity-based atom types) or "bondi" (uses Bondi van der Waals radii)

# Convention Note
This implementation uses the "dumb atom" convention where users explicitly specify 
which atoms form the axis via `dummy_idx` and `attached_idx`. Other options to investigate 
include detecting atoms automatically based on connectivity or using SMILES/structure input.

# Example
```julia
using Sterimol

# From XYZ file
result = sterimol("ethane.xyz", 1, 2)
L_value(result), B1_value(result), B5_value(result)

# With Bondi radii
result = sterimol(elements, coords, 1, 2; radii_type="bondi")
```
"""
function sterimol(elements, coordinates, dummy_idx::Int, attached_idx::Int; 
                 radii_type::String="cpk")::SterimolResult
    elements = convert_elements(elements)
    coords = Matrix{Float64}(coordinates)
    natoms = size(coords, 1)
    
    if 0 in (dummy_idx, attached_idx)
        error("Atom indices should be 1-indexed (not 0)")
    end
    
    # Get radii based on type
    if radii_type == "cpk"
        radii = get_cpk_radii_from_connectivity(elements, coords)
    else
        radii = get_radii(elements; radii_type=radii_type)
    end
    
    # Define the axis: from attached atom to dummy atom
    atomA = dummy_idx
    atomB = attached_idx
    
    # Get vectors and distances
    bond_vector = vector(atomB, atomA, coords)  # from B to A
    bond_length_val = norm(bond_vector)
    bond_direction = bond_vector / bond_length_val
    
    # Translate so attached atom is at origin
    coords_translated = copy(coords)
    for i in 1:natoms
        coords_translated[i, :] .-= coords[atomB, :]
    end
    
    # Rotate to align bond with z-axis
    # axis should point from atomB to atomA (towards dummy)
    z_axis = [0.0, 0.0, 1.0]
    axis = bond_direction
    
    # Calculate rotation to align axis with z_axis
    cross_prod = cross(axis, z_axis)
    dot_prod = dot(axis, z_axis)
    
    if abs(dot_prod + 1) < 1e-6
        # Axis is opposite to z, rotate 180 degrees around x
        coords_rotated = copy(coords_translated)
        for i in 1:natoms
            coords_rotated[i, 2] = -coords_translated[i, 2]
            coords_rotated[i, 3] = -coords_translated[i, 3]
        end
    else
        theta = angle_between(axis, z_axis)
        if theta < 1e-6
            coords_rotated = coords_translated
        else
            coords_rotated = copy(coords_translated)
            for i in 1:natoms
                coords_rotated[i, :] = rotate_vector_around_axis(coords_translated[i, :], cross_prod, theta)
            end
        end
    end
    
    # Now atomA should be at (0, 0, -bond_length) and atomB at (0, 0, 0)
    # The L axis points from atomB (origin) towards atomA (negative z)
    
    # Get list of atoms excluding the dummy atom (atomA)
    atomlist = [i for i in 1:natoms if i != atomA]
    
    # Following patonlab: project from atomA (origin) onto axis direction
    # L = max(|dot(p, bond_direction)|) + radii + 0.40
    adjlist = Float64[]
    opplist = Float64[]
    
    for i in atomlist
        # Vector from atomA (dummy) to atom i
        p = coords[i, :] - coords[atomA, :]
        
        # Projection onto bond axis (absolute value!)
        proj = abs(dot(p, bond_direction))
        
        # Perpendicular distance
        perp = norm(p - dot(p, bond_direction) * bond_direction)
        
        push!(adjlist, proj + radii[i])
        push!(opplist, perp + radii[i])
    end
    
    B5_val = maximum(opplist)
    
    # L = max projection + 0.40 correction
    L_value_uncorrected = maximum(adjlist)
    L_value_corrected = L_value_uncorrected + 0.40
    L_vector = bond_direction * L_value_uncorrected
    
    # B5: Project atoms onto plane perpendicular to bond axis
    plane_points = zeros(Float64, length(atomlist), 2)
    plane_radii = Float64[]
    
    # Build orthonormal basis for plane perpendicular to bond_direction
    # Find a vector not parallel to bond_direction
    if abs(bond_direction[1]) < 0.9
        u = [1.0, 0.0, 0.0]
    elseif abs(bond_direction[2]) < 0.9
        u = [0.0, 1.0, 0.0]
    else
        u = [0.0, 0.0, 1.0]
    end
    e1 = u - dot(u, bond_direction) * bond_direction
    e1 = e1 / norm(e1)
    e2 = cross(bond_direction, e1)
    
    for (idx, i) in enumerate(atomlist)
        # Vector from atomA to atom i
        p = coords[i, :] - coords[atomA, :]
        
        # Project onto perpendicular plane basis
        plane_points[idx, 1] = dot(p, e1)
        plane_points[idx, 2] = dot(p, e2)
        push!(plane_radii, radii[i])
    end
    
    # B5 from 2D projection (distance from axis to atom edges)
    dists = [sqrt(plane_points[i,1]^2 + plane_points[i,2]^2) + plane_radii[i] for i in 1:length(atomlist)]
    newB5 = maximum(dists)
    
    # B1: minimum width perpendicular to axis using tangential vectors
    # Following patonlab algorithm
    
    if linearcheck(plane_points) == 1
        B1_val = maximum(plane_radii)
    else
        center = [0.0, 0.0]
        vlist = Float64[]
        
        # Check for symmetry and add small offset if needed
        has_sym = symcheck(plane_points)
        if has_sym == 1
            plane_points_sym = copy(plane_points)
            for x in 1:size(plane_points, 1)
                plane_points_sym[x, 1] += 0.000001
                plane_points_sym[x, 2] += 0.000001
            end
            pts = plane_points_sym
        else
            pts = plane_points
        end
        
        for x in 1:size(pts, 1)
            for y in 1:size(pts, 1)
                if x != y
                    px = pts[x, :]
                    py = pts[y, :]
                    rx = plane_radii[x]
                    ry = plane_radii[y]
                    
                    # Interatomic vector and distance
                    iav = px - py
                    iad = norm(iav)
                    
                    if iad > 0.001
                        # Calculate theta for tangential circles
                        theta = pi / 2
                        try
                            theta = asin((ry - rx) / iad)
                        catch
                            theta = pi / 2
                        end
                        
                        # First nvect: normal from center to line connecting x and y
                        nvect = twod_vect(center, px, py)
                        nlen = norm(nvect)
                        
                        if nlen > 0.001
                            unvect = nvect / nlen
                            
                            # Calculate tangential vectors
                            xradv = twod_rot(unvect * rx, theta)
                            yradv = twod_rot(unvect * ry, theta)
                            
                            # Tangent point vectors
                            newx = px + xradv
                            newy = py + yradv
                            mewx = px - xradv
                            mewy = py - yradv
                            
                            # Second nvect: normal from center to line through tangent points
                            nvect2 = twod_vect(center, newx, newy)
                            mvect = twod_vect(center, mewx, mewy)
                            
                            # Check if tangent is valid (nvect perpendicular to xradv)
                            cross_check = nvect2[1] * xradv[2] - nvect2[2] * xradv[1]
                            
                            if abs(cross_check) < 1e-8 && abs(theta - pi/2) > 0.001
                                # Check if tangent passes through any other atom
                                # First tangent (newx, newy)
                                satpoint = Float64[]
                                for z in 1:size(pts, 1)
                                    if z != x && z != y
                                        pvdist = twod_dist(pts[z, :], newx, newy)
                                        if pvdist > plane_radii[z] - 0.0001
                                            push!(satpoint, pvdist)
                                        end
                                    end
                                end
                                
                                if length(satpoint) == size(pts, 1) - 2
                                    # nvect2 is the vector from center to tangent
                                    push!(vlist, norm(nvect2))
                                end
                                
                                # Second tangent (mewx, mewy)
                                satpoint2 = Float64[]
                                for z in 1:size(pts, 1)
                                    if z != x && z != y
                                        pvdist = twod_dist(pts[z, :], mewx, mewy)
                                        if pvdist > plane_radii[z] - 0.0001
                                            push!(satpoint2, pvdist)
                                        end
                                    end
                                end
                                
                                if length(satpoint2) == size(pts, 1) - 2
                                    push!(vlist, norm(mvect))
                                end
                            end
                        end
                    end
                end
            end
        end
        
        if length(vlist) > 0
            B1_val = minimum(vlist)
        else
            B1_val = maximum(plane_radii)
        end
    end
    
    return SterimolResult(
        L_value_corrected,
        L_value_uncorrected,
        L_vector,
        B1_val,
        [0.0, 1.0, 0.0],
        newB5,
        [1.0, 0.0, 0.0],
        bond_length_val,
        radii_type
    )
end

export sterimol, L_value, B1_value, B5_value, bond_length, print_report, XYZData, read_xyz, parse_xyz

end
