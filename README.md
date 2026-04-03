# Sterimol.jl

**⚠️ WARNING: This package is experimental and has not been validated against reference implementations (e.g., morfeus). Use with caution.**

A Julia package for calculating Sterimol steric parameters (L, B₁, B₅) for molecular substituents.

## Installation

```julia
using Pkg
Pkg.add("https://github.com/nmulholland/Sterimol.jl")
```

## Usage

```julia
using Sterimol

# From XYZ file
result = sterimol("ethane.xyz", 1, 2)
L_value(result), B1_value(result), B5_value(result)

# From coordinates
elements = ["C", "H", "H", "H"]
coords = [...]
result = sterimol(elements, coords, 1, 2)

# Print report
print_report(result)
```

## Parameters

- `L`: Length parameter (Å)
- `B₁`: Minimum width (Å)
- `B₅`: Maximum width (Å)

## Convention

This implementation uses the "dumb atom" convention where users explicitly specify which atoms form the axis via `dummy_idx` and `attached_idx`. Other options to investigate include detecting atoms automatically based on connectivity or using SMILES/structure input.

## Dependencies

- Julia 1.10+
- LinearAlgebra (stdlib)
- Printf (stdlib)

## License

MIT
