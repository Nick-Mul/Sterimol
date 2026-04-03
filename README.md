# Sterimol.jl

A Julia package for calculating Sterimol steric parameters (L, B₁, B₅) for molecular substituents, based on the [patonlab/Sterimol](https://github.com/bobbypaton/Sterimol) implementation.

## Installation

```julia
using Pkg
Pkg.add("https://github.com/Nick-Mul/Sterimol.jl")
```

## Usage

```julia
using Sterimol

# From XYZ file (auto-detects .gjf, .xyz, etc.)
result = sterimol("Me.gjf", 1, 2)

# Get values
L = L_value(result)      # Length parameter
B1 = B1_value(result)   # Minimum width
B5 = B5_value(result)   # Maximum width

# Using coordinates directly
elements = [1, 6, 1, 1, 1]  # H, C, H, H, H
coords = [0.0 0.0 0.0;
          -1.1 0.0 0.0;
          -1.47 0.73 0.73;
          -1.47 0.27 -1.0;
          -1.47 -1.0 0.27]
result = sterimol(elements, coords, 1, 2)

# Using element symbols
elements = ["H", "C", "H", "H", "H"]
result = sterimol(elements, coords, 1, 2)

# Using Bondi radii instead of CPK (default)
result = sterimol(elements, coords, 1, 2; radii_type="bondi")

# Print detailed report
print_report(result)
```

## Sterimol Parameters

| Parameter | Description |
|-----------|-------------|
| **L** | Length along the bond axis (Å) |
| **B₁** | Minimum width perpendicular to the axis (Å) |
| **B₅** | Maximum width perpendicular to the axis (Å) |

## Convention

This implementation uses the "dumb atom" convention where users explicitly specify which atoms form the axis:

- `dummy_idx`: Index of the "dummy" atom (atom A) - typically at the end of the substituent
- `attached_idx`: Index of the attached atom (atom B) - typically the anchor point

The axis direction is from atom B to atom A (pointing towards the substituent).

## Radii Types

Two radii models are supported:

- **CPK** (default): Uses connectivity-based atom types (C3, C6, etc.) with CPK van der Waals radii
- **Bondi**: Uses Bondi van der Waals radii

## Benchmark Validation

The implementation has been validated against the [patonlab/Sterimol](https://github.com/bobbypaton/Sterimol) benchmark values:

| Substituent | L (CPK) | B1 (CPK) | B5 (CPK) |
|-------------|---------|----------|----------|
| Me | 3.00 | 1.52 | 2.04 |
| Et | 4.11 | 1.52 | 3.17 |
| Ph | 6.28 | 1.70 | 3.11 |
| tBu | 4.11 | 2.76 | 3.17 |

## File Formats

The `read_xyz` function automatically detects file format based on extension:
- `.xyz`: XYZ format
- `.gjf`, `.com`, `.out`, `.log`: Gaussian format

## Dependencies

- Julia 1.10+
- LinearAlgebra (stdlib)
- Printf (stdlib)

## References

- Verloop, A. Drug Design Vol. III, Academic P.; Ariens, E. J., Ed.; 1976.
- Paton Research Group: [https://github.com/bobbypaton/Sterimol](https://github.com/bobbypaton/Sterimol)

## License

MIT
