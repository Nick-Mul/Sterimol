using Test
using Sterimol

const TEST_DIR = joinpath(@__DIR__, "data")

@testset "Sterimol.jl" begin
    @testset "CPK radii - Benchmark validation" begin
        test_cases = [
            ("Me.gjf", 3.00, 1.52, 2.04),
            ("Et.gjf", 4.11, 1.52, 3.17),
            ("Ph.gjf", 6.28, 1.70, 3.11),
            ("tBu.gjf", 4.11, 2.76, 3.17),
        ]
        
        for (filename, exp_L, exp_B1, exp_B5) in test_cases
            xyz = read_xyz(joinpath(TEST_DIR, filename))
            result = sterimol(xyz.elements, xyz.coordinates, 1, 2)
            
            @testset "$filename" begin
                @test isapprox(L_value(result), exp_L; atol=0.01)
                @test isapprox(B1_value(result), exp_B1; atol=0.01)
                @test isapprox(B5_value(result), exp_B5; atol=0.01)
            end
        end
    end
    
    @testset "Bondi radii" begin
        xyz = read_xyz(joinpath(TEST_DIR, "Me.gjf"))
        result_bondi = sterimol(xyz.elements, xyz.coordinates, 1, 2; radii_type="bondi")
        @test B1_value(result_bondi) > 1.0
        @test L_value(result_bondi) > 3.0
    end
    
    @testset "Bond lengths" begin
        xyz = read_xyz(joinpath(TEST_DIR, "Me.gjf"))
        result = sterimol(xyz.elements, xyz.coordinates, 1, 2)
        @test isapprox(bond_length(result), 1.1; atol=0.05)
    end
    
    @testset "File parsing" begin
        xyz = read_xyz(joinpath(TEST_DIR, "Me.gjf"))
        @test length(xyz.elements) == 5
        @test size(xyz.coordinates) == (5, 3)
    end
    
    @testset "Element conversion" begin
        elements = ["C", "H", "H", "H", "H"]
        coords = [
            0.0 0.0 0.0
            0.63 0.63 0.63
            -0.63 -0.63 0.63
            -0.63 0.63 -0.63
            0.63 -0.63 -0.63
        ]
        result = sterimol(elements, coords, 1, 2)
        @test L_value(result) > 0
    end
end
