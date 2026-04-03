using Test
using Sterimol

const TEST_DIR = joinpath(@__DIR__, "data")
const ATOL = 0.05

@testset "Sterimol.jl" begin
    @testset "Methane (C-H bond)" begin
        xyz_data = read_xyz(joinpath(TEST_DIR, "methane.xyz"))
        result = sterimol(xyz_data.elements, xyz_data.coordinates, 1, 2)
        
        @test bond_length(result) ≈ 1.09 atol=ATOL
        @test L_value(result) ≈ 2.58 atol=ATOL
        @test B1_value(result) ≈ 1.60 atol=ATOL
        @test B5_value(result) ≈ 2.12 atol=ATOL
    end
    
    @testset "Ethane (C-C bond)" begin
        xyz_data = read_xyz(joinpath(TEST_DIR, "ethane.xyz"))
        result = sterimol(xyz_data.elements, xyz_data.coordinates, 1, 2)
        
        @test bond_length(result) ≈ 1.54 atol=ATOL
        @test L_value(result) ≈ 3.64 atol=ATOL
        @test B1_value(result) ≈ 1.97 atol=ATOL
        @test B5_value(result) ≈ 2.11 atol=ATOL
    end
    
    @testset "Propane (C-C bond)" begin
        xyz_data = read_xyz(joinpath(TEST_DIR, "propane.xyz"))
        result = sterimol(xyz_data.elements, xyz_data.coordinates, 1, 2)
        
        @test bond_length(result) ≈ 1.54 atol=ATOL
        @test L_value(result) ≈ 4.64 atol=ATOL
        @test B1_value(result) ≈ 1.97 atol=ATOL
        @test B5_value(result) ≈ 2.98 atol=ATOL
    end
    
    @testset "Toluene (ipso-para C-C bond)" begin
        xyz_data = read_xyz(joinpath(TEST_DIR, "toluene.xyz"))
        result = sterimol(xyz_data.elements, xyz_data.coordinates, 6, 7)
        
        @test bond_length(result) ≈ 2.42 atol=ATOL
        @test L_value(result) ≈ 4.90 atol=ATOL
        @test B1_value(result) ≈ 1.70 atol=ATOL
        @test B5_value(result) ≈ 4.98 atol=ATOL
    end
    
    @testset "Element conversion" begin
        @testset "String elements" begin
            elements = ["C", "H", "H", "H", "H"]
            coords = [
                0.0 0.0 0.0
                0.629118 0.629118 0.629118
                -0.629118 -0.629118 0.629118
                -0.629118 0.629118 -0.629118
                0.629118 -0.629118 -0.629118
            ]
            result = sterimol(elements, coords, 1, 2)
            @test L_value(result) ≈ 2.58 atol=ATOL
        end
        
        @testset "Integer elements" begin
            elements = [6, 1, 1, 1, 1]
            coords = [
                0.0 0.0 0.0
                0.629118 0.629118 0.629118
                -0.629118 -0.629118 0.629118
                -0.629118 0.629118 -0.629118
                0.629118 -0.629118 -0.629118
            ]
            result = sterimol(elements, coords, 1, 2)
            @test L_value(result) ≈ 2.58 atol=ATOL
        end
    end
    
    @testset "Error handling" begin
        @testset "0-indexed atoms" begin
            elements = [6, 1]
            coords = [0.0 0.0 0.0; 1.0 0.0 0.0]
            @test_throws ErrorException sterimol(elements, coords, 0, 1)
            @test_throws ErrorException sterimol(elements, coords, 1, 0)
        end
    end
end
