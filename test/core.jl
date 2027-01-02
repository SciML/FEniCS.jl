using FEniCS
using PyCall
using Test

FEniCS.set_log_level(FEniCS.WARNING)

module FEniCSMacroInterfaceTest
    using FEniCS

    FEniCS.@fenicsclass ExternalFEniCSObject
end

@testset "@fenicsclass interface" begin
    object = FEniCSMacroInterfaceTest.ExternalFEniCSObject(PyCall.PyNULL())
    @test object isa FEniCSMacroInterfaceTest.ExternalFEniCSObject
    @test object.pyobject == PyCall.PyNULL()
end

examples_dir = joinpath(@__DIR__, "..", "examples")
@assert ispath(examples_dir)
example_filenames = readdir(examples_dir)
@assert "tutorial1.jl" in example_filenames

@testset "Example $(filename)" for filename in example_filenames
    path = joinpath(examples_dir, filename)
    @test (include(path); true)
    # Test that PyCall is not used in the example.
    # Use of PyCall indicates, that we did not wrap enough
    # functionality
    s = read(path, String)
    @test !occursin("PyCall", s)
end

@testset "Creation" begin
    @test include("test_create.jl")
    @test include("test_pycreate.jl")
    @test include("test_jfem.jl")
end

@testset "assign" begin
    mesh = UnitIntervalMesh(10)
    V = FunctionSpace(mesh, "P", 1)
    expression = Expression("x[0]", degree = 1)
    @test applicable(interpolate, expression, V)
    u = interpolate(expression, V)
    arr1 = get_array(u)
    arr2 = randn(size(arr1))
    assign(u, arr2)
    @test get_array(u) == arr2
    assign(u, arr1)
    @test get_array(u) == arr1
end

#tests relating to interface.jl file
@testset "Interface" begin
    global mesh = UnitSquareMesh(2, 2)
    dbc(x, y) = 1
    global u = feMesh(mesh, dbc)
    @test (u.n_nodes == 9)
    @test (u.n_elements == 8)
    @test (u.n_internal_nodes == 1)
    @test (u.n_boundary_nodes == 8)
    @test (u.node_vals == [1, 1, 1, 1, 0, 1, 1, 1, 1])
end

@testset "Boundary vertex identities" begin
    function embedded_interval(points, edges)
        backend = FEniCS.fenics
        mesh = backend.Mesh()
        editor = backend.MeshEditor()
        editor.open(mesh, "interval", 1, 2)
        editor.init_vertices(length(points))
        editor.init_cells(length(edges))
        for (i, point) in enumerate(points)
            editor.add_vertex(i - 1, collect(point))
        end
        for (i, edge) in enumerate(edges)
            editor.add_cell(i - 1, collect(edge))
        end
        editor.close()
        return Mesh(mesh)
    end

    path = embedded_interval(
        [(0.0, 0.0), (1.0, 0.0), (0.0, 0.0), (2.0, 0.0)], [(0, 1), (1, 2), (2, 3)]
    )
    u = feMesh(path, (x, y) -> x + 1)
    @test u.node_vals == [1.0, 0.0, 0.0, 3.0]
    @test u.internal_nodes == [0, 1, 2, 0]

    loop = embedded_interval([(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)], [(0, 1), (1, 2), (2, 0)])
    u = feMesh(loop, (x, y) -> error("no boundary vertices"))
    @test u.n_boundary_nodes == 0
    @test u.internal_nodes == [1, 2, 3]
    @test u.node_vals == zeros(3)

    endpoints = Float64[]
    second_coordinates = Float64[]
    function record_boundary(x, y)
        push!(endpoints, x)
        push!(second_coordinates, y)
        return 1 + 2x
    end
    u = feMesh(UnitIntervalMesh(2), record_boundary)
    @test endpoints == [0.0, 1.0]
    @test second_coordinates == [0.0, 0.0]
    @test u.node_vals == [1.0, 0.0, 3.0]
    @test u.internal_nodes == [0, 1, 0]
    @test u.n_boundary_nodes == 2
end
