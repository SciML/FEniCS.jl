"""
Creates a type which incorporates the mesh attributes alongside the necessary values
to solve finite element problems. It works by taking in a FEniCS mesh, working out
the necessary values, and then creating an ordering of the internal/boundary nodes
and applying the DirichletBC (via a function) to the respective nodes.
The boundary function receives the first two coordinate components, with a zero
second component for a mesh with only one coordinate column.
"""
mutable struct feMesh
    n_nodes::Int
    n_elements::Int
    nodes::Array{Float64, 2}
    internal_nodes::Vector
    boundary_nodes::Vector
    elements::Array{Int, 2}
    n_internal_nodes::Int
    n_boundary_nodes::Int
    node_vals::Vector

    function feMesh(mesh::Mesh, boundaryCondition::Base.Function)
        n_nodes = num_vertices(mesh)
        n_elements = num_cells(mesh)
        nodes = coordinates(mesh)
        bmesh = BoundaryMesh(mesh, "exterior")
        boundary_indices = fenicspycall(bmesh, :entity_map, 0).array()
        n_bc_nodes = length(boundary_indices)
        n_internal_nodes = n_nodes - n_bc_nodes
        node_vals = zeros(n_nodes)
        #this applied the boundary values to node_vals, and also calculates the numbering for internal nodes
        boundary_nodes,
            internal_nodes = find_node_number(
            n_nodes, boundary_indices, nodes, boundaryCondition, node_vals
        )
        elements_temp = cells(mesh)
        #the following commands convert the element numbering to Int64 and handle the 0/1 difference between FEniCS(Python) and Julia
        elements_temp2 = convert.(Int, elements_temp)
        elements = elements_temp2 .+ 1
        return new(
            n_nodes, n_elements, nodes, internal_nodes, boundary_nodes, elements,
            n_internal_nodes, n_bc_nodes, node_vals
        )
    end
end

export feMesh

"finds node numbering for a specific FeMesh. Not currently exported as it is only
used to create the FeMesh type."
function find_node_number(
        n_nodes, boundary_indices, nodes, boundaryCondition::Core.Function, node_vals
    )
    count_int = 0
    boundary_nodes = zeros(Int64, n_nodes)
    internal_nodes = zeros(Int64, n_nodes)

    is_boundary = falses(n_nodes)
    for index in boundary_indices
        is_boundary[index + 1] = true
    end

    for i in 1:n_nodes
        if is_boundary[i]
            y = size(nodes, 2) == 1 ? zero(eltype(nodes)) : nodes[i, 2]
            node_vals[i] = boundaryCondition(nodes[i, 1], y)
        else
            count_int += 1
            internal_nodes[i] = count_int
        end
    end
    return boundary_nodes, internal_nodes
end
