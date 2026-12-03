import TaylorSeries: JetSpace, variables, constant_term!, order

"""
    TaylorWorkspace{U,N}

Stores the Taylor expansions and auxiliary multi-indices required during
a continuation process.

# Fields
- `x_jet_1::Vector{TaylorN{U}}`: First-order Taylor expansions of the
  position variables.
- `dx_jet_1::Vector{TaylorN{U}}`: First-order Taylor expansions of the
  corresponding vector field.
- `x_jet_2::Vector{TaylorN{U}}`: Second-order Taylor expansions of the
  position variables.
- `dx_jet_2::Vector{TaylorN{U}}`: Second-order Taylor expansions of the
  corresponding vector field.
- `ordtup::Matrix{NTuple{N,Int}}`: Matrix of multi-indices associated
  with all second-order partial derivatives. Each entry specifies the
  differentiation order with respect to each independent variable.

The concrete Taylor expansions depend on the continuation method and
the problem definition.
"""
struct TaylorWorkspace{U<:Real}
    x_jet::Vector{TaylorN{U}}
    dx_jet::Vector{TaylorN{U}}
end

"""
    build_taylor_workspace(::Type{C}, problem, space)

Builds the Taylor expansions and auxiliary multi-indices required by
the continuation method `C`.

Constructs first- and second-order Taylor variables using the provided
Taylor space, sets their constant terms to the initial conditions, and
evaluates the corresponding vector fields. It also builds the matrix
of multi-indices used to compute second-order partial derivatives.

The provided Taylor space must have the same number of independent
variables as the initial condition vector and a maximum expansion
order of at least two.

# Arguments
- `problem::AbstractProblem`: Problem defining the system to be continued.
- `space::JetSpace`: Taylor space used to construct the multivariate
  Taylor expansions.

# Returns
A `TaylorWorkspace` containing the first- and second-order Taylor
expansions of the position variables and vector field, together with
the corresponding second-order derivative multi-indices.

# Throws
- `DimensionMismatch`: If the number of independent variables in
  `space` does not match the length of the initial condition vector.
- `ArgumentError`: If the maximum expansion order of `space` is less
  than two.
"""
function build_taylor_workspace(
    problem::P,
    space::JetSpace,
    order::Int
) where {P<:AbstractProblem}

    (; f!, x_ini, params, t0) = problem

    U = eltype(x_ini)
    n = length(x_ini)

    # Validate the Taylor space
    space.num_vars == n ||
        throw(DimensionMismatch(
            "The number of variables in the JetSpace must match the length of x_ini."
        ))

    order(space) >= 2 ||
        throw(ArgumentError(
            "The JetSpace must have a maximum expansion order of at least 2."
        ))

    # Build first- and second-order Taylor variables
    x_jet = variables(U, space; order=order)

    # Set the initial conditions
    for i in eachindex(x_ini)
        constant_term!(x_jet[i], x_ini[i])
    end

    # Allocate the corresponding vector fields
    dx_jet = zero.(x_jet)

    # Evaluate the vector field
    f!(dx_jet, x_jet, params, t0)

    return TaylorWorkspace(
        x_jet,
        dx_jet
    )
end