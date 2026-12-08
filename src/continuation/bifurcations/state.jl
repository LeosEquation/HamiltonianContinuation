struct BifurcationState{Z,X,Y,P,Q,J,F,L,D}
    z::Z
    x1::X
    x0::Y
    T1::P
    T0::Q
    J::J
    F::F
    J_factor::L
    Δx::D
end

function build_bifurcation_state(
    ::Type{B},
    state::ContinuationState,
    problem::P) where {P<:AbstractProblem}

    z = build_variables(B, problem)

    nz = length(z)

    x0 = state.x0
    x1 = state.x
    T0 = state.T0
    T1 = state.T

    F = Vector{eltype{z}}(undef, nz)
    J = Matrix{eltype(z)}(undef, nz, nz)

    J_factor = Matrix{eltype(z)}(undef, nz, nz)

    Δx = Vector{eltype{z}}(undef, nz)

    return BifurcationState(
        z,
        x1,
        x0,
        T1,
        T0,
        J,
        F,
        J_factor,
        Δx
    )

end


