struct BifurcationState{T}
    z::Vector{T}
    x1::Vector{T}
    x0::Vector{T}
    T1::Vector{T}
    T0::Vector{T}
    J::Matrix{T}
    F::Vector{T}
    J_factor::Matrix{T}
    Δx::Vector{T}
end

struct BifurcationWorkspace{U,P}
    state::BifurcationState{U}
    taylor::TaylorWorkspace{U}
    phase_space::P
end

function build_bifurcations()

    state = build_bifurcation_state()
    taylor = build_taylor_workspace(problem, space, order)
    phase_space = build_phase_space(B, taylor, problem)
end


function build_bifurcations_state(
    C,
    state,
    problem)

    z = build_variables(B, problem)

    x0 = build_variables(C, problem)
    x1 = copy(x0)
    T0 = copy(x0)
    T1 = copy(x0)

    F = build_field(B, problem)
    J = Matrix{eltype(F)}(undef, length(F), length(F))

    J_factor = copy(J)

    T = copy(T0)
    Δx = similar(F)

    v = zero(x0)
    v[end] = one(eltype(v))

    return ContinuationState(
        x,
        x0,
        T,
        T0,
        J,
        F,
        J_factor,
        Δx,
        v
    )

end