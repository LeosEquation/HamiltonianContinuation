function build_bifurcations(
    ::Type{C},
    state::ContinuationState,
    phase_space,
    problem::P
) where {C<:AbstractContinuation,P<:AbstractProblem}

    taylor = build_taylor_workspace(problem, phase_space, 2)

    bifurcation_types = bifurcation_types(C)

    return build_bifurcation_tuple(
        bifurcation_types,
        state,
        taylor,
        phase_space,
        problem
    )
end