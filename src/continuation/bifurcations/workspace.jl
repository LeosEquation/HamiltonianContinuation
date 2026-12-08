struct BifurcationWorkspace{B,T,S,TS,PS}
    test::T
    state::S
    taylor::TS
    phase_space::PS
end

function build_bifurcation_workspace(
    ::Type{B},
    state,
    taylor,
    phase_space,
    problem)

    bifurcation_state = build_bifurcation_state(B, state, problem)

    test = [false, false]

    return BifurcationWorkspace{B}(
        test,
        bifurcation_state,
        taylor,
        phase_space
    )

end