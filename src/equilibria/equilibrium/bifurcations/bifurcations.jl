struct EquilibriumBifurcations
    limit_point_workspace::LimitPointWorkspace{U}
    branch_point_workspace::BranchPointWorkspace{U}
end

struct LimitPointBifurcation{U}
    limit_point::LimitPoint{U}
    test::Vector{U}
    state::BifurcationState{U}
end

function croos_bifurcation()



end

function find_bifurcations!(
    ::EquilibriumContinuation,
    workspace::ContinuationWorkspace,
    problem::EquilibriumProblem{U},
    options::ContinuationOptions{U}
) where {U<:Real}

    (; bifurcations) = workspace

    for B in bifurcations.types



    end

end