# struct EquilibriumBifurcations
#     lp::Vector{LimitPoint{U}}
#     bp::Vector{BranchPoint{U}}
# end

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