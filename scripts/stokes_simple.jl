#=
Minimal example for a Stokes problem with stochastic viscosity solved with stochastic Galerkin FEM.

This script follows the standard workflow of the package:
1. choose the stochastic viscosity,
2. build the spatial grid and stochastic basis,
3. solve the SGFEM problem,
4. estimate the error by Monte Carlo sampling,
5. plot the stochastic modes.

Currently, the only possible problem type is `StokesProblemPrimal`.

Typical usage:
    include("scripts/stokes_simple.jl")
    sol = StokesSimple.main(
        domain = "square",
        nrefs = 3,
        order = 2
    )
=#

module StokesSimple

using ExtendableASGFEM
using ExtendableFEM
using ExtendableFEMBase
using ExtendableGrids
using GridVisualize
using UnicodePlots
using Term

function coefficient_for_problem(; constants)
    return StochasticCoefficientConstants(; constants)
end

function make_grid(domain::String, nrefs; shift = [0, 0], scale = [1, 1])
    if domain == "square"
        return uniform_refine(grid_unitsquare(Triangle2D; shift, scale), nrefs)
    elseif domain == "lshape"
        return uniform_refine(grid_lshape(Triangle2D; shift, scale), nrefs)
    else
        error("unknown domain: $domain")
    end
end

function make_stochastic_basis(initial_modes)
    multi_indices = Array{Array{Int, 1}, 1}(initial_modes)
    prepare_multi_indices!(multi_indices)
    M = maximum(length.(multi_indices))
    ansatz_degree = maximum([maximum(multi_indices[k]) for k in 1:length(multi_indices)]) + 4
    stochastic_basis = TensorizedBasis(
        LegendrePolynomials,
        M,
        ansatz_degree,
        2 * ansatz_degree,
        2 * ansatz_degree;
        multi_indices = multi_indices,
    )
    return stochastic_basis, multi_indices
end

function make_fem_spaces(xgrid, order)
    if order < 1
        error("order >= 1 required, but order = $order requested")
    end
    FEType = (H1Pk{2, 2, order}, H1Pk{1, 1, order - 1})
    FES = [FESpace{FEType[1]}(xgrid), FESpace{FEType[2]}(xgrid)]
    unames = ["u", "p"]
    return FES, unames
end

function main(;
        nrefs = 4,      # number of uniform refinements of the initial grid
        order = 2,      # polynomial order of the FE spaces
        domain = "square",  # domain, e.g., "square" or "lshape"
        initial_modes = [[0], [1]], # initial multi-indices for the stochastic basis
        f! = (result, qpinfo) -> (result .= 0), # right-hand side
        boundary_data! = (result, qpinfo) -> (result[1] = 0; result[2] = 0.5 * (1 - qpinfo.x[1]^2)), # boundary data
        use_iterative_solver = true,
        calculate_error = true, # compute Monte Carlo error estimates (set false for quick solver-only runs)
        nsamples = 50,      # number of Monte Carlo samples for the error estimate
        Plotter = UnicodePlots,
    )

    ## build the stochastic coefficient
    C = coefficient_for_problem(; constants = [1.0, 0.2])

    ## build the spatial mesh
    xgrid = make_grid(domain, nrefs; scale = [2, 2], shift = [-0.5, -0.5])

    ## build the stochastic basis
    tensor_basis, multi_indices = make_stochastic_basis(initial_modes)

    ## build the FE spaces
    FES, unames = make_fem_spaces(xgrid, order)

    ## create the solution vector
    sol = SGFEVector(FES, tensor_basis; active_modes = 1:length(multi_indices), unames = unames)

    ## solve the stochastic Galerkin problem
    @info "Solving..."
    solve!(StokesProblemPrimal, sol, C; rhs = f!, boundary_data! = boundary_data!, use_iterative_solver = use_iterative_solver)

    ## compute a Monte Carlo reference error estimate
    if calculate_error
        metrics_configuration = [u_with_stress_metric_configuration..., pressure_error_configuration...]
        l2stress_w, l2u_w, l2p_w, l2stress_uni, l2u_uni, l2p_uni = calculate_sampling_error(
            sol,
            C;
            problem = StokesProblemPrimal,
            metrics_configuration = metrics_configuration,
            rhs = f!,
            boundary_data! = boundary_data!,
            order = order + 1,
            nsamples = nsamples,
        )

        @info "RESULTS
        || ∇(u-u_h) ||_L2 (w,u) = $(sqrt(l2stress_w[end])), $(sqrt(l2stress_uni[end]))
        || u - u_h ||_L2 (w,u) = $(sqrt(l2u_w[end])), $(sqrt(l2u_uni[end]))
        || ∇(p-p_h) ||_L2 (w,u) = $(sqrt(l2p_w[end])), $(sqrt(l2p_uni[end]))"
    end

    ## plot the stochastic modes if a plotting backend was requested
    if !isnothing(Plotter)
        p = plot_modes(sol; Plotter = Plotter, ncols = 4)
        display(p)
    end

    return sol
end

end # module
