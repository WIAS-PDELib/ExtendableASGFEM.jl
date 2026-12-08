"""

Stokes problem with linear stochastic coefficient ``ν`` that seeks ``(u, p)`` such that

``-\\nu\\Delta u + \\nabla p = f \\quad \\text{for } (y,x) \\in \\Gamma \\times D``
``-\\mathrm{div} u = 0 \\quad \\text{for } (y,x) \\in \\Gamma \\times D``

"""
abstract type StokesProblemPrimal <: AbstractModelProblem end

include("solvers_stokes_primal.jl")

## deterministic problem description
function deterministic_problem(
        ::Type{StokesProblemPrimal},
        C::AbstractStochasticCoefficient,
        sample_pointer;
        get_a! = get_a!,
        rhs = nothing,
        boundary_data! = nothing,
        bonus_quadorder_a = 2,
        bonus_quadorder_f = 0
    )
    ## kernel for viscosity
    get_ν! = get_a!(C)
    ν = zeros(1)

    function stokes_kernel!(result, input, qpinfo)
        get_ν!(ν, qpinfo.x, sample_pointer)
        result[1] = ν[1] * input[1] - input[5]
        result[2] = ν[1] * input[2]
        result[3] = ν[1] * input[3]
        result[4] = ν[1] * input[4] - input[5]
        result[5] = -(input[1] + input[4])
        return nothing
    end

    PD = ProblemDescription("Stokes problem (primal)")
    u = Unknown("u", name = "velocity", dim = 2)
    p = Unknown("p", name = "pressure", dim = 1)
    assign_unknown!(PD, u)
    assign_unknown!(PD, p)
    assign_operator!(PD, BilinearOperator(stokes_kernel!, [grad(u), id(p)]; bonus_quadorder = bonus_quadorder_a))
    assign_restriction!(PD, ZeroMeanValueRestriction(p)) # Ensure that the compatibility condition is satisfied

    if boundary_data! !== nothing
        assign_operator!(PD, LinearOperator(rhs, [id(u)]; bonus_quadorder = bonus_quadorder_f))
    end

    # Is a non-zero boundary condition or some non-standard definition required?
    if !isnothing(boundary_data!)
        assign_operator!(
            PD,
            InterpolateBoundaryData(u, boundary_data!; regions = 1:8, bonus_quadorder = bonus_quadorder_f)
        )
    else # Define zero boundary if no additional constraints are defined
        assign_operator!(PD, HomogeneousBoundaryData(u; regions = boundary_regions))
    end

    return PD, u
end

## solver for stochastic Galerkin problem
function solve!(
        ::Type{StokesProblemPrimal},
        sol::SGFEVector,                     ## target SGFEM vector
        C::AbstractStochasticCoefficient;    ## stochastic coefficient ν
        (boundary_data!) = nothing,          ## kernel function for boundary values
        bonus_quadorder_a = 2,               ## additional quadrature order for grad(am)
        bonus_quadorder_f = 0,               ## additional quadrature order for rhs f
        rhs = nothing,
        debug = false,
        use_iterative_solver = true,
    )
    FES = sol.FES_space
    TB = sol.TB

    ## Laplacian: A = (a∇u,∇v) with building blocks Am = (a_m∇u,∇v)
    A = []
    for m in 0:maxlength_multiindices(TB)
        Am = FEMatrix(FES[1])
        assemble!(Am, BilinearOperator(get_am_x(m, C), [grad(1)], [grad(1)]; bonus_quadorder = bonus_quadorder_a))
        push!(A, Am)
    end

    ## Divergence for 0th mode: B = (∇ ⋅ v, q)
    B = FEMatrix(FES[1], FES[2])
    assemble!(B, BilinearOperator([div(1)], [id(1)]; factor = -1, bonus_quadorder = bonus_quadorder_f))

    if rhs !== nothing
        ## assemble zeroth mode part (f, v)
        b0 = FEVector(FES[1])
        assemble!(b0, LinearOperator(rhs, [id(1)]; bonus_quadorder = bonus_quadorder_f))
    end

    ## calculate bdofs for boundary conditions and future use
    bfacedofs = FES[1][BFaceDofs]
    nbfaces = num_sources(bfacedofs)
    bdofs = []
    for bface in 1:nbfaces
        append!(bdofs, view(bfacedofs, :, bface))
    end
    push!(bdofs, FES[1].ndofs + 1)
    unique!(bdofs)

    ## set appropriate boundary on the right-hand side
    if boundary_data! !== nothing
        interpolate!(b0[1], ON_BFACES, boundary_data!; bonus_quadorder = bonus_quadorder_f)
    end

    ## get G matrix
    G = TB.G
    nmodes = num_multiindices(TB)

    ## solve
    if use_iterative_solver
        @time totalResidual = solve_stokes_primal!(sol, A[1], A[2:end], B, b0, G, nmodes, bdofs)
    else
        @time totalResidual = solve_stokes_primal_full!(sol, A[1], A[2:end], B, b0, G, nmodes, bdofs)
    end

    return totalResidual # ToDo: Return residual for every other script (i.e. Poisson, Logpoisson,...)?
end
