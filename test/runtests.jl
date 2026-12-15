using ExtendableFEM: id, grad
using ExtendableASGFEM
using LinearAlgebra
using DoubleFloats
using ExplicitImports
using Aqua
using LinearSolve: LinearProblem, KrylovJL_GMRES, solve
using SciMLOperators: FunctionOperator
using Test

include("../scripts/poisson_simple.jl")
include("../scripts/stokes_simple.jl")

function analytical_solution_for_stokes_example()
    # u = [0, (1 / 2) * (1 - x1^2)]
    # ∇u = [0 0; -x1 0]
    # ∇u_reshaped = [0, 0, -x1, 0]
    # p = -x2 - 0.2 * x2 * y1
    u!(result, qpinfo, _sample_pointer) = (result[1] = 0; result[2] = 0.5 * (1 - qpinfo.x[1]^2))
    ∇u_reshaped!(result, qpinfo, _sample_pointer) = (result .= 0; result[3] = -qpinfo.x[1])
    p!(result, qpinfo, sample_pointer) = (result[1] = -qpinfo.x[2] - 0.2 * qpinfo.x[2] * sample_pointer[1])

    return u!, ∇u_reshaped!, p!
end

function create_analytic_closure(exact_func!::Function, oa_args, ids)
    return function (::Type{<:StokesProblemPrimal}, C::AbstractStochasticCoefficient, sample_pointer; kwargs...)
        function exact_func_kernel!(result, input, qpinfo)
            exact_func!(result, qpinfo, sample_pointer)
            result[1] = sum((result - input) .^ 2)
            return nothing
        end
        return exact_func_kernel!, oa_args, ids
    end
end

function main()

    @testset "Aqua.jl" begin
        Aqua.test_all(
            ExtendableASGFEM;
            ambiguities = false,
        )
        #Aqua.test_ambiguities(ExtendableASGFEM)
    end

    @testset "ExplicitImports" begin
        @test ExplicitImports.check_no_implicit_imports(ExtendableASGFEM) === nothing
        @test ExplicitImports.check_no_stale_explicit_imports(ExtendableASGFEM) === nothing
    end

    if isdefined(Docs, :undocumented_names) # >=1.11
        #@testset "UndocumentedNames" begin
        #    @test isempty(Docs.undocumented_names(ExtendableASGFEM))
        #end
    end

    T = Double64
    tol = 1.0e-15

    @testset "norm_basis" begin
        # Hermite: ||H_k|| = sqrt(k!)
        @test norm_basis(HermitePolynomials, 0) ≈ 1.0
        @test norm_basis(HermitePolynomials, 1) ≈ 1.0
        @test norm_basis(HermitePolynomials, 2) ≈ sqrt(2)
        @test norm_basis(HermitePolynomials, 3) ≈ sqrt(6)
        @test norm_basis(HermitePolynomials, 4) ≈ sqrt(24)
        @test norm_basis(HermitePolynomials, 5) ≈ sqrt(120)

        # Legendre: ||P_k|| = sqrt(1/(2k+1))
        @test norm_basis(LegendrePolynomials, 0) ≈ 1.0
        @test norm_basis(LegendrePolynomials, 1) ≈ sqrt(1 / 3)
        @test norm_basis(LegendrePolynomials, 2) ≈ sqrt(1 / 5)
        @test norm_basis(LegendrePolynomials, 3) ≈ sqrt(1 / 7)
    end

    @testset "evaluate recurrence -- Hermite" begin
        # Known polynomial values at specific points
        # H_0=1, H_1=y, H_2=y^2-1, H_3=y^3-3y, H_4=y^4-6y^2+3, H_5=y^5-10y^3+15y
        x = T(0.5)
        n = 5
        vals = evaluate(HermitePolynomials, n, x)

        exact = [
            T(1),
            x,
            x^2 - T(1),
            x^3 - 3x,
            x^4 - 6x^2 + T(3),
            x^5 - 10x^3 + 15x,
        ]
        @test all(abs.(vals .- exact) .< tol)

        # H_n(0): odd → 0, even → (-1)^{k/2}*(k-1)!!
        x0 = zero(T)
        vals0 = evaluate(HermitePolynomials, 5, x0)
        @test vals0[1] ≈ 1    # H_0
        @test vals0[2] ≈ 0    # H_1(0)
        @test vals0[3] ≈ -1   # H_2(0)
        @test vals0[4] ≈ 0    # H_3(0)
        @test vals0[5] ≈ 3    # H_4(0)
        @test vals0[6] ≈ 0    # H_5(0)
    end

    @testset "evaluate recurrence -- Legendre" begin
        # Known polynomial values at y=0.5
        # P_0=1, P_1=y, P_2=(3y^2-1)/2, P_3=(5y^3-3y)/2, P_4=(35y^4-30y^2+3)/8, P_5=(63y^5-70y^3+15y)/8
        x = T(0.5)
        n = 5
        vals = evaluate(LegendrePolynomials, n, x)

        exact = [
            T(1),
            x,
            (3x^2 - T(1)) / T(2),
            (5x^3 - 3x) / T(2),
            (35x^4 - 30x^2 + T(3)) / T(8),
            (63x^5 - 70x^3 + 15x) / T(8),
        ]
        @test all(abs.(vals .- exact) .< tol)

        # Orthogonality: P_n(0) for even/odd
        x0 = zero(T)
        vals0 = evaluate(LegendrePolynomials, 5, x0)
        @test vals0[1] ≈ 1       # P_0(0)=1
        @test vals0[2] ≈ 0       # P_1(0)=0
        @test vals0[3] ≈ -0.5    # P_2(0)=-1/2
        @test vals0[4] ≈ 0       # P_3(0)=0
    end

    @testset "evaluate array" begin
        xs = [T(-0.8), T(-0.4), T(0.0), T(0.4), T(0.8)]
        vals = evaluate(HermitePolynomials, 3, xs)
        @test size(vals) == (length(xs), 4)

        # Check P_0 is all ones
        @test all(abs.(vals[:, 1] .- 1) .< tol)

        # Check P_1 = x
        @test all(abs.(vals[:, 2] .- xs) .< tol)

        # Check P_2 = x^2 - 1
        @test all(abs.(vals[:, 3] .- (xs .^ 2 .- 1)) .< tol)
    end

    @testset "gauss_rule: nodes and weights" begin
        # Gauss-Legendre(n=3) with 6 nodes (n=2*3 in gauss_rule call)
        gr = gauss_rule(LegendrePolynomials, 6; T = T)
        nodes, weights = gr

        @test length(nodes) == 6
        @test length(weights) == 6
        @test all(>(zero(T)), weights)
        @test abs(sum(weights) - 1.0) < 1.0e-10  # integral of w=1/2 on [-1,1] is 2
        @test sum(nodes) ≈ zero(T) atol = 1.0e-10  # symmetric about 0

        # Gauss-Hermre with 6 nodes, weights sum to sqrt(pi) for standard Gauss-Hermite.
        # For normal weight it should sum to 1.
        gr_h = gauss_rule(HermitePolynomials, 6; T = T)
        wh, weightsh = gr_h
        @test length(wh) == 6
        @test abs(sum(weightsh) - 1.0) < 1.0e-10  # probability measure sums to 1
        @test sum(wh) ≈ zero(T) atol = 1.0e-10  # centred about 0
    end

    @testset "evaluate against gauss quadrature" begin
        # For both bases, integrate p_n^2 using Gauss quadrature and compare to norm_basis(n)^2
        for (basis, maxn) in [(HermitePolynomials, 6), (LegendrePolynomials, 8)]
            gr = gauss_rule(basis, 2 * maxn; T = T)
            nodes, weights = gr

            for n in 0:maxn
                pn = evaluate(basis, maxn, nodes)[:, n + 1]  # column n+1 (Julia 1-based)
                quad_norm2 = sum(pn .^ 2 .* weights)
                expected2 = norm_basis(basis, n)^2
                @test abs(quad_norm2 - expected2) < tol * maxn
            end

            # Orthogonality check: integral of p_n * p_m for n ≠ m should be 0
            for n in 0:(maxn - 1), m in (n + 1):maxn
                pn = evaluate(basis, maxn, nodes)[:, n + 1]
                pm = evaluate(basis, maxn, nodes)[:, m + 1]
                integrand = sum(pn .* pm .* weights)
                @test abs(integrand) < tol
            end
        end
    end

    # Smoke test for the third-party API chain used by the solve_*! drivers:
    # FunctionOperator -> LinearProblem -> solve(alg = KrylovJL_GMRES()).
    # The calling conventions across LinearSolve/SciMLOperators/Krylov have broken
    # in past releases; this pins them down independently of the FEM machinery.
    # The project's own operators are covered by "iterative vs. full solver consistency".
    @testset "LinearSolve matrix-free operator contract" begin
        A = [2.0 0.0; 0.0 3.0]
        b = [1.0, 2.0]
        op = FunctionOperator(
            (y, x, u, p, t) -> y .= A * x,
            zeros(2),
            zeros(2);
            T = Float64,
            islinear = true,
            isconstant = true,
            ifcache = false,
        )
        prob = LinearProblem(op, b)
        sol = solve(prob; alg = KrylovJL_GMRES(), verbose = false)
        @test norm(sol.u - (A \ b)) < 1.0e-10
    end

    @testset "iterative vs. full solver consistency" begin
        # both solvers discretise the same SG problem, so their solutions must agree
        # up to GMRES tolerance and the boundary stiffening of the direct solve
        for problem in [PoissonProblemPrimal, LogTransformedPoissonProblemPrimal, LogTransformedPoissonProblemDual]
            sol_full = PoissonSimple.main(
                problem = problem,
                nrefs = 1,
                order = 1,
                domain = "square",
                initial_modes = [[0], [1, 0], [0, 1]],
                use_iterative_solver = false,
                calculate_error = false,
                Plotter = nothing,
            )
            sol_iter = PoissonSimple.main(
                problem = problem,
                nrefs = 1,
                order = 1,
                domain = "square",
                initial_modes = [[0], [1, 0], [0, 1]],
                use_iterative_solver = true,
                calculate_error = false,
                Plotter = nothing,
            )
            @test norm(sol_iter.entries - sol_full.entries) < 1.0e-8 * norm(sol_full.entries)
        end
    end

    @testset "residual-based estimator smoke test" begin
        # small P2 solve, then run the primal residual estimator including the
        # tail-extension and jump assembly paths
        sol = PoissonSimple.main(
            problem = PoissonProblemPrimal,
            nrefs = 1,
            order = 2,
            domain = "square",
            initial_modes = [[0], [1, 0], [0, 1]],
            calculate_error = false,
            Plotter = nothing,
        )
        C = PoissonSimple.coefficient_for_problem(PoissonProblemPrimal; decay = 2.0, mean = 1.0)
        f! = (result, qpinfo) -> (result[1] = 1)
        eta4modes, eta4cell, multi_indices_extended, ζ_data = estimate(PoissonProblemPrimal, sol, C; rhs = f!)
        @test length(eta4modes) == length(multi_indices_extended)
        @test length(multi_indices_extended) > sol.TB.nmodes # tail modes were added
        @test all(isfinite, eta4modes)
        @test all(>(0), view(eta4cell, :, 1))
        @test ζ_data == 0.0
    end

    @testset "mode extension and classification" begin
        # add_boundary_modes: superset with uniform lengths, active modes kept in front,
        # first-order children of all (incl. new) dimensions and next degree in dim 1
        ext = add_boundary_modes(deepcopy([[0, 0]]); p_extension = 1, tail_extension = [3, 2])
        @test ext[1] == [0, 0, 0]
        @test unique(length.(ext)) == [3]
        @test [1, 0, 0] in ext
        @test [0, 1, 0] in ext
        @test [0, 0, 1] in ext
        ext = add_boundary_modes(deepcopy([[1, 0]]); p_extension = 1, tail_extension = [3, 2])
        @test ext[1] == [1, 0, 0]
        @test [2, 0, 0] in ext
        @test [1, 1, 0] in ext
        @test [1, 0, 1] in ext

        # classify_modes on a uniform list
        ext = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]]
        act = [[0, 0], [1, 0]]
        inactive_else, inactive_bnd, inactive_bnd2, active_bnd, active_int = classify_modes(ext, act)
        @test isempty(inactive_else)
        @test isempty(active_int)
        @test active_bnd == [1, 2]
        @test sort(inactive_bnd) == [3, 4, 5]
        @test inactive_bnd2 == [6]

        # regression: ragged lists (a new stochastic dimension is appended to some modes
        # only, as produced by tail extensions) must not break the ==-based neighbour
        # checks; previously [1,0,...] was silently demoted to inactive_else and hence
        # never offered for refinement, while its active parent became active_int
        ext = [
            [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0],
        ]
        inactive_else, inactive_bnd, inactive_bnd2, active_bnd, active_int = classify_modes(ext, ext[3:3])
        @test isempty(inactive_else)
        @test sort(inactive_bnd) == [1, 2]
        @test active_bnd == [3]
        @test isempty(active_int)
        @test isempty(inactive_bnd2)
    end

    @testset "Stokes problem with analytical solution" begin
        ## arrange
        tol = 1.0e-14
        error_u_closure, error_∇u_closure, error_p_closure = map(
            create_analytic_closure,
            analytical_solution_for_stokes_example(),
            ([id(1)], [grad(1)], [id(1)]),
            ([(2, 1)], [(2, 1)], [(2, 2)])
        )
        metrics_configuration = [
            MetricConfiguration("L2stress", error_∇u_closure, 4),
            MetricConfiguration("L2u", error_u_closure, 2),
            MetricConfiguration("L2p", error_p_closure, 1),
        ]
        nsamples = 50
        initial_modes = [[0], [1]]
        C = StokesSimple.coefficient_for_problem(; constants = [1.0, 0.2])
        Msamples = maxm(C)
        tensor_basis, _ = StokesSimple.make_stochastic_basis(initial_modes)
        M = maxlength_multiindices(tensor_basis)
        Samples, weights = sample_distribution(
            tensor_basis, nsamples;
            M = Msamples, Mweights = Msamples
        )
        metrics = setup_metrics(StokesProblemPrimal, metrics_configuration, C, Samples; order = 2)
        ## act
        SolutionSGFEM = StokesSimple.main(; nrefs = 1, calculate_error = false) # Disable MC calculation and compare instead to the analytical solution
        _, _, _, l2stress_uni, l2u_uni, l2p_uni = apply_error_integrators_from_metrics!(
            SolutionSGFEM, nothing, metrics, Samples, weights, M, Msamples;
            dimensionwise_error = false
        )
        ## assert
        @test all([l2stress_uni[end], l2u_uni[end], l2p_uni[end]] .< tol)
    end

    return
end

main()
