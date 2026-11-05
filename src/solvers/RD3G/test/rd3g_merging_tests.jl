# RD3G on the car-merging benchmark of the paper (Cat 5). Needs DifferentialGamesBenchmarks (the `CAR_MERGING_*`
# cases); skipped when it is not installed. The timing trend against ALGAMES is in paper_study.jl and is not asserted.
using Test
using LinearAlgebra

const _RD3G_HAVE_BENCHMARKS = Base.find_package("DifferentialGamesBenchmarks") !== nothing

if _RD3G_HAVE_BENCHMARKS
using DifferentialGamesBenchmarks
using DifferentialGamesBase
using DifferentialGamesBaseSolvers

@testset "RD3G car merging (Cat 5)" begin
    @testset "reference settings converge on 2–4 cars, collision-free" begin
        for n in 2:4, seed in 1:3
            g = car_merging_game(n, CarMergingParameters(seed = seed))
            sol = solve(g, RD3G())                                       # reference preset: LSCG 1e-5, ρ = 20
            @testset "$n cars, seed $seed" begin
                @test sol.converged
                @test sol.iterations <= 30
                @test sol.solver_info[:max_violation] == 0.0
                @test car_merging_min_separation(g, sol) >= 2.0 - 1e-9     # exclusion radius 2, barrier keeps it strictly feasible
                @test sol.solver_info[:residual_trial] < 5e-4
            end
        end
    end

    @testset "the sparse-QR step takes the same Newton steps as LSCG" begin
        g = car_merging_game(3)
        a = solve(g, RD3G())
        b = solve(g, RD3G(linear_solver = :qr))
        @test a.converged && b.converged
        @test a.iterations == b.iterations
        for i in 1:3
            @test get_trajectory(a, i).controls ≈ get_trajectory(b, i).controls atol = 1e-3
        end
    end

    @testset "cars negotiate: the merge-lane cars move towards the target lane without touching" begin
        g = car_merging_game(3)
        sol = solve(g, RD3G(linear_solver = :qr))
        @test sol.converged
        @test car_merging_lane_error(g, sol) < 1.5                        # the worst initial error is 2.1; 4 s is too short to finish the merge
        n_main, _ = car_merging_lane_split(3, CarMergingParameters())
        y_end = sol.state_trajectory[2:4:end, end]
        @test all(y_end[n_main+1:end] .> -1.1 + 0.5)                      # merge-lane cars moved left by more than half a metre
    end

    @testset "evaluated independently of the solver, and via Experiment/run" begin
        case = CAR_MERGING_3_V1
        g = game(case)
        sol = solve(g, RD3G(linear_solver = :qr))
        ev = car_merging_evaluator()
        result = evaluate(ev, g, sol)
        @test result.validity[:constraints_satisfied]
        @test result.quality[:min_separation] >= 2.0 - 1e-9
        @test result.robustness[:dynamics_residual] < 1e-3
        res = DifferentialGamesBenchmarks.run(Experiment(case, RD3G(linear_solver = :qr); evaluator = ev))
        @test res isa ExperimentResult
        @test res.validity[:constraints_satisfied]
    end

    @testset "warm start from the previous solution (receding-horizon use)" begin
        g = car_merging_game(3)
        s1 = solve(g, RD3G(linear_solver = :qr))
        s2 = solve(g, RD3G(linear_solver = :qr); warmstart = s1)
        @test s2.converged && s2.iterations <= 2
    end
end
else
    @info "DifferentialGamesBenchmarks not found: skipping the RD3G car-merging tests"
end
