# ============================================================================
# RD3G vs FALCON on the car-merging benchmark.
#
# FALCON (Outland & Arya) is an external solver: sequential convexification with an augmented Lagrangian, one SOCP
# (Clarabel) per iteration; it converges to a point with the collision constraints exactly active. RD3G is Newton on
# the KKT residual with a barrier for satisfied constraints (its default point is strictly inside the feasible set).
#
# Needs DifferentialGamesBenchmarks and FALCON in the active environment:
#
#     julia --project=<env> src/solvers/RD3G/test/falcon_comparison.jl [--cars 2:8] [--seeds 20] [--out falcon_vs_rd3g.csv]
#
# FALCON uses the settings below. With FALCON's defaults (`ω_max = 1e3`, `β = 2`) it stops short on a few percent of the
# initial conditions (the penalty weight saturates or the infeasibility stalls just above `ϵ_feas`); `ω_max = 1e6`,
# `β = 8` converges on every one of the 140 initial conditions of 2…8 cars used here.
# Costs are compared on the initial conditions where both solvers converged.
# ============================================================================

using DifferentialGamesBase
using DifferentialGamesBaseSolvers
using DifferentialGamesBenchmarks
using FALCON
using Printf
import Statistics

falcon_tuned() = falcon(max_iterations = 300, ϵ_opt = 2e-2, ω_max = 1e6, β = 8.0)

total_cost_of(g, sol) = begin
    Xm, Um, _ = DifferentialGamesBenchmarks._joint_state_control_matrices(g, sol)
    N = size(Um, 2)
    sum(DifferentialGamesBase.total_cost(DifferentialGamesBase.get_objective(g, i),
            [Xm[:, k] for k in 1:N+1], [Um[:, k] for k in 1:N], nothing) for i in 1:DifferentialGamesBase.n_players(g))
end

"""
    run_comparison(; cars = 2:8, seeds = 20) -> Vector{NamedTuple}

One row per (solver, number of cars): converged runs (also required to satisfy the constraints when re-evaluated),
mean time and iterations of the converged runs, the mean total cost over the initial conditions where FALCON and the
solver both converged (`cost`) and FALCON's mean over the same ones (`falcon_cost`), and the smallest centre distance.
"""
function run_comparison(; cars = 2:8, seeds = 20)
    solvers = Pair{String, Any}[
        "FALCON (tuned)"       => falcon_tuned(),
        "RD3G reference"       => RD3G(),
        "RD3G qr"              => RD3G(linear_solver = :qr),
        "RD3G paper barrier"   => rd3g_paper_options(linear_solver = :qr, max_iter = 60),
    ]
    rows = NamedTuple[]
    for n in cars
        res = Dict{String, Vector{Union{Nothing, NamedTuple}}}()
        for (name, s) in solvers
            solve(car_merging_game(min(n, 3), CarMergingParameters(seed = 0)), s)      # compile
            res[name] = map(1:seeds) do seed
                g = car_merging_game(n, CarMergingParameters(seed = seed))
                t = @elapsed sol = try solve(g, s) catch; nothing end
                (sol === nothing || !sol.converged || !validity_constraint_satisfaction(g, sol)) && return nothing
                (time = t, iterations = sol.iterations, cost = total_cost_of(g, sol),
                 minsep = car_merging_min_separation(g, sol))
            end
        end
        fal = res["FALCON (tuned)"]
        for (name, _) in solvers
            r = res[name]
            ok = [k for k in 1:seeds if r[k] !== nothing]
            both = [k for k in ok if fal[k] !== nothing]
            mean_or_nan(v) = isempty(v) ? NaN : Statistics.mean(v)
            row = (solver = name, cars = n, converged = length(ok), runs = seeds,
                   time_ms = 1000 * mean_or_nan([r[k].time for k in ok]),
                   iterations = mean_or_nan([r[k].iterations for k in ok]),
                   cost = mean_or_nan([r[k].cost for k in both]),
                   falcon_cost = mean_or_nan([fal[k].cost for k in both]),
                   min_separation = isempty(ok) ? NaN : minimum(r[k].minsep for k in ok))
            push!(rows, row)
            @printf("%-19s %d cars: %2d/%d converged, %8.1f ms, %5.1f it, cost %8.3f (FALCON %8.3f on the same runs), min separation %.3f\n",
                    name, n, row.converged, seeds, row.time_ms, row.iterations, row.cost, row.falcon_cost, row.min_separation)
            flush(stdout)
        end
    end
    return rows
end

function write_csv(path, rows)
    open(path, "w") do io
        println(io, "solver,cars,converged,runs,time_ms,iterations,cost,falcon_cost,min_separation")
        for r in rows
            println(io, join((r.solver, r.cars, r.converged, r.runs, r.time_ms, r.iterations, r.cost, r.falcon_cost, r.min_separation), ","))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    opts = Dict{String, String}("cars" => "2:8", "seeds" => "20", "out" => "")
    for i in 1:2:length(ARGS)
        opts[ARGS[i][3:end]] = ARGS[i+1]
    end
    rows = run_comparison(; cars = eval(Meta.parse(opts["cars"])), seeds = parse(Int, opts["seeds"]))
    isempty(opts["out"]) || write_csv(opts["out"], rows)
end
