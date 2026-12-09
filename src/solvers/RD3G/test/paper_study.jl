# ============================================================================
# RD3G scaling study (reduced replication of Table I of Zhang & Tsiotras, ICRA 2025).
#
# Solves the N-car merging benchmark (`CAR_MERGING_*`, DifferentialGamesBenchmarks) for N = 2…8 over several
# random initial conditions with RD3G (reference settings, and with a sparse QR step) and ALGAMES, and reports
# convergence rate and the mean solve time of the converged runs, as in the paper (which averages 100 runs;
# paper timings for RD3G: 18 29 83 137 226 339 430 ms for 2…8 cars, ALGAMES 48 95 198 366 653 1103 1833 ms,
# iLQGame 324 505 657 829 1037 2253 N/C — measured with a C++/Eigen implementation on an i7-7700k).
#
# Needs DifferentialGamesBenchmarks. Run from an environment that has it, e.g.
#
#     julia --project=<env with the three packages> src/solvers/RD3G/test/paper_study.jl \
#           [--cars 2:8] [--seeds 20] [--algames-max 5] [--algames-seeds 5] [--out rd3g_scaling.csv]
#
# Absolute times are not comparable with the paper (different language, hardware and initial conditions: the
# reference draws unseeded random states; here the seed is the run index). Report the trend, not the numbers.
# ============================================================================

using DifferentialGamesBase
using DifferentialGamesBaseSolvers
using DifferentialGamesBenchmarks
import Statistics
using Printf

function parse_args(args)
    opts = Dict{String, String}("cars" => "2:8", "seeds" => "20", "algames-max" => "5", "algames-seeds" => "5", "out" => "")
    i = 1
    while i <= length(args)
        a = args[i]
        startswith(a, "--") && i < length(args) || error("bad arguments: $args")
        opts[a[3:end]] = args[i+1]
        i += 2
    end
    return opts
end

"""
    run_study(; cars = 2:8, seeds = 20, algames_max = 5) -> Vector{NamedTuple}

One row per (solver, number of cars): `converged` runs out of `seeds`, mean solve time (ms) and iterations over the
converged runs, and the worst minimum separation (exclusion radius is 2).
"""
function run_study(; cars = 2:8, seeds = 20, algames_max = 5, algames_seeds = seeds)
    solvers = Pair{String, Any}[
        "RD3G reference"  => RD3G(),
        "RD3G qr"         => RD3G(linear_solver = :qr),
        "ALGAMES"         => ALGAMES(),
    ]
    rows = NamedTuple[]
    for n in cars, (name, solver) in solvers
        name == "ALGAMES" && n > algames_max && continue
        # compile on a small instance so that timings exclude it
        solve(car_merging_game(min(n, 3), CarMergingParameters(seed = 0)), solver)
        times = Float64[]; iters = Int[]; ok = 0; minsep = Inf
        nruns = name == "ALGAMES" ? algames_seeds : seeds
        for seed in 1:nruns
            g = car_merging_game(n, CarMergingParameters(seed = seed))
            t = @elapsed sol = solve(g, solver)
            if sol.converged
                ok += 1; push!(times, 1000t); push!(iters, sol.iterations)
                minsep = min(minsep, car_merging_min_separation(g, sol))
            end
        end
        push!(rows, (solver = name, cars = n, converged = ok, runs = nruns,
                     time_ms = isempty(times) ? NaN : Statistics.mean(times), iterations = isempty(iters) ? NaN : Statistics.mean(iters),
                     min_separation = minsep))
        @printf("%-15s %d cars: %2d/%d converged, %8.1f ms, %5.1f iterations, min separation %.3f\n",
                name, n, ok, nruns, rows[end].time_ms, rows[end].iterations, minsep)
        flush(stdout)
    end
    return rows
end

function write_csv(path, rows)
    open(path, "w") do io
        println(io, "solver,cars,converged,runs,time_ms,iterations,min_separation")
        for r in rows
            println(io, join((r.solver, r.cars, r.converged, r.runs, r.time_ms, r.iterations, r.min_separation), ","))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    opts = parse_args(ARGS)
    rows = run_study(; cars = eval(Meta.parse(opts["cars"])), seeds = parse(Int, opts["seeds"]),
                     algames_max = parse(Int, opts["algames-max"]), algames_seeds = parse(Int, opts["algames-seeds"]))
    isempty(opts["out"]) || write_csv(opts["out"], rows)
end
