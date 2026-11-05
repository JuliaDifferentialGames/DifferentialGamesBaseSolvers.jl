# ============================================================================
# RD3G solve: Newton loop (rd3g_newton!), `_solve` entry point and solution assembly.
# Included last: it uses the layout, system and linear-solver files.
# ============================================================================

# ============================================================================
# Newton loop
# ============================================================================

# Copy of `s` with some fields replaced.
_rd3g_with(s::RD3G; kwargs...) = RD3G(; (f => getfield(s, f) for f in fieldnames(RD3G))..., kwargs...)

# Mutable record of a run, so that a caught exception still leaves the last accepted iterate.
mutable struct _RD3GRun
    it::RD3GIterate
    status::Symbol
    iters::Int
    ρ::Float64
    w::Float64
    r_trial::Float64
    hist::Dict{Symbol, Vector}
    t_assemble::Float64
    t_solve::Float64
    t_search::Float64
end

# Absolute slack of the line search's "the summed violation must not increase" test. Equality rows that are
# already satisfied sit at round-off (≈1e-16) and fluctuate by a few ulps from step to step; without the slack
# such a step is rejected even though ‖r‖ dropped by an order of magnitude.
const _RD3G_VIOLATION_SLACK = 1e-10

# Σ over the active rows of the constraint violation: max(h,0) for inequalities, |h| for equalities
# (the line-search measure); `ineq_only` keeps only the inequality part (the convergence measure).
function _rd3g_violation(lay::RD3GLayout, nodes::Vector{RD3GNode}, aset::RD3GActiveSet; ineq_only::Bool = false)
    v = 0.0
    for j in 1:lay.N+1, (k, a) in enumerate(lay.rows_at[j])
        aset.active[_rd3g_flat(lay, j, k)] || continue
        h = nodes[j].h[k]
        if lay.is_eq[a]
            ineq_only || (v += abs(h))
        else
            v += max(h, 0.0)
        end
    end
    return v
end

# Stacked constraint rows that involve only the initial state (so they live at no node: x₁ is fixed) and are
# violated at x₀. They can never be satisfied by the solver; reported in `solver_info[:infeasible_initial_rows]`.
function _rd3g_infeasible_initial_rows(game::GameProblem, lay::RD3GLayout)
    x0 = Vector{Float64}(game.initial_state)
    u0 = zeros(lay.m)
    rows = Int[]
    for (ci, c) in enumerate(lay.cons)
        v = evaluate_constraint(c, x0, u0, nothing, 1)
        for (r, a) in enumerate(lay.con_rows[ci])
            (lay.alive[a] && lay.xonly[a]) || continue
            (lay.is_eq[a] ? abs(v[r]) > 1e-9 : v[r] > 0) && push!(rows, a)
        end
    end
    return rows
end

function _rd3g_rollout!(game::GameProblem, lay::RD3GLayout, it::RD3GIterate)
    for j in 1:lay.N
        it.X[:, j+1] .= _discrete_step(game.dynamics, it.X[:, j], it.U[:, j], nothing, j, lay.dt)
    end
    return it
end

function _rd3g_update_barrier(run::_RD3GRun, solver::RD3G)
    if solver.barrier_update === :ipopt
        run.w = max(solver.tol / 10, min(solver.ipopt_κ * run.w, run.w^solver.ipopt_θ))
        run.ρ = 1 / run.w
    else
        run.ρ *= solver.ρ_factor
        run.w = 1 / run.ρ
    end
    return nothing
end

function _rd3g_newton!(run::_RD3GRun, game::GameProblem, lay::RD3GLayout, solver::RD3G, verbose::Bool, t0::Float64)
    verbose && @printf("RD3G  iter   ‖r‖          step     active  solver\n")
    for k in 1:solver.max_iter
        if time() - t0 > solver.time_limit
            run.status = :time_limit
            return nothing
        end
        run.iters = k
        it = run.it

        ta = time()
        nodes = _rd3g_nodes(game, lay, it.X, it.U; order = 2)
        aset  = _rd3g_active_set(lay, nodes, solver)
        it.μ[aset.slot_col .== 0] .= 0            # a slot restarts at 0 when its row (re)enters H⁺
        r0, _ = _rd3g_residual(game, lay, nodes, it, aset, solver; w = run.w)
        n0    = norm(r0)
        viol0 = _rd3g_violation(lay, nodes, aset)
        viol_ineq0 = _rd3g_violation(lay, nodes, aset; ineq_only = true)
        y = _rd3g_pack(lay, it, aset)
        run.t_assemble += time() - ta
        if !isfinite(n0)
            run.status = :numerical_error
            return nothing
        end

        jac_modes = (solver.jacobian === :reference && solver.fallback_full_jacobian) ?
                    (:reference, :full) : (solver.jacobian,)
        accepted = false
        linear_failed = false
        itt = it; nt = NaN; t_step = 0.0; info = nothing
        for jm in jac_modes
            sj = jm === solver.jacobian ? solver : _rd3g_with(solver; jacobian = jm)
            ta = time()
            J = _rd3g_jacobian(game, lay, nodes, it, aset, sj; w = run.w)
            run.t_assemble += time() - ta

            ts = time()
            Δ, info = _rd3g_newton_step(J, r0, sj)
            run.t_solve += time() - ts
            if !info.ok
                linear_failed = true
                continue
            end
            linear_failed = false

            tl = time()
            t_step = 1.0
            for _ in 1:solver.ls_iter
                itt = _rd3g_unpack(lay, it, aset, y .+ t_step .* Δ)
                ndt = _rd3g_nodes(game, lay, itt.X, itt.U; order = 1)
                rt, bviol = _rd3g_residual(game, lay, ndt, itt, aset, sj; w = run.w)
                nt = norm(rt)
                if isfinite(nt) && !bviol && nt <= (1 - solver.ls_α * t_step) * n0 &&
                   _rd3g_violation(lay, ndt, aset) <= viol0 + _RD3G_VIOLATION_SLACK
                    accepted = true
                    break
                end
                t_step *= solver.ls_β
            end
            run.t_search += time() - tl
            accepted && break
        end

        push!(run.hist[:residual], n0)
        push!(run.hist[:n_active], aset.nact)
        push!(run.hist[:violation], viol0)
        push!(run.hist[:barrier_weight], run.w)
        push!(run.hist[:linear_solver], info === nothing ? :none : info.used)
        push!(run.hist[:lscg_iters], info === nothing ? 0 : info.iters)
        push!(run.hist[:step_size], accepted ? t_step : 0.0)
        verbose && @printf("      %4d  %.3e  %.2e  %5d   %s\n", k, n0, accepted ? t_step : 0.0, aset.nact,
                           info === nothing ? :none : info.used)

        if !accepted
            run.status = linear_failed ? :linear_solve_failed : :line_search_failed
            return nothing
        end

        run.r_trial = nt
        run.it = itt
        _rd3g_update_barrier(run, solver)

        # converged: small residual of the accepted trial, computed with an active set that had no violated
        # inequality row at the pre-step iterate (so the residual is the plain barrier residual). The converged
        # trial is returned as is (no rollout), so the returned iterate is the one whose residual passed the test.
        if nt < solver.tol && viol_ineq0 == 0.0
            run.status = :converged
            return nothing
        end
        solver.rollout_after_step && _rd3g_rollout!(game, lay, run.it)
    end
    run.status = :max_iter
    return nothing
end

# ============================================================================
# _solve — Base interface
# ============================================================================

# DGB's forwarding method re-dispatches a GNEPSolution warm start with a ::GameSolver-typed
# solver, which misses concrete methods; intercept it here (same pattern as ALGAMES/DGSQP).
_solve(game::GameProblem{T}, solver::RD3G, warmstart::GNEPSolution{T}, verbose::Bool) where {T} =
    _solve(game, solver, WarmstartData(warmstart), verbose)

"""
    _solve(game, solver::RD3G, warmstart, verbose) -> GNEPSolution{T}

Newton iteration on the primal-dual KKT residual with the violated/satisfied constraint split, a least-squares
step and the backtracking line search of the paper (Alg. 1, 2). The initial controls are zeros or the warm start
(`warmstart.trajectories`); with `reset_duals = false` the multipliers are warm started from
`warmstart.dual_variables` (`:λ_dyn_rd3g`, `:μ_rd3g`) when their shapes match.
"""
function _solve(game::GameProblem{T}, solver::RD3G,
                warmstart::Union{Nothing, WarmstartData}, verbose::Bool) where {T}
    t0 = time()
    _rd3g_check_options(solver)
    T === Float64 || throw(ArgumentError("RD3G supports Float64 games only (got GameProblem{$T})"))

    lay = _rd3g_layout(game, solver)
    np, N, m = lay.np, lay.N, lay.m

    # ── initial iterate ─────────────────────────────────────────────────────
    U0 = zeros(m, N)
    if warmstart !== nothing && warmstart.trajectories !== nothing
        for i in 1:np
            idx = findfirst(t -> t.player_id == i, warmstart.trajectories)
            idx === nothing && continue
            Ui = warmstart.trajectories[idx].controls
            nu = min(size(Ui, 2), N)
            U0[lay.Uc[i], 1:nu] .= Ui[:, 1:nu]
        end
    end
    it = _rd3g_iterate(game, lay; U0 = U0)
    if !solver.reset_duals && warmstart !== nothing && warmstart.dual_variables !== nothing
        dv = warmstart.dual_variables
        if haskey(dv, :λ_dyn_rd3g) && length(dv[:λ_dyn_rd3g]) == np &&
           all(size(dv[:λ_dyn_rd3g][p]) == size(it.Λ[p]) for p in 1:np)
            for p in 1:np
                it.Λ[p] .= dv[:λ_dyn_rd3g][p]
            end
        end
        haskey(dv, :μ_rd3g) && length(dv[:μ_rd3g]) == lay.nslots && (it.μ .= dv[:μ_rd3g])
    end

    hist = Dict{Symbol, Vector}(:residual => Float64[], :step_size => Float64[], :n_active => Int[],
                                :violation => Float64[], :barrier_weight => Float64[],
                                :linear_solver => Symbol[], :lscg_iters => Int[])
    run = _RD3GRun(it, :max_iter, 0, solver.ρ_init, 1 / solver.ρ_init, NaN, hist, 0.0, 0.0, 0.0)
    exception = nothing
    try
        _rd3g_newton!(run, game, lay, solver, verbose, t0)
    catch e
        e isa InterruptException && rethrow()
        run.status = :numerical_error
        exception = sprint(showerror, e)
        verbose && @warn "RD3G: numerical error: $exception"
    end
    return _rd3g_assemble(game, lay, solver, run, exception, time() - t0)
end

function _rd3g_assemble(game::GameProblem{T}, lay::RD3GLayout, solver::RD3G, run::_RD3GRun,
                        exception, wall_time::Float64) where {T}
    np, N, n = lay.np, lay.N, lay.n
    it = run.it
    times = collect(range(T(0), game.time_horizon.tf, length = N + 1))

    # diagnostics at the returned iterate (fresh active set)
    resid = NaN; maxviol = NaN; nact = 0
    try
        nodes = _rd3g_nodes(game, lay, it.X, it.U; order = 1)
        aset  = _rd3g_active_set(lay, nodes, solver)
        r, _  = _rd3g_residual(game, lay, nodes, it, aset, solver; w = run.w)
        resid = norm(r); nact = aset.nact
        maxviol = maximum((max(h, 0.0) for nd in nodes for h in nd.h); init = 0.0)
    catch
    end

    trajectories = map(1:np) do i
        obj = get_objective(game, i)
        if obj.stage_cost isa LQStageCost && lay.separable_state
            srng = lay.soff[i]+1 : lay.soff[i]+lay.sdim[i]
            X_list = [it.X[srng, k] for k in 1:N+1]
        else
            X_list = [it.X[:, k] for k in 1:N+1]
        end
        U_list = obj.stage_cost isa LQStageCost ? [it.U[lay.Uc[i], k] for k in 1:N] : [it.U[:, k] for k in 1:N]
        c_i = try
            total_cost(obj, X_list, U_list, nothing)
        catch
            NaN          # e.g. after a numerical error inside the cost itself
        end
        Trajectory{T}(i, copy(it.X), it.U[lay.Uc[i], :], times, T(c_i))
    end
    strategy = OpenLoopStrategy([it.U[lay.Uc[i], :] for i in 1:np], copy(lay.cdim), times)

    info = Dict{Symbol, Any}(
        :status          => run.status,
        :residual        => resid,
        :residual_trial  => run.r_trial,
        :max_violation   => maxviol,
        :n_active        => nact,
        :barrier_weight  => run.w,
        :multiplier_mode => solver.multiplier_mode,
        :infeasible_initial_rows => _rd3g_infeasible_initial_rows(game, lay),
        :state_formulation => lay.state_form,
        :history         => run.hist,
        :timing          => (assemble = run.t_assemble, solve = run.t_solve, line_search = run.t_search),
        :dual_variables  => Dict{Symbol, Any}(
            :λ_dyn_rd3g => [copy(L) for L in it.Λ],
            :μ_rd3g     => copy(it.μ),
            :ρ_rd3g     => run.ρ,
        ),
    )
    exception === nothing || (info[:exception] = exception)
    return GNEPSolution(game, trajectories;
        state_trajectory = copy(it.X), strategy = strategy, equilibrium_type = :OpenLoopNash,
        converged = run.status === :converged, iterations = run.iters, solve_time = wall_time,
        solver_info = info)
end
