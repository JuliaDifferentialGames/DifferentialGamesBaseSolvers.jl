# ============================================================================
# RD3G tests
#
# Cat 0 — Unit:       options, presets, layout (owners, node sets, dimensions), derivative providers
# Cat 1 — Derivatives: finite-difference checks of the residual Jacobian (:full exact, :reference blockwise)
# Cat 0 — Linear solvers: LSCG, sparse QR/LU step, column dropping
# Cat 2 — Known equilibria: unconstrained LQ games against an independent dense KKT solve and ALGAMES
# Cat 3 — Constrained cross-check against DGSQP, best-response gap
# Cat 4 — Interface:  capabilities, status codes, warm start, history
#
# The merging benchmark (Cat 5) follows with the benchmark case.
# ============================================================================

using Test
using LinearAlgebra
using DifferentialGamesBase
using DifferentialGamesBaseSolvers

import DifferentialGamesBaseSolvers: _rd3g_check_options, _rd3g_layout, _rd3g_iterate, _rd3g_nodes,
    _rd3g_active_set, _rd3g_residual, _rd3g_jacobian, _rd3g_pack, _rd3g_unpack, _rd3g_dims,
    _rd3g_con_hessians, _rd3g_stage_derivs, _rd3g_terminal_derivs, _rd3g_lscg, _rd3g_qr, _rd3g_newton_step, _rd3g_step_and_jacobian
using SparseArrays
using Random
using ForwardDiff

# Small shared-state LQ game (two players, scalar controls), same structure as the DGSQP tests.
function rd3g_double_integrator_lq(; N = 8, dt = 0.1)
    A = [1.0 dt; 0.0 1.0]
    B = [reshape([0.5dt^2; dt], 2, 1), reshape([0.25dt^2; 0.5dt], 2, 1)]
    Q = [Matrix(1.0I, 2, 2), Matrix(2.0I, 2, 2)]
    R = [Matrix(1.0I, 1, 1), Matrix(0.5I, 1, 1)]
    Qf = [Matrix(5.0I, 2, 2), Matrix(3.0I, 2, 2)]
    return LQGameProblem(A, B, Q, R, Qf, [1.0, 0.0], dt * N; dt = dt)
end

# Shared-state LQ game with state–control cross terms M (so the mixed blocks of the Jacobian are nonzero).
function rd3g_lq_cross_game(; N = 4, dt = 0.1, M = true)
    A = [1.0 dt; 0.0 1.0]
    B = [reshape([0.5dt^2; dt], 2, 1), reshape([0.25dt^2; 0.5dt], 2, 1)]
    Q = [Matrix(1.0I, 2, 2), Matrix(2.0I, 2, 2)]
    R = [Matrix(1.0I, 1, 1), Matrix(0.5I, 1, 1)]
    Qf = [Matrix(5.0I, 2, 2), Matrix(3.0I, 2, 2)]
    Ms = M ? [reshape([0.3, -0.2], 2, 1), reshape([0.1, 0.4], 2, 1)] : [zeros(2, 1), zeros(2, 1)]
    return LQGameProblem(A, B, Q, R, Qf, [1.0, 0.0], dt * N; dt = dt, M = Ms)
end

# Two unicycles (separable nonlinear dynamics, nonlinear costs with a state–control cross term), control bounds
# per player and a shared proximity constraint; `extra` adds further private constraints to player 1.
function rd3g_unicycle_game(; N = 4, dt = 0.2, extra = Any[])
    dyn(xi, ui, p, t) = [xi[3] * cos(xi[4]), xi[3] * sin(xi[4]), ui[1], ui[2]]
    function player(i, x0, goal)
        o = 4 * (i - 1); oc = 2 * (i - 1)
        stage = NonlinearStageCost((x, u, p, t) -> 0.1 * sum(abs2, u[oc+1:oc+2]) +
                0.5 * ((x[o+1] - goal[1])^2 + (x[o+2] - goal[2])^2) + 0.05 * x[o+3] * x[o+4] * u[oc+1])
        term = NonlinearTerminalCost((x, p) -> 2.0 * ((x[o+1] - goal[1])^2 + (x[o+2] - goal[2])^2))
        cons = Any[ControlBounds(i; control_offset = oc, control_dim = 2, lower = [-1.0, -1.0], upper = [1.0, 1.0])]
        i == 1 && append!(cons, extra)
        return PlayerSpec(i, 4, 2, x0, dyn, PlayerObjective(i, stage, term), cons)
    end
    prox = ProximityConstraint([1, 2]; i_offset = 0, j_offset = 4, pos_dim = 2, d_min = 1.0)
    return PDGNEProblem([player(1, [0.0, 0.0, 0.5, 0.0], [2.0, 0.0]), player(2, [2.0, 0.3, 0.5, 3.14], [0.0, 0.3])],
                        AbstractSharedConstraint[prox], N * dt, dt)
end

# Three single integrators in the plane with ONE shared constraint of three rows (pairs 12, 13, 23), as in the hallway case.
function rd3g_three_agent_game(; N = 3, dt = 0.2)
    dyn = (xi, ui, p, t) -> ui
    function player(i, x0)
        o = 2 * (i - 1)
        stage = NonlinearStageCost((x, u, p, t) -> 0.1 * sum(abs2, u[o+1:o+2]) + 0.2 * sum(abs2, x[o+1:o+2]))
        term = NonlinearTerminalCost((x, p) -> sum(abs2, x[o+1:o+2]))
        return PlayerSpec(i, 2, 2, x0, dyn, PlayerObjective(i, stage, term), Any[])
    end
    d2(x, a, b) = sum(abs2, x[2a-1:2a] - x[2b-1:2b])
    sep = SharedInequality([1, 2, 3]; func = (x, u, p, t) -> [1.0 - d2(x, 1, 2), 1.0 - d2(x, 1, 3), 1.0 - d2(x, 2, 3)], dim = 3)
    return PDGNEProblem([player(1, [0.0, 0.0]), player(2, [1.0, 0.0]), player(3, [0.0, 3.0])],
                        AbstractSharedConstraint[sep], N * dt, dt)
end

# Random iterate for derivative checks: perturbed rollout, random controls and multipliers.
function rd3g_random_iterate(game, lay; seed = 1, noise = 0.5, zero_λ = false)
    rng = Random.Xoshiro(seed)
    it = _rd3g_iterate(game, lay)
    it.X[:, 2:end] .+= noise .* randn(rng, size(it.X, 1), lay.N)
    it.U .= 1.5 .* randn(rng, size(it.U)...)
    for L in it.Λ
        L .= zero_λ ? 0.0 : randn(rng, size(L)...)
    end
    it.μ .= randn(rng, length(it.μ))
    return it
end

# Residual, analytic Jacobian and central-difference Jacobian at a random iterate (active set frozen).
function rd3g_fd_check(game, solver; seed = 1, w = 0.05, ε = 1e-6, noise = 0.5, zero_λ = false)
    lay = _rd3g_layout(game, solver)
    it  = rd3g_random_iterate(game, lay; seed, noise, zero_λ)
    nodes2 = _rd3g_nodes(game, lay, it.X, it.U; order = 2)
    aset = _rd3g_active_set(lay, nodes2, solver)
    J  = Matrix(_rd3g_jacobian(game, lay, nodes2, it, aset, solver; w))
    y  = _rd3g_pack(lay, it, aset)
    function res(yy)
        itk = _rd3g_unpack(lay, it, aset, yy)
        nd = _rd3g_nodes(game, lay, itk.X, itk.U; order = 1)
        _rd3g_residual(game, lay, nd, itk, aset, solver; w)[1]
    end
    nr, nc = _rd3g_dims(lay, aset.nact)
    Jfd = zeros(nr, nc)
    for k in 1:nc
        e = zeros(nc); e[k] = ε
        Jfd[:, k] = (res(y + e) - res(y - e)) / (2ε)
    end
    return (; lay, aset, J, Jfd, nr, nc)
end

# Entries of the stationarity rows that pair a state with a control: the blocks the reference Jacobian drops.
function rd3g_mixed_mask(lay, nact)
    nr, nc = _rd3g_dims(lay, nact)
    mask = falses(nr, nc)
    n, m, N = lay.n, lay.m, lay.N
    for p in 1:lay.np, j in 1:N+1
        for ri in eachindex(lay.R[p]), j2 in 1:N, c in 1:m
            j == j2 || continue
            j >= 2 && (mask[DifferentialGamesBaseSolvers._rd3g_sxrow(lay, p, j, ri),
                            DifferentialGamesBaseSolvers._rd3g_ucol(lay, j, c)] = true)
        end
        for ci in eachindex(lay.Uc[p]), s in 1:n
            j <= N && j >= 2 && (mask[DifferentialGamesBaseSolvers._rd3g_surow(lay, p, j, ci),
                                       DifferentialGamesBaseSolvers._rd3g_xcol(lay, j, s)] = true)
        end
    end
    return mask
end

# Two single integrators swapping lanes, control bounds and a collision constraint (as in the DGSQP tests).
function rd3g_lane_swap_game(; tf = 2.0, dt = 0.1, goal_x = 3.0)
    dyn = (xi, ui, p, t) -> ui
    function player(i, x0, goal)
        o = 2 * (i - 1)
        stage = NonlinearStageCost((x, u, p, t) -> 0.01 * sum(abs2, u[o+1:o+2]); is_separable = true)
        term = NonlinearTerminalCost((x, p) -> 10.0 * ((x[o+1] - goal[1])^2 + (x[o+2] - goal[2])^2))
        bounds = control_bounds(i; control_offset = o, control_dim = 2, lower = [-2.0, -2.0], upper = [2.0, 2.0])
        return PlayerSpec(i, 2, 2, x0, dyn, PlayerObjective(i, stage, term), [bounds])
    end
    sep = SharedInequality([1, 2]; func = (x, u, p, t) -> [1.5^2 - sum(abs2, x[1:2] - x[3:4])], dim = 1)
    return PDGNEProblem([player(1, [0.0, 2.0], [goal_x, -2.0]), player(2, [0.0, -1.5], [goal_x, 2.0])],
                        [sep], tf, dt)
end

# Largest entry-wise difference of two solutions' state trajectories.
state_diff(a, b) = a.state_trajectory - b.state_trajectory

# Two scalar single integrators tracking the same goal under a shared linear constraint x₁ + x₂ ≤ 1:
# a convex generalized Nash problem whose KKT points are equilibria.
function rd3g_coupled_integrators_game(; tf = 1.0, dt = 0.1)
    dyn = (xi, ui, p, t) -> ui
    function player(i, x0)
        stage = NonlinearStageCost((x, u, p, t) -> 0.1 * u[i]^2 + (x[i] - 1.0)^2)
        term  = NonlinearTerminalCost((x, p) -> 5.0 * (x[i] - 1.0)^2)
        return PlayerSpec(i, 1, 1, [x0], dyn, PlayerObjective(i, stage, term), Any[])
    end
    sep = SharedInequality([1, 2]; func = (x, u, p, t) -> [x[1] + x[2] - 1.0], dim = 1)
    return PDGNEProblem([player(1, 0.0), player(2, 0.0)], [sep], tf, dt)
end

# Two single integrators that START inside the exclusion distance (d_min = 1.5, initial gap 1.0), so the shared
# constraint is violated at every node of the initial rollout: it begins in H⁺ and must leave it.
function rd3g_close_start_game(; d_min = 1.5, gap = 1.0)
    dyn = (xi, ui, p, t) -> ui
    function player(i, x0, goal)
        o = 2 * (i - 1)
        stage = NonlinearStageCost((x, u, p, t) -> 0.05 * sum(abs2, u[o+1:o+2]) + 0.5 * sum(abs2, x[o+1:o+2] .- goal))
        term = NonlinearTerminalCost((x, p) -> 5.0 * sum(abs2, x[o+1:o+2] .- goal))
        return PlayerSpec(i, 2, 2, x0, dyn, PlayerObjective(i, stage, term), Any[])
    end
    sep = SharedInequality([1, 2]; func = (x, u, p, t) -> [d_min^2 - sum(abs2, x[1:2] - x[3:4])], dim = 1)
    return PDGNEProblem([player(1, [0.0, 0.0], [0.0, 0.2]), player(2, [gap, 0.0], [gap, -0.2])], [sep], 1.0, 0.1)
end

# Open-loop Nash equilibrium of an unconstrained game by an independent dense solve: the stacked controls U
# satisfy G(U) = [∇_{U_p} J_p(U)]_p = 0, and G is affine for an LQ game, so K = ∂G/∂U (ForwardDiff) and U = −K⁻¹ G(0).
function rd3g_dense_open_loop_nash(game)
    N, np = n_steps(game), game.n_players
    cdim = game.metadata.control_dims
    n = total_state_dim(game.dynamics); m = sum(cdim)
    dt = game.time_horizon.dt
    function costs(Uvec)
        U = reshape(Uvec, m, N)
        X = Vector{Any}(undef, N + 1); X[1] = game.initial_state
        for k in 1:N
            X[k+1] = DifferentialGamesBaseSolvers._discrete_step(game.dynamics, X[k], U[:, k], nothing, k, dt)
        end
        map(1:np) do i
            obj = get_objective(game, i)
            ur = game.metadata.control_offsets[i] + 1 : game.metadata.control_offsets[i] + cdim[i]
            sum_ = zero(eltype(Uvec))
            for k in 1:N
                sum_ += evaluate_stage_cost(obj.stage_cost, X[k], U[ur, k], nothing, k)
            end
            obj.scaling * (sum_ + evaluate_terminal_cost(obj.terminal_cost, X[N+1], nothing))
        end
    end
    function G(Uvec)
        vcat([begin
                  gi = ForwardDiff.gradient(V -> costs(V)[i], Uvec)
                  U_idx = vcat([ (k-1)*m + game.metadata.control_offsets[i] .+ (1:cdim[i]) for k in 1:N ]...)
                  gi[U_idx]
              end for i in 1:np]...)
    end
    # G is ordered player-major, Uvec time-major; K is square, so K·Uvec = −G(0) needs no permutation
    U0 = zeros(m * N)
    Uvec = -(ForwardDiff.jacobian(G, U0) \ G(U0))
    return reshape(Uvec, m, N)
end

@testset "RD3G" begin

# ── Cat 0 ───────────────────────────────────────────────────────────────────
@testset "Cat 0: options" begin
    @testset "defaults are the reference behaviour" begin
        s = RD3G()
        @test s.tol == 5e-4 && s.max_iter == 30
        @test s.ρ_init == 20.0 && s.ρ_factor == 1.0          # constant barrier, as in the reference
        @test s.ls_α == 0.1 && s.ls_β == 0.5 && s.ls_iter == 20
        @test s.linear_solver === :lscg_qr && s.lscg_tol == 1e-5
        @test s.multiplier_mode === :per_player && s.jacobian === :reference
        @test s.rollout_after_step && s.barrier_update === :geometric
        @test s.terminal_constraints
        @test _rd3g_check_options(s) === nothing
    end

    @testset "reference preset sets every field explicitly" begin
        cpp = rd3g_reference_options()
        py  = rd3g_reference_options(variant = :python)
        # the C++ and Python references differ in the barrier cap and in dropping empty rows
        @test cpp.barrier_cap == 1e10 && !cpp.drop_empty_rows
        @test py.barrier_cap == 1e20 && py.drop_empty_rows
        # apart from those, the preset equals the defaults of a fresh RD3G
        d = RD3G(; drop_empty_rows = false)
        @test all(getfield(cpp, f) == getfield(d, f) for f in fieldnames(RD3G))
        # keyword arguments override
        @test rd3g_reference_options(tol = 1e-6).tol == 1e-6
        @test_throws ArgumentError rd3g_reference_options(variant = :julia)
    end

    @testset "paper preset enables the IPOPT barrier schedule" begin
        p = rd3g_paper_options()
        @test p.barrier_update === :ipopt && p.ipopt_κ == 0.2 && p.ipopt_θ == 1.5
        @test _rd3g_check_options(p) === nothing
        @test rd3g_paper_options(ρ_init = 5.0).ρ_init == 5.0
    end

    @testset "invalid options are rejected" begin
        @test_throws ArgumentError _rd3g_check_options(RD3G(tol = 0.0))
        @test_throws ArgumentError _rd3g_check_options(RD3G(max_iter = 0))
        @test_throws ArgumentError _rd3g_check_options(RD3G(ρ_init = -1.0))
        @test_throws ArgumentError _rd3g_check_options(RD3G(ls_α = 1.0))
        @test_throws ArgumentError _rd3g_check_options(RD3G(ls_β = 0.0))
        @test_throws ArgumentError _rd3g_check_options(RD3G(ipopt_κ = 1.5))
        @test_throws ArgumentError _rd3g_check_options(RD3G(ipopt_θ = 1.0))
        @test_throws ArgumentError _rd3g_check_options(RD3G(linear_solver = :cholesky))
        @test_throws ArgumentError _rd3g_check_options(RD3G(state_formulation = :joint))
        @test_throws ArgumentError _rd3g_check_options(RD3G(multiplier_mode = :none))
        @test_throws ArgumentError _rd3g_check_options(RD3G(jacobian = :approx))
        @test_throws ArgumentError _rd3g_check_options(RD3G(barrier_update = :fiacco))
        # LU needs the square (shared-multiplier) system
        @test_throws ArgumentError _rd3g_check_options(RD3G(linear_solver = :lu))
        @test _rd3g_check_options(RD3G(linear_solver = :lu, multiplier_mode = :shared)) === nothing
    end
end


# ── Cat 0: layout ────────────────────────────────────────────────────────────
@testset "Cat 0: layout" begin
    @testset "formulation is chosen by dynamics type and dimensions are square" begin
        for (game, form) in ((rd3g_lq_cross_game(), :full_state), (rd3g_unicycle_game(), :own_block))
            for mm in (:per_player, :shared)
                lay = _rd3g_layout(game, RD3G(multiplier_mode = mm))
                @test lay.state_form === form
                for nact in (0, 3, 7)
                    nr, nc = _rd3g_dims(lay, nact)
                    @test nr == nc
                end
            end
        end
        @test_throws ArgumentError _rd3g_layout(rd3g_lq_cross_game(), RD3G(state_formulation = :own_block))
        # the full-state formulation is also valid for separable dynamics
        lay_full = _rd3g_layout(rd3g_unicycle_game(), RD3G(state_formulation = :full_state))
        @test lay_full.state_form === :full_state
        @test all(r -> r == 1:lay_full.n, lay_full.R)
    end

    @testset "owners are refined per row of a shared constraint" begin
        lay = _rd3g_layout(rd3g_three_agent_game(), RD3G())
        @test lay.owners == [[1, 2], [1, 3], [2, 3]]
        @test lay.curved[1]
        @test sort(lay.supp[1]) == 1:6
        # shared multiplier mode: one slot per row; per-player: one per owner
        lay_sh = _rd3g_layout(rd3g_three_agent_game(), RD3G(multiplier_mode = :shared))
        lay_pp = _rd3g_layout(rd3g_three_agent_game(), RD3G(multiplier_mode = :per_player))
        @test lay_sh.nslots == lay_sh.nflat
        @test lay_pp.nslots == 2 * lay_pp.nflat
    end

    @testset "node sets: x-only rows skip node 1, control rows skip node N+1; infinite rows are masked" begin
        sb = StateBounds(1; state_offset = 0, state_dim = 4,
                         lower = [-Inf, -1.0, -Inf, -Inf], upper = [Inf, Inf, Inf, Inf])
        game = rd3g_unicycle_game(extra = Any[sb])
        lay = _rd3g_layout(game, RD3G())
        N = lay.N
        # stacked rows: ControlBounds(1) 4, StateBounds 8, ControlBounds(2) 4, Proximity 1
        @test lay.nrow == 17
        @test count(lay.alive) == 4 + 1 + 4 + 1          # only the finite lower bound of StateBounds survives
        sb_alive = [a for a in lay.con_rows[2] if lay.alive[a]]
        @test length(sb_alive) == 1 && lay.xonly[sb_alive[1]]
        ctl = lay.con_rows[1]
        @test all(!lay.xonly[a] for a in ctl)
        @test all(a -> a in lay.rows_at[1], ctl)                 # control rows at node 1 …
        @test all(a -> !(a in lay.rows_at[N+1]), ctl)            # … but not at node N+1
        @test !(sb_alive[1] in lay.rows_at[1])                   # x-only row not at node 1 (x₁ fixed)
        @test sb_alive[1] in lay.rows_at[N+1]                    # but at the terminal node
        prox = lay.con_rows[end][1]
        @test lay.xonly[prox] && !(prox in lay.rows_at[1]) && prox in lay.rows_at[N+1]
        lay_nt = _rd3g_layout(game, RD3G(terminal_constraints = false))
        @test !(prox in lay_nt.rows_at[N+1]) && isempty(lay_nt.rows_at[N+1])
    end

    @testset "constraint Hessians agree with finite differences of the analytic Jacobian" begin
        game = rd3g_unicycle_game()
        lay = _rd3g_layout(game, RD3G())
        c = lay.cons[end]                                    # ProximityConstraint
        n, m = lay.n, lay.m
        rng = Random.Xoshiro(3)
        z = vcat(randn(rng, n), randn(rng, m))
        Hc = _rd3g_con_hessians(c, z, n, lay.supp[end], 1, 1)        # restricted to the constraint's support
        H = zeros(n + m, n + m); H[lay.supp[end], lay.supp[end]] .= Hc[1, :, :]
        ε = 1e-6
        Hfd = zeros(n + m, n + m)
        for k in 1:n+m
            e = zeros(n + m); e[k] = ε
            Jp = hcat(constraint_jacobian(c, (z + e)[1:n], (z + e)[n+1:end], nothing, 1)...)
            Jm = hcat(constraint_jacobian(c, (z - e)[1:n], (z - e)[n+1:end], nothing, 1)...)
            Hfd[:, k] = (Jp - Jm)[1, :] / 2ε
        end
        @test H ≈ Hfd atol = 1e-6
        @test H ≈ H' atol = 1e-12
    end

    @testset "cost derivatives: LQ (shared and private slices) vs generic" begin
        game = rd3g_lq_cross_game()
        lay = _rd3g_layout(game, RD3G())
        x = [0.3, -0.7]; u = [0.4, -0.2]
        for i in 1:2
            g, Hc, hs = _rd3g_stage_derivs(game, lay, i, x, u, 2; order = 2)
            H = zeros(4, 4); H[hs, hs] .= Hc                          # embed the support-restricted Hessian
            obj = get_objective(game, i)
            ur = lay.Uc[i]
            f = z -> evaluate_stage_cost(obj.stage_cost, z[1:2], z[3:3+length(ur)-1], nothing, 2)
            zi = vcat(x, u[ur])
            gz = ForwardDiff.gradient(f, zi)
            @test g[1:2] ≈ gz[1:2] && g[2 .+ collect(ur)] ≈ gz[3:end]
            Hz = ForwardDiff.hessian(f, zi)
            @test H[1:2, 1:2] ≈ Hz[1:2, 1:2]
            @test H[2 .+ collect(ur), 2 .+ collect(ur)] ≈ Hz[3:end, 3:end]
            @test H[1:2, 2 .+ collect(ur)] ≈ Hz[1:2, 3:end]
            @test H ≈ H'
            gt, Htc, hst = _rd3g_terminal_derivs(game, lay, i, x; order = 2)
            Ht = zeros(4, 4); Ht[hst, hst] .= Htc
            @test gt[1:2] ≈ obj.terminal_cost.Qf * x + obj.terminal_cost.qf
            @test Ht[1:2, 1:2] ≈ obj.terminal_cost.Qf
            @test all(iszero, gt[3:end]) && all(iszero, Ht[3:end, :])
        end
    end

    @testset "per-player step and Jacobian equal the joint ones (block-diagonal for separable dynamics)" begin
        for game in (rd3g_unicycle_game(), rd3g_lane_swap_game(), rd3g_lq_cross_game())
            lay = _rd3g_layout(game, RD3G())
            rng = Random.Xoshiro(5)
            x = randn(rng, lay.n); u = randn(rng, lay.m)
            f, A, B = _rd3g_step_and_jacobian(game, lay, x, u, 3)
            @test f ≈ DifferentialGamesBaseSolvers._discrete_step(game.dynamics, x, u, nothing, 3, lay.dt)
            A0, B0 = DifferentialGamesBaseSolvers._dyn_jac_discrete(game.dynamics, x, u, lay.n, 3, lay.dt)
            @test A ≈ A0 atol = 1e-10
            @test B ≈ B0 atol = 1e-10
        end
    end

    @testset "pack/unpack round trip keeps x₁ and inactive slots" begin
        game = rd3g_unicycle_game()
        lay = _rd3g_layout(game, RD3G())
        it = rd3g_random_iterate(game, lay)
        nodes = _rd3g_nodes(game, lay, it.X, it.U; order = 1)
        aset = _rd3g_active_set(lay, nodes, RD3G())
        y = _rd3g_pack(lay, it, aset)
        @test length(y) == _rd3g_dims(lay, aset.nact)[2]
        it2 = _rd3g_unpack(lay, rd3g_random_iterate(game, lay; seed = 9), aset, y)
        @test it2.X[:, 2:end] ≈ it.X[:, 2:end] && it2.U ≈ it.U
        @test all(it2.Λ[p] ≈ it.Λ[p] for p in 1:lay.np)
        act = findall(>(0), aset.slot_col)
        @test it2.μ[act] ≈ it.μ[act]
        @test it2.X[:, 1] ≈ game.initial_state
    end
end

# ── Cat 1: derivative checks ─────────────────────────────────────────────────
@testset "Cat 1: Jacobian vs finite differences" begin
    games = ("LQ with state-control cross term" => rd3g_lq_cross_game(),
             "unicycles, bounds + proximity"    => rd3g_unicycle_game(),
             "three agents, one 3-row constraint" => rd3g_three_agent_game())
    @testset "jacobian = :full is exact: $name, $mm" for (name, game) in games, mm in (:per_player, :shared)
        out = rd3g_fd_check(game, RD3G(jacobian = :full, multiplier_mode = mm))
        @test out.nr == out.nc
        @test maximum(abs, out.J - out.Jfd) < 1e-6 * max(1, maximum(abs, out.Jfd))
    end

    @testset "active set mixes H⁺ and H⁻ (barrier rows present)" begin
        game = rd3g_unicycle_game()
        out = rd3g_fd_check(game, RD3G(jacobian = :full))
        total = out.lay.nflat
        @test 0 < count(out.aset.active) < total
        out2 = rd3g_fd_check(game, RD3G(jacobian = :full, tol_active = 0.5))
        @test count(out2.aset.active) > count(out.aset.active)
        @test maximum(abs, out2.J - out2.Jfd) < 1e-6 * max(1, maximum(abs, out2.Jfd))
    end

    @testset "state_formulation = :full_state is exact for separable dynamics too" begin
        out = rd3g_fd_check(rd3g_unicycle_game(), RD3G(jacobian = :full, state_formulation = :full_state))
        @test out.nr == out.nc
        @test maximum(abs, out.J - out.Jfd) < 1e-6 * max(1, maximum(abs, out.Jfd))
    end

    @testset "jacobian = :reference drops exactly the mixed state–control entries (linear dynamics)" begin
        game = rd3g_lq_cross_game()
        full = rd3g_fd_check(game, RD3G(jacobian = :full))
        ref  = rd3g_fd_check(game, RD3G(jacobian = :reference))
        mask = rd3g_mixed_mask(ref.lay, ref.aset.nact)
        @test any(mask) && any(!iszero, full.J[mask])          # the cross term M makes them nonzero
        @test ref.J[.!mask] ≈ full.J[.!mask]
        @test all(iszero, ref.J[mask])
        # without a cross term nothing is dropped: reference == exact
        g0 = rd3g_lq_cross_game(M = false)
        out0 = rd3g_fd_check(g0, RD3G(jacobian = :reference))
        @test maximum(abs, out0.J - out0.Jfd) < 1e-6
    end

    @testset "jacobian = :reference also drops λ·∂²f (nonlinear dynamics); λ = 0 removes that term" begin
        game = rd3g_unicycle_game()
        full0 = rd3g_fd_check(game, RD3G(jacobian = :full); zero_λ = true)
        ref0  = rd3g_fd_check(game, RD3G(jacobian = :reference); zero_λ = true)
        mask  = rd3g_mixed_mask(ref0.lay, ref0.aset.nact)
        @test ref0.J[.!mask] ≈ full0.J[.!mask]                 # with λ = 0 only the mixed blocks differ
        full = rd3g_fd_check(game, RD3G(jacobian = :full))
        ref  = rd3g_fd_check(game, RD3G(jacobian = :reference))
        @test maximum(abs, (full.J - ref.J)[.!mask]) > 1e-3     # λ ≠ 0: the λ·∂²f blocks differ
    end

    @testset "residual is finite and flags barrier crossings" begin
        game = rd3g_unicycle_game()
        solver = RD3G()
        lay = _rd3g_layout(game, solver)
        it = _rd3g_iterate(game, lay)
        nodes = _rd3g_nodes(game, lay, it.X, it.U; order = 1)
        aset = _rd3g_active_set(lay, nodes, solver)
        r, bv = _rd3g_residual(game, lay, nodes, it, aset, solver; w = 0.05)
        @test all(isfinite, r) && !bv
        # freeze that active set and move the agents on top of each other: a barrier row is crossed
        it2 = copy(it)
        it2.X[1:2, 2:end] .= it2.X[5:6, 2:end]
        nodes2 = _rd3g_nodes(game, lay, it2.X, it2.U; order = 1)
        r2, bv2 = _rd3g_residual(game, lay, nodes2, it2, aset, solver; w = 0.05)
        @test bv2 && all(isfinite, r2)
    end
end

# ── Cat 0: linear solvers ────────────────────────────────────────────────────
@testset "Cat 0: linear solvers" begin
    rng = Random.Xoshiro(11)
    # square system with a duplicated row and column (the per-player pair-constraint structure), consistent rhs
    function dup_system(n)
        A = Matrix(sprandn(rng, n, n, 0.3) + 5I)
        A[n, :] = A[n-1, :]; A[:, n] = A[:, n-1]
        b = randn(rng, n); b[n] = b[n-1]
        return sparse(A), b
    end

    @testset "LSCG matches \\ on a full-rank system" begin
        A = sparse(sprandn(rng, 30, 20, 0.4) + [5I(20); zeros(10, 20)])
        b = randn(rng, 30)
        x, ok, it = _rd3g_lscg(A, b; tol = 1e-12)
        @test ok && it <= 40
        @test x ≈ Matrix(A) \ b atol = 1e-8
    end

    @testset "LSCG returns the minimum-norm solution of a consistent rank-deficient system" begin
        A, b = dup_system(25)
        x, ok, _ = _rd3g_lscg(A, b; tol = 1e-12)
        @test ok
        @test x ≈ pinv(Matrix(A)) * b atol = 1e-7
    end

    @testset "LSCG reports non-convergence and the zero rhs" begin
        A, b = dup_system(25)
        _, ok, it = _rd3g_lscg(A, b; tol = 1e-12, maxit = 1)
        @test !ok && it == 1
        x0, ok0, it0 = _rd3g_lscg(A, zeros(25))
        @test ok0 && it0 == 0 && all(iszero, x0)
    end

    @testset "regularized QR returns the minimum-norm solution (wide, rank-deficient, badly scaled)" begin
        # minimum norm in the column-scaled variables x = D y, D = diag(1/‖A_j‖): x = D · pinv(A D) · b
        A = sparse(randn(rng, 6, 15)); b = randn(rng, 6)
        cn = [norm(A[:, j]) for j in 1:15]
        x = _rd3g_qr(A, b)
        @test norm(A * x - b) < 1e-6 * norm(b)         # consistent
        @test x ≈ (pinv(Matrix(A) * Diagonal(1 ./ cn)) * b) ./ cn atol = 1e-6
        A, b = dup_system(25)                          # basic solutions of this system are not minimum-norm
        x = _rd3g_qr(A, b)
        @test norm(A * x - b) < 1e-6 * norm(b)
        @test norm(x) <= norm(pinv(Matrix(A)) * b) * 1.5
        # columns scaled over ten orders of magnitude (barrier rows near the boundary): still accurate
        B = sparse(randn(rng, 20, 20) + 8I)
        Bs = B * spdiagm(0 => 10.0 .^ range(-5, 5, length = 20))
        bs = randn(rng, 20)
        x = _rd3g_qr(Bs, bs)
        @test norm(Bs * x - bs) < 1e-6 * norm(bs)
        @test _rd3g_qr(spzeros(3, 0), zeros(3)) == zeros(0)
    end

    @testset "_rd3g_newton_step: methods, fallbacks and column dropping" begin
        A, b = dup_system(30)
        r = -b                                   # step solves A Δ = b
        for ls in (:lscg_qr, :qr)
            Δ, info = _rd3g_newton_step(A, r, RD3G(linear_solver = ls, lscg_tol = 1e-10))
            @test info.ok
            @test norm(A * Δ - b) < 1e-6
        end
        # the singular (duplicated-row) square system: LU is attempted, fails or is poor, and a fallback answers
        Δ, info = _rd3g_newton_step(A, r, RD3G(linear_solver = :lu, multiplier_mode = :shared, lscg_tol = 1e-10))
        @test info.ok && info.used in (:lu, :lscg, :qr)
        @test norm(A * Δ - b) < 1e-5
        # nonsingular square: LU is used
        B = sparse(randn(rng, 12, 12) + 6I)
        Δ, info = _rd3g_newton_step(B, randn(rng, 12), RD3G(linear_solver = :lu, multiplier_mode = :shared))
        @test info.ok && info.used === :lu
        # LSCG alone with a hopeless iteration cap fails instead of falling back
        Δ, info = _rd3g_newton_step(A, r, RD3G(linear_solver = :lscg, lscg_max_iter = 1, lscg_tol = 1e-12))
        @test !info.ok
        # an empty column and an empty row are dropped and get a zero step
        C = sparse([1.0 0 0; 0 0 0; 0 0 2.0]); rc = [1.0, 0.0, 4.0]
        Δ, info = _rd3g_newton_step(C, rc, RD3G(linear_solver = :qr))
        @test info.ok && Δ ≈ [-1.0, 0.0, -2.0]
    end
end

# ── Cat 2: known equilibria ──────────────────────────────────────────────────
@testset "Cat 2: unconstrained LQ games" begin
    @testset "one Newton step reaches the open-loop Nash equilibrium (M = 0)" begin
        game = rd3g_lq_cross_game(M = false)
        Ustar = rd3g_dense_open_loop_nash(game)
        for jac in (:reference, :full), mm in (:per_player, :shared)
            sol = solve(game, RD3G(jacobian = jac, multiplier_mode = mm, linear_solver = :qr))
            @test sol.converged && sol.iterations == 1
            @test sol.solver_info[:status] === :converged
            U = vcat([get_trajectory(sol, i).controls for i in 1:2]...)
            @test U ≈ Ustar atol = 1e-8
        end
        # with the reference LSCG tolerance the answer is accurate to the tolerance
        sol = solve(game, RD3G())
        @test sol.converged
        @test vcat([get_trajectory(sol, i).controls for i in 1:2]...) ≈ Ustar atol = 1e-3
    end

    @testset "state-control cross term: :full converges in one step, :reference linearly" begin
        game = rd3g_lq_cross_game(M = true)
        Ustar = rd3g_dense_open_loop_nash(game)
        full = solve(game, RD3G(jacobian = :full, linear_solver = :qr))
        @test full.converged && full.iterations == 1
        @test vcat([get_trajectory(full, i).controls for i in 1:2]...) ≈ Ustar atol = 1e-8
        ref = solve(game, RD3G(linear_solver = :qr))
        @test ref.converged && ref.iterations > 1
        @test vcat([get_trajectory(ref, i).controls for i in 1:2]...) ≈ Ustar atol = 1e-3
        h = ref.solver_info[:history][:residual]
        @test issorted(h; rev = true)                      # monotone decrease of ‖r‖ along the iteration
    end

    @testset "agrees with ALGAMES" begin
        game = rd3g_lq_cross_game(M = false)
        sol = solve(game, RD3G(linear_solver = :qr))
        al = solve(game, ALGAMES())
        @test al.converged
        for i in 1:2
            @test get_trajectory(sol, i).controls ≈ get_trajectory(al, i).controls atol = 1e-3
        end
    end

    @testset "without rollout after the step" begin
        game = rd3g_lq_cross_game(M = true)
        sol = solve(game, RD3G(linear_solver = :qr, rollout_after_step = false))
        @test sol.converged
    end

    @testset "the returned states satisfy the dynamics and the residual passed the test" begin
        game = rd3g_lq_cross_game(M = true)
        sol = solve(game, RD3G(jacobian = :full, linear_solver = :qr))
        X = sol.state_trajectory
        U = vcat([get_trajectory(sol, i).controls for i in 1:2]...)
        lay = _rd3g_layout(game, RD3G())
        for k in 1:lay.N
            @test X[:, k+1] ≈ DifferentialGamesBaseSolvers._discrete_step(game.dynamics, X[:, k], U[:, k], nothing, k, lay.dt) atol = 1e-8
        end
        @test sol.solver_info[:residual_trial] < 5e-4
        @test sol.solver_info[:residual] < 5e-4
    end
end

# ── Cat 3: constrained games ─────────────────────────────────────────────────
@testset "Cat 3: constrained games" begin
    @testset "unicycles: control bounds + proximity, all exact linear solvers" begin
        game = rd3g_unicycle_game()
        cases = ("per_player qr"       => RD3G(linear_solver = :qr),
                 "per_player tight cg" => RD3G(lscg_tol = 1e-9),
                 "shared lu"           => RD3G(multiplier_mode = :shared, linear_solver = :lu),
                 "full shared lu"      => RD3G(jacobian = :full, multiplier_mode = :shared, linear_solver = :lu))
        for (name, s) in cases
            sol = solve(game, s)
            @testset "$name" begin
                @test sol.converged
                @test sol.solver_info[:max_violation] == 0.0         # strictly feasible (barrier)
                U = vcat([get_trajectory(sol, i).controls for i in 1:2]...)
                @test all(abs.(U) .<= 1.0)                           # control bounds hold
                @test sol.solver_info[:residual] < 1e-2
            end
        end
    end

    @testset "lane swap: close to DGSQP when the barrier is small" begin
        game = rd3g_lane_swap_game()
        sol = solve(game, RD3G(jacobian = :full, linear_solver = :qr, terminal_constraints = false,
                               ρ_init = 1e3, max_iter = 60))
        dg  = solve(game, DGSQP())
        @test sol.converged && dg.converged
        @test sol.solver_info[:max_violation] == 0.0
        for i in 1:2
            ci, cd = get_trajectory(sol, i).cost, get_trajectory(dg, i).cost
            @test ci ≈ cd rtol = 5e-3
            @test get_trajectory(sol, i).controls ≈ get_trajectory(dg, i).controls atol = 0.15
        end
    end

    @testset "convex coupled game: KKT point is a generalized Nash equilibrium (best-response gap)" begin
        game = rd3g_coupled_integrators_game()
        sol = solve(game, RD3G(jacobian = :full, linear_solver = :qr, terminal_constraints = false,
                               ρ_init = 1e4, max_iter = 60))
        dg  = solve(game, DGSQP())
        @test sol.converged && dg.converged
        @test sol.solver_info[:max_violation] == 0.0
        # the shared constraint x₁ + x₂ ≤ 1 is active (to within the barrier) at the final node
        X = sol.state_trajectory
        @test 1 - (X[1, end] + X[2, end]) < 1e-2
        for i in 1:2
            @test get_trajectory(sol, i).controls ≈ get_trajectory(dg, i).controls atol = 5e-2
        end
        # independent certificate (DGSQP-based): no player can lower its cost by a unilateral feasible deviation
        @test maximum(best_response_gap(game, sol)) < 1e-2
    end

    @testset "the constraint rows at the terminal node matter (terminal_constraints)" begin
        game = rd3g_lane_swap_game()
        with = solve(game, RD3G(linear_solver = :qr, ρ_init = 1e3, max_iter = 60))
        without = solve(game, RD3G(linear_solver = :qr, ρ_init = 1e3, max_iter = 60, terminal_constraints = false))
        @test with.converged && without.converged
        # enforcing the collision constraint at the last node (x_{N+1}) costs more
        @test get_trajectory(with, 1).cost > get_trajectory(without, 1).cost
        # feasible at every node including the terminal one
        X = with.state_trajectory
        @test all(sum(abs2, X[1:2, k] - X[3:4, k]) >= 1.5^2 - 1e-9 for k in 2:size(X, 2))
    end

    @testset "paper barrier schedule shrinks the barrier weight and tightens the solution" begin
        game = rd3g_lane_swap_game()
        s_ref = RD3G(linear_solver = :qr, terminal_constraints = false, max_iter = 60)
        s_pap = rd3g_paper_options(linear_solver = :qr, terminal_constraints = false, max_iter = 60)
        ref = solve(game, s_ref); pap = solve(game, s_pap)
        @test ref.converged && pap.converged
        @test ref.solver_info[:barrier_weight] == 1 / 20
        @test pap.solver_info[:barrier_weight] < 1 / 20
        dg = solve(game, DGSQP())
        err(sol) = sum(abs(get_trajectory(sol, i).cost - get_trajectory(dg, i).cost) for i in 1:2)
        @test err(pap) < err(ref)
    end

    @testset "equality constraints enter as always-active rows" begin
        # player 1's first control component is pinned to 0.25 at every step
        eq = PrivateNonlinearEquality(1, (x, u, p, t) -> [u[1] - 0.25], nothing, 1)
        game = rd3g_unicycle_game(extra = Any[eq])
        sol = solve(game, RD3G(linear_solver = :qr, max_iter = 40))
        @test sol.converged
        @test get_trajectory(sol, 1).controls[1, :] ≈ fill(0.25, size(get_trajectory(sol, 1).controls, 2)) atol = 1e-6
    end
end


# ── Cat 3b: active-set dynamics, multiplier modes, hysteresis knobs ─────────────
@testset "Cat 3b: active set and multiplier modes" begin
    @testset "a violated start leaves H⁺: the active set shrinks to the barrier-only residual" begin
        game = rd3g_close_start_game()
        for s in (RD3G(), RD3G(linear_solver = :qr), RD3G(multiplier_mode = :shared, linear_solver = :lu))
            sol = solve(game, s)
            @test sol.converged
            h = sol.solver_info[:history][:n_active]
            @test h[1] > 0 && h[end] == 0                       # starts active, ends in the barrier regime
            @test sol.solver_info[:max_violation] == 0.0
            X = sol.state_trajectory
            @test all(sum(abs2, X[1:2, k] - X[3:4, k]) >= 1.5^2 - 1e-9 for k in 2:size(X, 2))
        end
        # per-player mode has twice as many active slots as the shared mode at the start
        pp = solve(game, RD3G(linear_solver = :qr)).solver_info[:history][:n_active][1]
        sh = solve(game, RD3G(multiplier_mode = :shared, linear_solver = :qr)).solver_info[:history][:n_active][1]
        @test pp == 2 * sh
    end

    @testset "per-player and shared multipliers reach the same barrier equilibrium" begin
        game = rd3g_close_start_game()
        a = solve(game, RD3G(linear_solver = :qr, lscg_tol = 1e-10, max_iter = 60))
        b = solve(game, RD3G(multiplier_mode = :shared, linear_solver = :lu, max_iter = 60))
        @test a.converged && b.converged
        for i in 1:2
            @test get_trajectory(a, i).controls ≈ get_trajectory(b, i).controls atol = 1e-4
        end
    end

    @testset "the per-player QR step is not a basic solution (duplicated rows)" begin
        # with a plain basic QR solution this start made no progress (‖r‖ stuck, steps ≈ 4e-3)
        sol = solve(rd3g_close_start_game(), RD3G(linear_solver = :qr))
        @test sol.converged && sol.iterations <= 10
    end

    @testset "three agents, one three-row shared constraint, both modes" begin
        game = rd3g_three_agent_game(N = 5)
        a = solve(game, RD3G(linear_solver = :qr, max_iter = 60))
        b = solve(game, RD3G(multiplier_mode = :shared, linear_solver = :lu, max_iter = 60))
        @test a.converged && b.converged
        @test a.solver_info[:max_violation] == 0.0 && b.solver_info[:max_violation] == 0.0
        X = a.state_trajectory
        d2(X, k, p, q) = sum(abs2, X[2p-1:2p, k] - X[2q-1:2q, k])
        @test all(d2(X, k, p, q) >= 1.0 - 1e-9 for k in 2:size(X, 2), (p, q) in ((1, 2), (1, 3), (2, 3)))
        @test maximum(abs, state_diff(a, b)) < 5e-2
    end

    @testset "tol_active and barrier_floor (hysteresis knobs) still converge" begin
        game = rd3g_close_start_game()
        base = solve(game, RD3G(linear_solver = :qr))
        ta = solve(game, RD3G(linear_solver = :qr, tol_active = 0.3))
        bf = solve(game, RD3G(linear_solver = :qr, barrier_floor = 1e-3))
        @test ta.converged && bf.converged
        @test ta.solver_info[:history][:n_active][1] >= base.solver_info[:history][:n_active][1]
    end

    @testset "fallback_full_jacobian is a no-op when the reference Jacobian works" begin
        game = rd3g_lq_cross_game(M = true)
        a = solve(game, RD3G(linear_solver = :qr))
        b = solve(game, RD3G(linear_solver = :qr, fallback_full_jacobian = true))
        @test a.iterations == b.iterations
        @test a.state_trajectory ≈ b.state_trajectory
    end

    @testset "constraint rows violated at x₀ are reported as infeasible" begin
        close = solve(rd3g_close_start_game(), RD3G(linear_solver = :qr))
        @test !isempty(close.solver_info[:infeasible_initial_rows])
        ok = solve(rd3g_lane_swap_game(), RD3G(linear_solver = :qr, ρ_init = 1e3, max_iter = 60))
        @test isempty(ok.solver_info[:infeasible_initial_rows])
    end
end

# ── Cat 4: interface ─────────────────────────────────────────────────────────
@testset "Cat 4: interface" begin
    @testset "capabilities are canonical and registered" begin
        caps = solver_capabilities(RD3G)
        @test validate_capabilities(caps) === nothing
        @test :ConstrainedGame in caps && :SharedConstraints in caps && :OpenLoopPolicies in caps
        @test RD3G() isa GameSolver
    end

    @testset "solution structure" begin
        game = rd3g_lq_cross_game(M = false)
        sol = solve(game, RD3G(linear_solver = :qr))
        @test sol isa GNEPSolution
        @test sol.equilibrium_type === :OpenLoopNash
        @test sol.strategy isa OpenLoopStrategy
        @test length(sol.trajectories) == game.n_players
        N = n_steps(game)
        @test size(sol.state_trajectory) == (2, N + 1)
        @test sol.state_trajectory[:, 1] ≈ game.initial_state
        info = sol.solver_info
        @test all(haskey(info, k) for k in (:status, :residual, :residual_trial, :history, :max_violation, :n_active,
                                            :barrier_weight, :timing, :dual_variables))
        h = info[:history]
        @test all(length(h[k]) == sol.iterations for k in keys(h))
        @test haskey(info[:dual_variables], :λ_dyn_rd3g) && haskey(info[:dual_variables], :μ_rd3g)
        @test is_open_loop_solution(sol)
    end

    @testset "invalid options and unsupported types surface as errors" begin
        game = rd3g_lq_cross_game()
        @test_throws ArgumentError solve(game, RD3G(tol = -1.0))
        @test_throws ArgumentError solve(game, RD3G(state_formulation = :own_block))
    end

    @testset "failure statuses are reported, not thrown" begin
        game = rd3g_unicycle_game()
        s = solve(game, RD3G(linear_solver = :qr, max_iter = 1))
        @test !s.converged && s.solver_info[:status] === :max_iter && s.iterations == 1
        s = solve(game, RD3G(linear_solver = :lscg, lscg_max_iter = 1, lscg_tol = 1e-14))
        @test !s.converged && s.solver_info[:status] === :linear_solve_failed
        s = solve(game, RD3G(linear_solver = :qr, ls_iter = 1, ls_α = 0.999, ls_β = 0.5))
        @test !s.converged && s.solver_info[:status] === :line_search_failed
        s = solve(game, RD3G(time_limit = 0.0))
        @test !s.converged && s.solver_info[:status] === :time_limit && s.iterations == 0
        # a cost that throws (sqrt of a negative number) is a numerical error, with the message kept
        bad = let
            dyn = (xi, ui, p, t) -> ui
            stage = NonlinearStageCost((x, u, p, t) -> sqrt(x[1] - 5.0) + sum(abs2, u))
            term = NonlinearTerminalCost((x, p) -> sum(abs2, x))
            PDGNEProblem([PlayerSpec(1, 1, 1, [0.0], dyn, PlayerObjective(1, stage, term), Any[])], 0.5, 0.1)
        end
        s = solve(bad, RD3G())
        @test !s.converged && s.solver_info[:status] === :numerical_error
        @test occursin("DomainError", s.solver_info[:exception])
    end

    @testset "warm start: controls and duals" begin
        game = rd3g_unicycle_game()
        s1 = solve(game, RD3G(linear_solver = :qr))
        @test s1.converged
        s2 = solve(game, RD3G(linear_solver = :qr); warmstart = s1)         # via the GNEPSolution overload
        @test s2.converged && s2.iterations < s1.iterations
        @test s2.iterations <= 2
        s3 = solve(game, RD3G(linear_solver = :qr, reset_duals = false); warmstart = s1)
        @test s3.converged && s3.iterations <= s2.iterations
        # warm-start controls from another solution's trajectories only
        ws = WarmstartData{Float64}(s1.trajectories)
        s4 = solve(game, RD3G(linear_solver = :qr); warmstart = ws)
        @test s4.converged && s4.iterations <= 2
    end

    @testset "non-Float64 games are rejected" begin
        g32 = LQGameProblem(Float32[1 0.1; 0 1], [reshape(Float32[0.005, 0.1], 2, 1)],
                            [Matrix{Float32}(I, 2, 2)], [Matrix{Float32}(I, 1, 1)], [Matrix{Float32}(I, 2, 2)],
                            Float32[1, 0], 0.5f0; dt = 0.1f0)
        @test_throws ArgumentError solve(g32, RD3G())
    end
end

end # @testset "RD3G"
