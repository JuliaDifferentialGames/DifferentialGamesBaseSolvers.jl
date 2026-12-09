# ============================================================================
# RD3G layout: problem dimensions, index maps of the primal-dual vector y and of
# the residual r, and the per-constraint metadata (owners, support, node set).
#
# Indexing follows ALGAMES: N = n_steps, X ∈ ℝⁿˣ⁽ᴺ⁺¹⁾ with column 1 = x₀ fixed, controls
# u₁…u_N, stage cost at (x_j, u_j), terminal cost at x_{N+1}, dynamics
# F_j = f(x_j, u_j) − x_{j+1}. The reference implementation's x_k (k = 1…T) is X[:, k+1].
#
#   y = [ x₂…x_{N+1} | u₁…u_N | λ^1_1…λ^1_N … λ^np_N | μ (active slots only) ]
#   r = [ per player p: Sx^p_2…Sx^p_{N+1}, Su^p_1…Su^p_N | F_1…F_N | Hrow (one per active slot) ]
#
# Joint controls are stacked player by player (`control_offsets`); "joint index" `z` below
# means the stacked vector [x; u] ∈ ℝ^{n+m}, i.e. state index s ↦ s, control index c ↦ n + c.
# ============================================================================

# Constraint types whose curvature is known to vanish (skip the Hessian computation).
_rd3g_known_linear(::Any) = false
_rd3g_known_linear(::ControlBounds)  = true
_rd3g_known_linear(::StateBounds)    = true
_rd3g_known_linear(::LinearCoupling) = true

"""
    RD3GLayout

Static structure of an RD3G problem: dimensions, state/dual partition per player, index maps of `y` and
`r`, and for every stacked constraint row its owners, node set and multiplier slots. Built once by
[`_rd3g_layout`](@ref) from the game and the solver options.
"""
struct RD3GLayout
    n::Int                              # joint state dimension
    m::Int                              # joint control dimension
    np::Int
    N::Int
    dt::Float64
    cdim::Vector{Int}
    # ── per-player partition ────────────────────────────────────────────────
    state_form::Symbol                  # :own_block | :full_state
    separable_state::Bool               # length(state_dims) == np (private state slices exist)
    sdim::Vector{Int}
    soff::Vector{Int}
    R::Vector{UnitRange{Int}}           # state indices differentiated by player p (also the dual indices D_p)
    Uc::Vector{UnitRange{Int}}          # joint control indices of player p
    Zp::Vector{Vector{Int}}             # joint indices [R_p ; n .+ Uc_p] of player p's stationarity rows
    # ── constraints (stacked in Iterators.flatten((private, shared)) order) ──
    cons::Vector{Any}
    con_rows::Vector{UnitRange{Int}}    # stacked row range of each constraint
    nrow::Int                           # total stacked rows
    row_con::Vector{Int}                # stacked row → constraint
    is_eq::BitVector                    # per stacked row
    xonly::BitVector                    # per stacked row: independent of u
    alive::BitVector                    # per stacked row: finite at the probe points
    owners::Vector{Vector{Int}}         # per stacked row: players with a multiplier
    supp::Vector{Vector{Int}}           # per constraint: joint indices it depends on
    curved::BitVector                   # per constraint: needs second derivatives
    # ── node set and multiplier slots ───────────────────────────────────────
    multiplier_mode::Symbol
    terminal_constraints::Bool
    rows_at::Vector{Vector{Int}}        # node j = 1…N+1 → stacked rows present at that node
    rowptr::Vector{Int}                 # flat row id of the first row at node j is rowptr[j] + 1
    nflat::Int                          # total (node, row) pairs
    nslot::Vector{Int}                  # per flat row id: number of multiplier slots
    slotptr::Vector{Int}                # per flat row id: slots are slotptr[f]+1 … slotptr[f]+nslot[f]
    nslots::Int
    # ── y / r offsets ───────────────────────────────────────────────────────
    lam_off::Vector{Int}                # per player: offset of λ^p inside the λ block
    nlam::Int                           # total number of dynamics multipliers (N · Σ|D_p|)
    pbase::Vector{Int}                  # per player: first stationarity row
    dynbase::Int                        # first dynamics row
    # ── cost differentiation ────────────────────────────────────────────────
    stage_supp::Vector{Union{Nothing, Vector{Int}}}   # per player: joint indices the stage cost depends on,
    term_supp::Vector{Union{Nothing, Vector{Int}}}    #   or `nothing` (analytic/LQ derivatives are used instead)
    row_supp::Vector{Vector{Int}}       # per stacked constraint row: joint indices of its nonzero Jacobian entries
    row_supp_in_con::Vector{Vector{Int}}  # …as positions inside the support of its constraint
end

# ── index maps ──────────────────────────────────────────────────────────────
_rd3g_xcol(l::RD3GLayout, j::Int, s::Int) = (j - 2) * l.n + s                      # j = 2…N+1
_rd3g_ucol(l::RD3GLayout, j::Int, c::Int) = l.N * l.n + (j - 1) * l.m + c          # j = 1…N
_rd3g_lcol(l::RD3GLayout, p::Int, j::Int, d::Int) =
    l.N * l.n + l.N * l.m + l.lam_off[p] + (j - 1) * length(l.R[p]) + d            # j = 1…N
_rd3g_mcol(l::RD3GLayout, k::Int) = l.N * l.n + l.N * l.m + l.nlam + k

_rd3g_sxrow(l::RD3GLayout, p::Int, j::Int, r::Int) = l.pbase[p] + (j - 2) * length(l.R[p]) + r
_rd3g_surow(l::RD3GLayout, p::Int, j::Int, c::Int) =
    l.pbase[p] + l.N * length(l.R[p]) + (j - 1) * length(l.Uc[p]) + c
_rd3g_dynrow(l::RD3GLayout, j::Int, s::Int) = l.dynbase + (j - 1) * l.n + s
_rd3g_hrow(l::RD3GLayout, k::Int) = l.dynbase + l.N * l.n + k

"""
    _rd3g_dims(layout, nact) -> (nrows, ncols)

Size of the Newton matrix for `nact` active multiplier slots (rows and columns agree: the system is square
before empty/duplicate rows are dropped).
"""
_rd3g_dims(l::RD3GLayout, nact::Int) = (l.dynbase + l.N * l.n + nact, l.N * l.n + l.N * l.m + l.nlam + nact)

# ── layout construction ─────────────────────────────────────────────────────

"""
    _rd3g_layout(game, solver) -> RD3GLayout

Builds the layout. Constraint rows are probed at a few random points near `x₀` (fixed seed, so reproducible):

- rows that are not finite at a probe (e.g. `StateBounds` with infinite bounds) are masked permanently;
- rows with identically zero control Jacobian are state-only (they live at nodes 2…N+1, never at node 1);
- for a shared constraint in the `:own_block` formulation the owners of a row are the players of the
  constraint whose own variables it depends on (a hallway constraint over players 1,2,3 may have rows
  involving only two of them); otherwise `get_players(c)`;
- the union of the nonzero Jacobian columns is the support used for second derivatives, which are skipped
  for constraints that are linear (known types, or Hessian zero at the probe points).
"""
function _rd3g_layout(game::GameProblem{T}, solver::RD3G) where {T}
    n    = total_state_dim(game.dynamics)
    m    = total_control_dim(game.dynamics)
    np   = game.n_players
    N    = n_steps(game)
    cdim = Vector{Int}(game.metadata.control_dims)
    coff = Vector{Int}(game.metadata.control_offsets)
    sdim = Vector{Int}(game.metadata.state_dims)
    soff = Vector{Int}(game.metadata.state_offsets)
    separable_state = length(sdim) == np

    form = solver.state_formulation
    if form === :auto
        form = (game.dynamics isa SeparableDynamics) ? :own_block : :full_state
    end
    if form === :own_block && !(game.dynamics isa SeparableDynamics && separable_state)
        throw(ArgumentError("RD3G: state_formulation = :own_block needs SeparableDynamics; use :full_state or :auto"))
    end
    R  = form === :own_block ? [soff[p]+1 : soff[p]+sdim[p] for p in 1:np] : [1:n for _ in 1:np]
    Uc = [coff[p]+1 : coff[p]+cdim[p] for p in 1:np]
    Zp = [vcat(collect(R[p]), n .+ collect(Uc[p])) for p in 1:np]

    # ── constraints ─────────────────────────────────────────────────────────
    cons = Any[c for c in Iterators.flatten((game.private_constraints, game.shared_constraints))]
    nc   = length(cons)
    nh   = [_nc_con(c, n, m) for c in cons]
    con_rows = UnitRange{Int}[]
    row_con  = Int[]
    off = 0
    for (ci, c) in enumerate(cons)
        push!(con_rows, off+1 : off+nh[ci])
        append!(row_con, fill(ci, nh[ci]))
        off += nh[ci]
    end
    nrow = off

    rng    = Random.Xoshiro(0x5eed)
    x0     = Vector{Float64}(game.initial_state)
    probes = [(x0 .+ 0.5 .* randn(rng, n), 0.5 .* randn(rng, m)) for _ in 1:5]

    is_eq   = falses(nrow)
    xonly   = trues(nrow)
    alive   = trues(nrow)
    owners  = Vector{Vector{Int}}(undef, nrow)
    row_supp = Vector{Vector{Int}}(undef, nrow)
    row_supp_in_con = Vector{Vector{Int}}(undef, nrow)
    supp    = Vector{Vector{Int}}(undef, nc)
    curved  = falses(nc)
    is_private = [c isa AbstractPrivateConstraint for c in cons]

    for (ci, c) in enumerate(cons)
        rows = con_rows[ci]
        nhc  = length(rows)
        used = falses(nhc, n + m)            # nonzero Jacobian columns per row over all probes
        for (x, u) in probes
            v      = evaluate_constraint(c, x, u, nothing, 2)
            Jx, Ju = constraint_jacobian(c, x, u, nothing, 2)
            Jz     = hcat(Jx, Ju)
            for r in 1:nhc
                if !isfinite(v[r]) || !all(isfinite, view(Jz, r, :))
                    alive[rows[r]] = false
                end
                used[r, :] .|= (Jz[r, :] .!= 0)
            end
        end
        for r in 1:nhc
            a = rows[r]
            is_eq[a] = is_equality(c)
            xonly[a] = !any(@view used[r, n+1:end])
            owners[a] = if is_private[ci]
                [get_player(c)]
            else
                pl = Vector{Int}(get_players(c))
                if form === :own_block
                    refined = [p for p in pl if any(@view used[r, vcat(collect(R[p]), n .+ collect(Uc[p]))])]
                    isempty(refined) ? pl : refined
                else
                    pl
                end
            end
        end
        supp[ci] = [k for k in 1:n+m if any(@view used[:, k])]
        for r in 1:nhc
            a = rows[r]
            row_supp[a] = [k for k in 1:n+m if used[r, k]]
            row_supp_in_con[a] = [searchsortedfirst(supp[ci], k) for k in row_supp[a]]
        end

        # curvature: skip known-linear types; otherwise test the Hessian at the probe points
        if !_rd3g_known_linear(c) && !isempty(supp[ci]) && any(@view alive[rows])
            for (x, u) in probes[1:2]
                H = _rd3g_con_hessians(c, vcat(x, u), n, supp[ci], 2, nhc)
                if any(abs(v) > 1e-12 for v in H[alive[rows], :, :])
                    curved[ci] = true
                    break
                end
            end
        end
    end

    # ── node set and multiplier slots ───────────────────────────────────────
    rows_at = Vector{Vector{Int}}(undef, N + 1)
    for j in 1:N+1
        rows_at[j] = [a for a in 1:nrow if alive[a] &&
                      (j == 1 ? !xonly[a] : j <= N ? true : (xonly[a] && solver.terminal_constraints))]
    end
    rowptr = zeros(Int, N + 2)
    for j in 1:N+1
        rowptr[j+1] = rowptr[j] + length(rows_at[j])
    end
    nflat = rowptr[N+2]
    mode  = solver.multiplier_mode
    nslot = Vector{Int}(undef, nflat)
    for j in 1:N+1, (k, a) in enumerate(rows_at[j])
        nslot[rowptr[j] + k] = mode === :per_player ? length(owners[a]) : 1
    end
    slotptr = zeros(Int, nflat + 1)
    for f in 1:nflat
        slotptr[f+1] = slotptr[f] + nslot[f]
    end
    nslots = slotptr[nflat+1]

    # ── offsets ─────────────────────────────────────────────────────────────
    lam_off = zeros(Int, np)
    for p in 2:np
        lam_off[p] = lam_off[p-1] + N * length(R[p-1])
    end
    nlam  = N * sum(length, R)
    pbase = zeros(Int, np)
    for p in 2:np
        pbase[p] = pbase[p-1] + N * (length(R[p-1]) + length(Uc[p-1]))
    end
    dynbase = N * sum(p -> length(R[p]) + length(Uc[p]), 1:np)

    stage_supp = Union{Nothing, Vector{Int}}[_rd3g_cost_support(get_objective(game, p).stage_cost, n, m, probes, false) for p in 1:np]
    term_supp  = Union{Nothing, Vector{Int}}[_rd3g_cost_support(get_objective(game, p).terminal_cost, n, m, probes, true) for p in 1:np]

    return RD3GLayout(n, m, np, N, Float64(game.time_horizon.dt), cdim,
        form, separable_state, sdim, soff, R, Uc, Zp,
        cons, con_rows, nrow, row_con, is_eq, xonly, alive, owners, supp, curved,
        mode, solver.terminal_constraints, rows_at, rowptr, nflat, nslot, slotptr, nslots,
        lam_off, nlam, pbase, dynbase, stage_supp, term_supp, row_supp, row_supp_in_con)
end

# Costs whose derivatives come from automatic differentiation are differentiated over their support only:
# a per-car cost of an N-car game depends on 6 of the 6N joint variables, and ForwardDiff's cost grows with the
# number of dual partials. Returns the sorted joint indices with a nonzero gradient at the probe points, or
# `nothing` for costs with analytic derivatives (LQ costs, `NonlinearStageCost` with both derivatives supplied), which
# are called directly. Terminal costs depend on the state only (joint indices 1…n).
_rd3g_cost_uses_ad(::LQStageCost) = false
_rd3g_cost_uses_ad(::LQTerminalCost) = false
_rd3g_cost_uses_ad(c::NonlinearStageCost) = c.gradient === nothing || c.hessian === nothing
_rd3g_cost_uses_ad(c::NonlinearTerminalCost) = c.gradient === nothing || c.hessian === nothing
_rd3g_cost_uses_ad(::Any) = true

function _rd3g_cost_support(c, n::Int, m::Int, probes, terminal::Bool)
    _rd3g_cost_uses_ad(c) || return nothing
    nz = terminal ? n : n + m
    f = terminal ? (z -> evaluate_terminal_cost(c, z, nothing)) :
                   (z -> evaluate_stage_cost(c, view(z, 1:n), view(z, n+1:nz), nothing, 2))
    used = falses(nz)
    try
        for (x, u) in probes
            z = terminal ? x : vcat(x, u)
            used .|= (ForwardDiff.gradient(f, z) .!= 0)
        end
    catch
        # the cost cannot be evaluated at the probe points (domain error, …): differentiate over everything and
        # let the solve report the failure as a numerical error
        return collect(1:nz)
    end
    return findall(used)
end

# Flat row id and slot range helpers.
_rd3g_flat(l::RD3GLayout, j::Int, k::Int) = l.rowptr[j] + k
_rd3g_slots(l::RD3GLayout, f::Int) = l.slotptr[f]+1 : l.slotptr[f]+l.nslot[f]
