# ============================================================================
# RD3G — Residual Descent Differential Dynamic Game
#
# Julia implementation of the solver of
#
#   Z. Zhang and P. Tsiotras, "Residual Descent Differential Dynamic Game (RD3G) –
#   A Fast Newton Solver for Constrained General Sum Games", ICRA 2025,
#   reference implementation https://github.com/Nick-Zhang1996/RD3G.
#
# The method finds a local open-loop generalized Nash equilibrium of a discrete-time
# game by driving the primal-dual KKT residual r(y), y = (x, u, λ, μ), to zero with
# Newton steps (multiple shooting: the states x are decision variables). Every iteration
# splits the inequality constraints h ≤ 0 into
#
#   H⁺ = {h ≥ 0}   currently violated: enforced as equalities h = 0 with multiplier μ,
#   H⁻ = {h < 0}   satisfied: kept satisfied by a log barrier −(1/ρ) log(−h) whose
#                  gradient enters r; no multiplier, so the Newton system only carries
#                  dual variables for H⁺,
#
# solves  r(y) + ∇r(y) Δy = 0  in the least-squares sense (sparse, conjugate gradient on
# the normal equations with a sparse-QR fallback) and backtracks on ‖r‖.
#
# This file follows the reference implementation where the paper leaves a choice open
# (barrier weight 1/ρ with constant ρ, approximate Jacobian without λ·∂²f and the mixed
# x–u blocks, rollout of x from u after each step, LSCG + SparseQR). Deviations are listed
# in RD3G.md.
#
# Files: rd3g.jl (options, presets, capabilities), rd3g_solve.jl (Newton loop, solution assembly), rd3g_layout.jl (index maps, constraint
# probing), rd3g_derivs.jl (cost/constraint/dynamics derivatives), rd3g_system.jl (active set,
# residual, sparse Newton matrix), rd3g_linsolve.jl (LSCG, sparse QR/LU step).
# ============================================================================

# ============================================================================
# Solver options
# ============================================================================

"""
    RD3G(; kwargs...) <: GameSolver

Residual Descent Differential Dynamic Game solver for open-loop generalized Nash equilibria
(Zhang & Tsiotras, ICRA 2025). Defaults reproduce the reference implementation;
[`rd3g_reference_options`](@ref) sets every field of the reference explicitly and
[`rd3g_paper_options`](@ref) adds the paper's decreasing barrier schedule.

# Options (reference behaviour)
- `tol = 5e-4`, `max_iter = 30` : converged when `‖r‖₂ < tol` (unnormalised) and no constraint is violated
- `ρ_init = 20.0`, `ρ_factor = 1.0` : the barrier is `−(1/ρ) log(−h)`; after every accepted step `ρ ← ρ·ρ_factor`
  (the reference keeps `ρ` constant, so the converged point solves a barrier-smoothed game)
- `barrier_cap = 1e10` : `1/h` is clamped to `±barrier_cap` in the barrier gradient
- `ls_α = 0.1`, `ls_β = 0.5`, `ls_iter = 20` : backtracking line search, accept when
  `‖r(y+tΔy)‖ ≤ (1−ls_α t)‖r(y)‖` and the summed constraint violation does not increase
- `linear_solver = :lscg_qr` : `:lscg_qr` (LSCG, SparseQR fallback), `:lscg`, `:qr`, or `:lu` (square systems)
- `lscg_tol = 1e-5`, `lscg_max_iter = 0` : least-squares CG tolerance and iteration cap (`0` ⇒ `2·ncols`)
  (LSCG stops on the *normal-equation* residual, so the step error can be of the order of the condition number
  times `lscg_tol`; on small or ill-conditioned games `1e-5` can be too loose — tighten it or use `linear_solver = :qr`)
- `terminal_constraints = true` : also enforce state-only constraint rows at the terminal state
  (the reference constrains `x₁…x_T`); set `false` to compare with ALGAMES/DGSQP defaults
- `drop_empty_rows = true` : drop zero rows of the Newton matrix (the Python reference; the C++ one drops columns only)
- `time_limit = Inf`, `reset_duals = true` : wall-clock limit (s); when `false`, warm-start duals are used

# Options (extensions of the reference; defaults reproduce it)
- `state_formulation = :auto` : `:own_block` (per-player dynamics multipliers; separable dynamics),
  `:full_state` (multipliers of full state dimension), `:auto` picks by dynamics type
- `multiplier_mode = :per_player` : one multiplier per owner of a shared constraint (the reference; the pair
  rows are duplicated, so the system is rank deficient) or `:shared` (one multiplier, square system, normalised GNE)
- `jacobian = :reference` : `:reference` drops `λ·∂²f` and the mixed x–u blocks; `:full` is the exact Jacobian
- `rollout_after_step = true` : replace `x` by the rollout of `u` after each accepted step
- `barrier_update = :geometric` : `:geometric` (`ρ ← ρ·ρ_factor`) or `:ipopt` (the paper's Eq. 7,
  `w ← max(tol/10, min(ipopt_κ w, w^ipopt_θ))` for the barrier weight `w = 1/ρ`)
- `tol_active = 0.0` : constraints with `h ≥ −tol_active` join H⁺ (hysteresis against chattering at `h ≈ 0`)
- `barrier_floor = 0.0` : the barrier gradient uses `1/min(h, −barrier_floor)`
- `fallback_full_jacobian = false` : retry a failed line search with the exact Jacobian

The returned `GNEPSolution` has `equilibrium_type = :OpenLoopNash` and `solver_info[:status]` ∈
`:converged`, `:max_iter`, `:line_search_failed`, `:linear_solve_failed`, `:numerical_error`, `:time_limit`.
Failures return `converged = false`; nothing is thrown for numerical breakdowns (`solver_info[:exception]`
holds the message of a caught error). Only `Float64` games are supported.
"""
Base.@kwdef struct RD3G <: GameSolver
    # ── reference behaviour ──────────────────────────────────────────────────
    tol                    ::Float64 = 5e-4
    max_iter               ::Int     = 30
    ρ_init                 ::Float64 = 20.0
    ρ_factor               ::Float64 = 1.0
    barrier_cap            ::Float64 = 1e10
    ls_α                   ::Float64 = 0.1
    ls_β                   ::Float64 = 0.5
    ls_iter                ::Int     = 20
    linear_solver          ::Symbol  = :lscg_qr
    lscg_tol               ::Float64 = 1e-5
    lscg_max_iter          ::Int     = 0
    terminal_constraints   ::Bool    = true
    drop_empty_rows        ::Bool    = true
    time_limit             ::Float64 = Inf
    reset_duals            ::Bool    = true
    # ── extensions (defaults reproduce the reference) ────────────────────────
    state_formulation      ::Symbol  = :auto
    multiplier_mode        ::Symbol  = :per_player
    jacobian               ::Symbol  = :reference
    rollout_after_step     ::Bool    = true
    barrier_update         ::Symbol  = :geometric
    ipopt_κ                ::Float64 = 0.2
    ipopt_θ                ::Float64 = 1.5
    tol_active             ::Float64 = 0.0
    barrier_floor          ::Float64 = 0.0
    fallback_full_jacobian ::Bool    = false
end

const _RD3G_LINEAR_SOLVERS    = (:lscg_qr, :lscg, :qr, :lu)
const _RD3G_STATE_FORMS       = (:auto, :own_block, :full_state)
const _RD3G_MULTIPLIER_MODES  = (:per_player, :shared)
const _RD3G_JACOBIANS         = (:reference, :full)
const _RD3G_BARRIER_UPDATES   = (:geometric, :ipopt)

"""
    rd3g_reference_options(; variant = :cpp, kwargs...) -> RD3G

Every option set explicitly to the reference implementation's value, so the preset cannot drift if the
defaults of [`RD3G`](@ref) change. The Python and C++ references differ in two places:

- `variant = :cpp` (default): `barrier_cap = 1e10`, drops empty columns only (`drop_empty_rows = false`).
- `variant = :python`: `barrier_cap = 1e20`, drops empty rows and columns.

The reference's Python-only null-space projection of the step is not implemented. Keyword arguments override.
"""
function rd3g_reference_options(; variant::Symbol = :cpp, kwargs...)
    variant in (:cpp, :python) ||
        throw(ArgumentError("rd3g_reference_options: variant must be :cpp or :python, got :$variant"))
    cpp = variant === :cpp
    return RD3G(;
        tol = 5e-4, max_iter = 30,
        ρ_init = 20.0, ρ_factor = 1.0, barrier_cap = cpp ? 1e10 : 1e20,
        ls_α = 0.1, ls_β = 0.5, ls_iter = 20,
        linear_solver = :lscg_qr, lscg_tol = 1e-5, lscg_max_iter = 0,
        terminal_constraints = true, drop_empty_rows = !cpp,
        time_limit = Inf, reset_duals = true,
        state_formulation = :auto, multiplier_mode = :per_player, jacobian = :reference,
        rollout_after_step = true, barrier_update = :geometric,
        tol_active = 0.0, barrier_floor = 0.0, fallback_full_jacobian = false,
        kwargs...)
end

"""
    rd3g_paper_options(; kwargs...) -> RD3G

The reference options plus the paper's barrier schedule (Eq. 7, the IPOPT monotone rule
`w ← max(tol/10, min(κ w, w^θ))`, `κ = 0.2`, `θ = 1.5`), so the barrier weight decreases superlinearly
and the converged point approaches the exact equilibrium. The constants are IPOPT's; the paper does not
state them. Keyword arguments override.
"""
rd3g_paper_options(; kwargs...) =
    rd3g_reference_options(; barrier_update = :ipopt, ipopt_κ = 0.2, ipopt_θ = 1.5, kwargs...)

# Throws `ArgumentError` on invalid combinations; called at the start of `_solve`.
function _rd3g_check_options(s::RD3G)
    s.tol > 0                       || throw(ArgumentError("RD3G: tol must be positive"))
    s.max_iter >= 1                 || throw(ArgumentError("RD3G: max_iter must be ≥ 1"))
    s.ρ_init > 0                    || throw(ArgumentError("RD3G: ρ_init must be positive"))
    s.ρ_factor > 0                  || throw(ArgumentError("RD3G: ρ_factor must be positive"))
    s.barrier_cap > 0               || throw(ArgumentError("RD3G: barrier_cap must be positive"))
    0 < s.ls_α < 1                  || throw(ArgumentError("RD3G: ls_α must be in (0, 1)"))
    0 < s.ls_β < 1                  || throw(ArgumentError("RD3G: ls_β must be in (0, 1)"))
    s.ls_iter >= 1                  || throw(ArgumentError("RD3G: ls_iter must be ≥ 1"))
    s.lscg_tol > 0                  || throw(ArgumentError("RD3G: lscg_tol must be positive"))
    s.lscg_max_iter >= 0            || throw(ArgumentError("RD3G: lscg_max_iter must be ≥ 0"))
    s.tol_active >= 0               || throw(ArgumentError("RD3G: tol_active must be ≥ 0"))
    s.barrier_floor >= 0            || throw(ArgumentError("RD3G: barrier_floor must be ≥ 0"))
    0 < s.ipopt_κ < 1               || throw(ArgumentError("RD3G: ipopt_κ must be in (0, 1)"))
    s.ipopt_θ > 1                   || throw(ArgumentError("RD3G: ipopt_θ must be > 1"))
    s.linear_solver     in _RD3G_LINEAR_SOLVERS   ||
        throw(ArgumentError("RD3G: linear_solver must be one of $(_RD3G_LINEAR_SOLVERS), got :$(s.linear_solver)"))
    s.state_formulation in _RD3G_STATE_FORMS      ||
        throw(ArgumentError("RD3G: state_formulation must be one of $(_RD3G_STATE_FORMS), got :$(s.state_formulation)"))
    s.multiplier_mode   in _RD3G_MULTIPLIER_MODES ||
        throw(ArgumentError("RD3G: multiplier_mode must be one of $(_RD3G_MULTIPLIER_MODES), got :$(s.multiplier_mode)"))
    s.jacobian          in _RD3G_JACOBIANS        ||
        throw(ArgumentError("RD3G: jacobian must be one of $(_RD3G_JACOBIANS), got :$(s.jacobian)"))
    s.barrier_update    in _RD3G_BARRIER_UPDATES  ||
        throw(ArgumentError("RD3G: barrier_update must be one of $(_RD3G_BARRIER_UPDATES), got :$(s.barrier_update)"))
    if s.linear_solver === :lu && s.multiplier_mode !== :shared
        throw(ArgumentError("RD3G: linear_solver = :lu needs multiplier_mode = :shared " *
                            "(the per-player system has duplicated rows and is singular)"))
    end
    return nothing
end

function solver_capabilities(::Type{RD3G})
    return [
        :LQGame,
        :NonlinearGame,
        :GNEP,
        :ConstrainedGame,
        :UnconstrainedGame,
        :DiscreteTime,
        :SeparableDynamics,
        :SharedConstraints,
        :OpenLoopPolicies,
    ]
end
