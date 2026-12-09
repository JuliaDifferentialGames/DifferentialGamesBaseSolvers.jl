# ============================================================================
# RD3G derivative providers: cost gradients/Hessians, constraint values/Jacobians/Hessians and the
# discrete dynamics Jacobians, all in the joint coordinates z = [x; u] of one node.
#
# Cost-argument convention (as ALGAMES/DGSQP): nonlinear costs receive the JOINT (x, u) and return joint
# derivatives; `LQStageCost`/`LQTerminalCost` receive the private slices in a separable-state game
# (`length(state_dims) == np`) and the full x with the player's own u otherwise.
# ============================================================================

import DiffResults

# ── costs ───────────────────────────────────────────────────────────────────

# Gradient (dense, length `length(z)`) and, if `order ≥ 2`, the compact Hessian over `supp` of the scalar function `f(z)`.
# One ForwardDiff pass over `length(supp)` partials instead of `length(z)`.
function _rd3g_ad_on_support(f, z::AbstractVector, supp::Vector{Int}, order::Int)
    g = zeros(length(z))
    isempty(supp) && return g, (order >= 2 ? zeros(0, 0) : nothing)
    embed = zs -> (zf = Vector{eltype(zs)}(z); zf[supp] .= zs; f(zf))
    zs0 = Vector{Float64}(z[supp])
    if order >= 2
        res = DiffResults.HessianResult(zs0)
        ForwardDiff.hessian!(res, embed, zs0)
        g[supp] .= DiffResults.gradient(res)
        return g, copy(DiffResults.hessian(res))
    end
    g[supp] .= ForwardDiff.gradient(embed, zs0)
    return g, nothing
end

# Sorted-vector position lookup (0 if absent).
@inline function _rd3g_pos(v::Vector{Int}, z::Int)
    i = searchsortedfirst(v, z)
    return (i <= length(v) && v[i] == z) ? i : 0
end

"""
    _rd3g_stage_derivs(game, lay, i, x, u, j; order) -> (g, H, hs)

Unscaled gradient `g ∈ ℝ^{n+m}` of player `i`'s stage cost at node `j` in joint coordinates and, if `order ≥ 2`,
its Hessian restricted to the sorted joint indices `hs` (`H` is `|hs|×|hs|`; zero outside `hs×hs`), else `H = nothing`.
Multiply by `objective.scaling` at the call site.
"""
function _rd3g_stage_derivs(game::GameProblem, lay::RD3GLayout, i::Int, x, u, j::Int; order::Int)
    c  = get_objective(game, i).stage_cost
    n, m = lay.n, lay.m
    supp = lay.stage_supp[i]
    if supp !== nothing                       # AD over the cost's support only
        g, Hc = _rd3g_ad_on_support(zz -> evaluate_stage_cost(c, view(zz, 1:n), view(zz, n+1:n+m), nothing, j),
                                    vcat(x, u), supp, order)
        return g, Hc, supp
    end
    g  = zeros(n + m)
    H  = order >= 2 ? zeros(n + m, n + m) : nothing
    ur = collect(lay.Uc[i])
    hs = collect(1:n+m)
    if c isa LQStageCost
        # private slice for separable-state games, full state otherwise
        sr = lay.separable_state ? (lay.soff[i]+1 : lay.soff[i]+lay.sdim[i]) : (1:n)
        sr = collect(sr)
        gx, gu = stage_cost_gradient(c, x[sr], u[ur], nothing, j)
        g[sr] .= gx
        g[n .+ ur] .= gu
        if order >= 2
            Q, Rm, M = stage_cost_hessian(c, x[sr], u[ur], nothing, j)
            H[sr, sr] .= Q
            H[n .+ ur, n .+ ur] .= Rm
            H[sr, n .+ ur] .= M
            H[n .+ ur, sr] .= M'
        end
        hs = sort(vcat(sr, n .+ ur))
    else   # NonlinearStageCost with analytic derivatives: joint (x, u), dense
        gx, gu = stage_cost_gradient(c, x, u, nothing, j)
        g[1:n] .= gx
        g[n+1:end] .= gu
        if order >= 2
            Hxx, Huu, Hxu = stage_cost_hessian(c, x, u, nothing, j)
            H[1:n, 1:n] .= Hxx
            H[n+1:end, n+1:end] .= Huu
            H[1:n, n+1:end] .= Hxu
            H[n+1:end, 1:n] .= Hxu'
        end
    end
    return g, (order >= 2 ? H[hs, hs] : nothing), hs
end

"""
    _rd3g_terminal_derivs(game, lay, i, x; order) -> (g, H, hs)

Same as [`_rd3g_stage_derivs`](@ref) for the terminal cost at `x_{N+1}`; the control block is zero.
"""
function _rd3g_terminal_derivs(game::GameProblem, lay::RD3GLayout, i::Int, x; order::Int)
    c  = get_objective(game, i).terminal_cost
    n, m = lay.n, lay.m
    supp = lay.term_supp[i]
    g = zeros(n + m)
    if supp !== nothing
        gx, Hc = _rd3g_ad_on_support(xx -> evaluate_terminal_cost(c, xx, nothing), Vector{Float64}(x), supp, order)
        g[1:n] .= gx
        return g, Hc, supp
    end
    H  = order >= 2 ? zeros(n, n) : nothing
    hs = collect(1:n)
    if c isa LQTerminalCost
        sr = collect(lay.separable_state ? (lay.soff[i]+1 : lay.soff[i]+lay.sdim[i]) : (1:n))
        g[sr] .= terminal_cost_gradient(c, x[sr], nothing)
        order >= 2 && (H[sr, sr] .= terminal_cost_hessian(c, x[sr], nothing))
        hs = sr
    else
        g[1:n] .= terminal_cost_gradient(c, x, nothing)
        order >= 2 && (H .= terminal_cost_hessian(c, x, nothing))
    end
    return g, (order >= 2 ? H[hs, hs] : nothing), hs
end

# ── constraints ─────────────────────────────────────────────────────────────

"""
    _rd3g_con_hessians(c, z, n, supp, t, nh) -> Array{Float64,3}

Hessians `∇²h_r` of the `nh` rows of constraint `c` at `z = [x; u]`, restricted to the support `supp` (sorted joint
indices the constraint depends on): entry `[r, a, b]` is `∂²h_r/∂z_{supp[a]}∂z_{supp[b]}`. Nested ForwardDiff on
`evaluate_constraint`; `constraint_jacobian` is not used (analytic Jacobians are typed `Float64` and do not accept
dual numbers).
"""
function _rd3g_con_hessians(c, z::AbstractVector, n::Int, supp::Vector{Int}, t::Int, nh::Int)
    nz = length(z)
    ns = length(supp)
    out = zeros(nh, ns, ns)
    ns == 0 && return out
    f = zs -> begin
        zf = Vector{eltype(zs)}(z)
        zf[supp] .= zs
        evaluate_constraint(c, view(zf, 1:n), view(zf, n+1:nz), nothing, t)
    end
    # the type assertion matters: the closure's result is not inferred, and the copy loop below would dispatch dynamically
    Hflat = ForwardDiff.jacobian(zs -> vec(ForwardDiff.jacobian(f, zs)), Vector{Float64}(z[supp]))::Matrix{Float64}
    @inbounds for k in 1:ns, a in 1:ns, r in 1:nh
        out[r, a, k] = Hflat[r + (a - 1) * nh, k]
    end
    return out
end

# ── dynamics ────────────────────────────────────────────────────────────────

# One RK4 step with zero-order hold of a single player's continuous dynamics `fp(x, u, p, t)`; the same formula as
# `_discrete_step` (ALGAMES), which integrates the joint right-hand side.
function _rd3g_rk4(fp, x, u, t, dt)
    k1 = fp(x, u, nothing, t)
    k2 = fp(x .+ (dt / 2) .* k1, u, nothing, t + dt / 2)
    k3 = fp(x .+ (dt / 2) .* k2, u, nothing, t + dt / 2)
    k4 = fp(x .+ dt .* k3, u, nothing, t + dt)
    return x .+ (dt / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

"""
    _rd3g_step_and_jacobian(game, lay, x, u, j) -> (f, A, B)

Discrete step `f = x_next(x, u)` and its Jacobians `A = ∂f/∂x`, `B = ∂f/∂u` at node `j`. For `SeparableDynamics` the
Jacobian is block diagonal and each player's step is differentiated on its own `(xᵢ, uᵢ)` (a handful of partials)
instead of the joint vector; every other dynamics type uses `_discrete_step`/`_dyn_jac_discrete`.
"""
function _rd3g_step_and_jacobian(game::GameProblem, lay::RD3GLayout, x, u, j::Int)
    n, m = lay.n, lay.m
    dyn = game.dynamics
    if !(dyn isa SeparableDynamics)
        f = _discrete_step(dyn, x, u, nothing, j, lay.dt)
        A, B = _dyn_jac_discrete(dyn, x, u, n, j, lay.dt)
        return f, A, B
    end
    f = zeros(n); A = zeros(n, n); B = zeros(n, m)
    t = (j - 1) * lay.dt
    for p in 1:lay.np
        sr = lay.soff[p]+1 : lay.soff[p]+lay.sdim[p]
        ur = lay.Uc[p]
        ns = lay.sdim[p]
        fp = dyn.player_dynamics[p]
        step = z -> _rd3g_rk4(fp, view(z, 1:ns), view(z, ns+1:length(z)), t, lay.dt)
        z0 = vcat(x[sr], u[ur])
        J = ForwardDiff.jacobian(step, z0)::Matrix{Float64}
        f[sr] .= step(z0)
        A[sr, sr] .= view(J, :, 1:ns)
        B[sr, ur] .= view(J, :, ns+1:size(J, 2))
    end
    return f, A, B
end

"""
    _rd3g_dyn_hessians(game, lay, x, u, j, λ) -> Vector{Matrix}

For each player `p`, the joint Hessian `Σ_d λ^p_d ∇²_z f_d(x, u)` of the λ-weighted discrete dynamics over the
dual indices `D_p`. Zero for linear dynamics. Only used with `jacobian = :full`.
"""
function _rd3g_dyn_hessians(game::GameProblem, lay::RD3GLayout, x, u, j::Int, Λj::Vector{<:AbstractVector})
    n, m, np = lay.n, lay.m, lay.np
    nz = n + m
    if game.dynamics isa LinearDynamics
        return [zeros(nz, nz) for _ in 1:np]
    end
    dt = lay.dt
    z  = vcat(x, u)
    return map(1:np) do p
        D  = collect(lay.R[p])
        λp = Λj[p]
        f  = zz -> dot(λp, _discrete_step(game.dynamics, zz[1:n], zz[n+1:end], nothing, j, dt)[D])
        ForwardDiff.hessian(f, z)
    end
end
