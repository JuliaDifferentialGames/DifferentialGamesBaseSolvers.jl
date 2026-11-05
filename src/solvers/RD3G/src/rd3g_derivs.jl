# ============================================================================
# RD3G derivative providers: cost gradients/Hessians, constraint values/Jacobians/Hessians and the
# discrete dynamics Jacobians, all in the joint coordinates z = [x; u] of one node.
#
# Cost-argument convention (as ALGAMES/DGSQP): nonlinear costs receive the JOINT (x, u) and return joint
# derivatives; `LQStageCost`/`LQTerminalCost` receive the private slices in a separable-state game
# (`length(state_dims) == np`) and the full x with the player's own u otherwise.
# ============================================================================

# ── costs ───────────────────────────────────────────────────────────────────

"""
    _rd3g_stage_derivs(game, lay, i, x, u, j; order) -> (g, H)

Unscaled gradient `g ∈ ℝ^{n+m}` (and Hessian `H ∈ ℝ^{(n+m)²}` if `order ≥ 2`, else `nothing`) of player `i`'s stage
cost at node `j` in joint coordinates. Multiply by `objective.scaling` at the call site.
"""
function _rd3g_stage_derivs(game::GameProblem, lay::RD3GLayout, i::Int, x, u, j::Int; order::Int)
    c  = get_objective(game, i).stage_cost
    n, m = lay.n, lay.m
    g  = zeros(n + m)
    H  = order >= 2 ? zeros(n + m, n + m) : nothing
    ur = collect(lay.Uc[i])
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
    elseif c isa NonlinearStageCost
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
    else
        # generic fallback (e.g. JointLQStageCost): ForwardDiff on the joint evaluation
        f = z -> evaluate_stage_cost(c, z[1:n], z[n+1:end], nothing, j)
        z = vcat(x, u)
        g .= ForwardDiff.gradient(f, z)
        order >= 2 && (H .= ForwardDiff.hessian(f, z))
    end
    return g, H
end

"""
    _rd3g_terminal_derivs(game, lay, i, x; order) -> (g, H)

Same as [`_rd3g_stage_derivs`](@ref) for the terminal cost at `x_{N+1}`; the control block is zero.
"""
function _rd3g_terminal_derivs(game::GameProblem, lay::RD3GLayout, i::Int, x; order::Int)
    c  = get_objective(game, i).terminal_cost
    n, m = lay.n, lay.m
    g  = zeros(n + m)
    H  = order >= 2 ? zeros(n + m, n + m) : nothing
    if c isa LQTerminalCost
        sr = collect(lay.separable_state ? (lay.soff[i]+1 : lay.soff[i]+lay.sdim[i]) : (1:n))
        g[sr] .= terminal_cost_gradient(c, x[sr], nothing)
        order >= 2 && (H[sr, sr] .= terminal_cost_hessian(c, x[sr], nothing))
    elseif c isa NonlinearTerminalCost
        g[1:n] .= terminal_cost_gradient(c, x, nothing)
        order >= 2 && (H[1:n, 1:n] .= terminal_cost_hessian(c, x, nothing))
    else
        f = xx -> evaluate_terminal_cost(c, xx, nothing)
        g[1:n] .= ForwardDiff.gradient(f, x)
        order >= 2 && (H[1:n, 1:n] .= ForwardDiff.hessian(f, x))
    end
    return g, H
end

# ── constraints ─────────────────────────────────────────────────────────────

"""
    _rd3g_con_hessians(c, z, n, supp, t, nh) -> Vector{Matrix}

Joint Hessians `∇²h_r ∈ ℝ^{(n+m)²}` of the `nh` rows of constraint `c` at `z = [x; u]`, by nested ForwardDiff on
`evaluate_constraint` restricted to the support `supp` (joint indices the constraint depends on).
`constraint_jacobian` is not used: analytic Jacobians are typed `Float64` and do not accept dual numbers.
"""
function _rd3g_con_hessians(c, z::AbstractVector, n::Int, supp::Vector{Int}, t::Int, nh::Int)
    nz = length(z)
    ns = length(supp)
    f = zs -> begin
        zf = Vector{eltype(zs)}(z)
        zf[supp] .= zs
        evaluate_constraint(c, view(zf, 1:n), view(zf, n+1:nz), nothing, t)
    end
    Hflat = ForwardDiff.jacobian(zs -> vec(ForwardDiff.jacobian(f, zs)), Vector{Float64}(z[supp]))
    out = Vector{Matrix{Float64}}(undef, nh)
    for r in 1:nh
        H = zeros(nz, nz)
        for cidx in 1:ns
            H[supp[cidx], supp] .= Hflat[r + (cidx - 1) * nh, :]
        end
        out[r] = H
    end
    return out
end

# ── dynamics ────────────────────────────────────────────────────────────────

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
