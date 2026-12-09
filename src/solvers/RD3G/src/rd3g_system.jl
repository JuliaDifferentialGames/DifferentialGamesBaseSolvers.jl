# ============================================================================
# RD3G system: iterate, node data, active set, residual r(y) and Newton matrix ∇r(y).
#
# Per stage j and player p (s_p = objective scaling, w = 1/ρ the barrier weight, q_b = clamp(1/h_b),
# A_j = ∂f/∂x, B_j = ∂f/∂u, R_p/D_p the state/dual indices of p, U_p its controls):
#
#   Sx^p_j = s_p g^p_x,j[R_p] + A_jᵀ[D_p,R_p] λ^p_j − λ^p_{j−1}
#            + Σ_{a∈H⁺, p∈own(a)} μ_a ∇ₓh_a[R_p] − w Σ_{b∈H⁻, p∈own(b)} q_b ∇ₓh_b[R_p]      (j = 2…N+1)
#   Su^p_j = s_p g^p_u,j[U_p] + B_jᵀ[D_p,U_p] λ^p_j + Σ μ_a ∇ᵤh_a[U_p] − w Σ q_b ∇ᵤh_b[U_p]   (j = 1…N)
#   F_j    = f(x_j,u_j) − x_{j+1}
#   Hrow_a = h_a(x_j,u_j)                                                    (one per active slot)
#
# The barrier value is not part of r, only its gradient (as in the reference). Equality constraints are
# always in H⁺. The active set is evaluated once at the pre-step iterate and frozen for the line search.
# ============================================================================

# ── iterate ─────────────────────────────────────────────────────────────────

"""
    RD3GIterate

Primal-dual iterate: states `X ∈ ℝⁿˣ⁽ᴺ⁺¹⁾` (column 1 = x₀), joint controls `U ∈ ℝᵐˣᴺ`, per-player dynamics
multipliers `Λ[p] ∈ ℝ^{|D_p|×N}` and constraint multipliers `μ` indexed by slot (`layout.nslots`; only the
slots of the current active set enter `y`).
"""
mutable struct RD3GIterate
    X::Matrix{Float64}
    U::Matrix{Float64}
    Λ::Vector{Matrix{Float64}}
    μ::Vector{Float64}
end

Base.copy(it::RD3GIterate) = RD3GIterate(copy(it.X), copy(it.U), [copy(L) for L in it.Λ], copy(it.μ))

"""
    _rd3g_iterate(game, lay; U0 = nothing) -> RD3GIterate

`U0` (joint controls `m × N`, default zeros), `X` its rollout from `x₀`, zero multipliers.
"""
function _rd3g_iterate(game::GameProblem, lay::RD3GLayout; U0 = nothing)
    n, m, N = lay.n, lay.m, lay.N
    U = U0 === nothing ? zeros(m, N) : Matrix{Float64}(U0)
    X = zeros(n, N + 1)
    X[:, 1] .= game.initial_state
    for j in 1:N
        X[:, j+1] .= _discrete_step(game.dynamics, X[:, j], U[:, j], nothing, j, lay.dt)
    end
    return RD3GIterate(X, U, [zeros(length(lay.R[p]), N) for p in 1:lay.np], zeros(lay.nslots))
end

# ── node data ───────────────────────────────────────────────────────────────

"""
    RD3GNode

Everything evaluated at node `j`: dynamics step `f` and Jacobians `A`, `B` (j ≤ N); per-player joint cost gradient
`g` and, for second order, the cost Hessian `H[p]` restricted to the sorted joint indices `Hs[p]`; values `h`, joint
Jacobian `G` (with the nonzero columns `Gcols[k]` of every row) and Hessians `Hh[k]` of the constraint rows present
at the node (in `layout.rows_at[j]` order). `Hh[k]` is restricted to `layout.row_supp[a]` and empty for linear
constraints.
"""
struct RD3GNode
    j::Int
    f::Vector{Float64}
    A::Matrix{Float64}
    B::Matrix{Float64}
    g::Vector{Vector{Float64}}
    H::Vector{Matrix{Float64}}
    Hs::Vector{Vector{Int}}
    h::Vector{Float64}
    G::Matrix{Float64}
    Gcols::Vector{Vector{Int}}
    Hh::Vector{Matrix{Float64}}
end

"""
    _rd3g_nodes(game, lay, X, U; order = 1) -> Vector{RD3GNode}

Evaluate all nodes `1…N+1` at the states `X` and controls `U`. `order = 1` computes values and first
derivatives (enough for the residual and the line search), `order = 2` adds cost and constraint Hessians.
"""
function _rd3g_nodes(game::GameProblem, lay::RD3GLayout, X::AbstractMatrix, U::AbstractMatrix; order::Int = 1)
    n, m, N, np = lay.n, lay.m, lay.N, lay.np
    nodes = Vector{RD3GNode}(undef, N + 1)
    posmap = zeros(Int, lay.nrow)
    for j in 1:N+1
        x = X[:, j]
        u = j <= N ? U[:, j] : zeros(m)
        # dynamics
        if j <= N
            f, A, B = _rd3g_step_and_jacobian(game, lay, x, u, j)
        else
            f, A, B = zeros(0), zeros(0, 0), zeros(0, 0)
        end
        # costs
        gs = Vector{Vector{Float64}}(undef, np)
        Hs = Matrix{Float64}[]
        Hsupp = Vector{Int}[]
        for p in 1:np
            g, H, hs = j <= N ? _rd3g_stage_derivs(game, lay, p, x, u, j; order) :
                                _rd3g_terminal_derivs(game, lay, p, x; order)
            gs[p] = g
            if order >= 2
                push!(Hs, H); push!(Hsupp, hs)
            end
        end
        # constraints
        rows = lay.rows_at[j]
        nr   = length(rows)
        hv   = zeros(nr)
        G    = zeros(nr, n + m)
        Hh   = [zeros(0, 0) for _ in 1:nr]
        fill!(posmap, 0)
        for (k, a) in enumerate(rows)
            posmap[a] = k
        end
        z = vcat(x, u)
        for (ci, c) in enumerate(lay.cons)
            crows = lay.con_rows[ci]
            any(a -> posmap[a] != 0, crows) || continue
            v      = evaluate_constraint(c, x, u, nothing, j)
            Jx, Ju = constraint_jacobian(c, x, u, nothing, j)
            Hc = (order >= 2 && lay.curved[ci]) ?
                 _rd3g_con_hessians(c, z, n, lay.supp[ci], j, length(crows)) : nothing
            for (r, a) in enumerate(crows)
                k = posmap[a]
                k == 0 && continue
                hv[k] = v[r]
                G[k, 1:n] .= Jx[r, :]
                G[k, n+1:end] .= Ju[r, :]
                if Hc !== nothing
                    ix = lay.row_supp_in_con[a]
                    Hh[k] = Hc[r, ix, ix]
                end
            end
        end
        Gcols = [findall(!iszero, view(G, k, :)) for k in 1:nr]
        nodes[j] = RD3GNode(j, f, A, B, gs, Hs, Hsupp, hv, G, Gcols, Hh)
    end
    return nodes
end

# ── active set ──────────────────────────────────────────────────────────────

"""
    RD3GActiveSet

`active[f]` for every flat (node, row) id `f`: the row is in H⁺ (equality constraint, or inequality with
`h ≥ −tol_active`) and carries multiplier slots; all other inequality rows are in H⁻ (barrier).
`slot_col[s]` is the μ column of slot `s` in `y` (0 if its row is not active) and `nact` the number of columns.
"""
struct RD3GActiveSet
    active::BitVector
    slot_col::Vector{Int}
    nact::Int
end

function _rd3g_active_set(lay::RD3GLayout, nodes::Vector{RD3GNode}, solver::RD3G)
    active   = falses(lay.nflat)
    slot_col = zeros(Int, lay.nslots)
    nact = 0
    for j in 1:lay.N+1, (k, a) in enumerate(lay.rows_at[j])
        f = _rd3g_flat(lay, j, k)
        if lay.is_eq[a] || nodes[j].h[k] >= -solver.tol_active
            active[f] = true
            for s in _rd3g_slots(lay, f)
                nact += 1
                slot_col[s] = nact
            end
        end
    end
    return RD3GActiveSet(active, slot_col, nact)
end

# ── residual ────────────────────────────────────────────────────────────────

# Player owner list and multiplier of slot `s` of row `a`: per-player slots belong to one owner, the shared slot to all.
@inline _rd3g_slot_owners(lay::RD3GLayout, a::Int, s_local::Int) =
    lay.multiplier_mode === :per_player ? (lay.owners[a][s_local]:lay.owners[a][s_local]) : lay.owners[a]

@inline _rd3g_barrier_q(h::Float64, cap::Float64, floor::Float64) = clamp(1 / min(h, -floor), -cap, cap)

"""
    _rd3g_residual(game, lay, nodes, it, aset, solver; w) -> (r, barrier_violated)

The residual `r(y)` for the frozen active set `aset`. `barrier_violated` is `true` if a row in H⁻ has `h ≥ 0`
at this iterate (a line-search trial that crossed a barrier); the residual is then huge but finite.
"""
function _rd3g_residual(game::GameProblem, lay::RD3GLayout, nodes::Vector{RD3GNode}, it::RD3GIterate,
                        aset::RD3GActiveSet, solver::RD3G; w::Float64)
    n, m, N, np = lay.n, lay.m, lay.N, lay.np
    nr, _ = _rd3g_dims(lay, aset.nact)
    r = zeros(nr)
    barrier_violated = false
    for j in 1:N+1
        nd = nodes[j]
        for p in 1:np
            sp = get_objective(game, p).scaling
            R, Uc = lay.R[p], lay.Uc[p]
            g = nd.g[p]
            if j >= 2   # state stationarity (x₁ is fixed)
                for (ri, s) in enumerate(R)
                    r[_rd3g_sxrow(lay, p, j, ri)] += sp * g[s]
                end
                # − λ_{j−1}
                for (ri, _) in enumerate(R)
                    r[_rd3g_sxrow(lay, p, j, ri)] -= it.Λ[p][ri, j-1]
                end
            end
            if j <= N
                for (ci, c) in enumerate(Uc)
                    r[_rd3g_surow(lay, p, j, ci)] += sp * g[n + c]
                end
                λ = view(it.Λ[p], :, j)
                if j >= 2
                    Ax = nd.A[R, R]' * λ
                    for ri in eachindex(R)
                        r[_rd3g_sxrow(lay, p, j, ri)] += Ax[ri]
                    end
                end
                Bu = nd.B[R, Uc]' * λ
                for ci in eachindex(Uc)
                    r[_rd3g_surow(lay, p, j, ci)] += Bu[ci]
                end
            end
        end
        if j <= N
            for s in 1:n
                r[_rd3g_dynrow(lay, j, s)] = nd.f[s] - it.X[s, j+1]
            end
        end
        # constraints
        for (k, a) in enumerate(lay.rows_at[j])
            f = _rd3g_flat(lay, j, k)
            h = nd.h[k]
            gz = view(nd.G, k, :)
            if aset.active[f]
                for (sl, s) in enumerate(_rd3g_slots(lay, f))
                    μ = it.μ[s]
                    _rd3g_add_stationarity!(r, lay, j, _rd3g_slot_owners(lay, a, sl), μ, gz)
                    r[_rd3g_hrow(lay, aset.slot_col[s])] = h
                end
            else
                h >= 0 && (barrier_violated = true)
                coef = -w * _rd3g_barrier_q(h, solver.barrier_cap, solver.barrier_floor)
                _rd3g_add_stationarity!(r, lay, j, lay.owners[a], coef, gz)
            end
        end
    end
    return r, barrier_violated
end

# r[Sx^p_j] += c ∇ₓh[R_p],  r[Su^p_j] += c ∇ᵤh[U_p]  for each owner p.
function _rd3g_add_stationarity!(r, lay::RD3GLayout, j::Int, owners, c::Float64, gz)
    n, N = lay.n, lay.N
    for p in owners
        if j >= 2
            for (ri, s) in enumerate(lay.R[p])
                r[_rd3g_sxrow(lay, p, j, ri)] += c * gz[s]
            end
        end
        if j <= N
            for (ci, cc) in enumerate(lay.Uc[p])
                r[_rd3g_surow(lay, p, j, ci)] += c * gz[n + cc]
            end
        end
    end
    return nothing
end

# ── Newton matrix ───────────────────────────────────────────────────────────

# M[ii, S[jj]] += c · Hsub[pos(Zp[ii] in S), jj] for the rows of M whose joint index lies in the support S of Hsub.
function _rd3g_add_sub!(M::Matrix{Float64}, touched::BitVector, Zp::Vector{Int}, S::Vector{Int}, Hsub::Matrix{Float64}, c::Float64)
    for (ii, zr) in enumerate(Zp)
        ip = _rd3g_pos(S, zr)
        ip == 0 && continue
        for (jj, zc) in enumerate(S)
            M[ii, zc] += c * Hsub[ip, jj]
            touched[zc] = true
        end
    end
    return nothing
end

mutable struct _RD3GTriplets
    I::Vector{Int}
    J::Vector{Int}
    V::Vector{Float64}
end
_RD3GTriplets() = _RD3GTriplets(Int[], Int[], Float64[])
@inline function _push!(t::_RD3GTriplets, i::Int, j::Int, v::Float64)
    v == 0.0 && return nothing
    push!(t.I, i); push!(t.J, j); push!(t.V, v)
    return nothing
end

"""
    _rd3g_jacobian(game, lay, nodes, it, aset, solver; w) -> SparseMatrixCSC

The Newton matrix `∂r/∂y` for the frozen active set. `nodes` must come from `_rd3g_nodes(...; order = 2)`.

`solver.jacobian = :reference` reproduces the reference implementation: the block of stationarity rows of node `j`
with respect to the node's `[x_j; u_j]` contains the cost Hessian, `μ∇²h` of active rows and the barrier
Hessian `w q(−∇²h + q∇h∇hᵀ)` of inactive rows, but **not** the mixed state–control entries and **not** the
`λ·∂²f` terms. `:full` is the exact Jacobian of `_rd3g_residual`.
"""
function _rd3g_jacobian(game::GameProblem, lay::RD3GLayout, nodes::Vector{RD3GNode}, it::RD3GIterate,
                        aset::RD3GActiveSet, solver::RD3G; w::Float64)
    n, m, N, np = lay.n, lay.m, lay.N, lay.np
    nr, nc = _rd3g_dims(lay, aset.nact)
    T = _RD3GTriplets()
    full = solver.jacobian === :full
    nz = n + m

    Ms = [zeros(length(lay.Zp[p]), nz) for p in 1:np]       # reused per (node, player)
    touched = falses(nz)
    cols = Int[]
    for j in 1:N+1
        nd = nodes[j]
        # ── second-order stationarity blocks  ∂S^p/∂z_j ─────────────────────
        dynH = (full && j <= N) ?
               _rd3g_dyn_hessians(game, lay, it.X[:, j], it.U[:, j], j, [it.Λ[p][:, j] for p in 1:np]) : nothing
        for p in 1:np
            sp = get_objective(game, p).scaling
            Zp = lay.Zp[p]
            nR = length(lay.R[p])
            M  = Ms[p]
            fill!(M, 0.0); fill!(touched, false)
            # cost Hessian over its support
            Hc, hs = nd.H[p], nd.Hs[p]
            for (ii, zr) in enumerate(Zp)
                ip = _rd3g_pos(hs, zr)
                ip == 0 && continue
                for (jj, zc) in enumerate(hs)
                    M[ii, zc] += sp * Hc[ip, jj]
                    touched[zc] = true
                end
            end
            if dynH !== nothing
                M .+= dynH[p][Zp, :]
                fill!(touched, true)
            end
            # constraint curvature: μ∇²h of active rows, barrier Hessian w q(−∇²h + q∇h∇hᵀ) of the others
            for (k, a) in enumerate(lay.rows_at[j])
                p in lay.owners[a] || continue
                f  = _rd3g_flat(lay, j, k)
                Hk = nd.Hh[k]
                S  = lay.row_supp[a]
                gz = view(nd.G, k, :)
                if aset.active[f]
                    isempty(Hk) && continue
                    for (sl, s) in enumerate(_rd3g_slots(lay, f))
                        p in _rd3g_slot_owners(lay, a, sl) || continue
                        c = it.μ[s]
                        c == 0.0 && continue
                        _rd3g_add_sub!(M, touched, Zp, S, Hk, c)
                    end
                else
                    q = _rd3g_barrier_q(nd.h[k], solver.barrier_cap, solver.barrier_floor)
                    isempty(Hk) || _rd3g_add_sub!(M, touched, Zp, S, Hk, -w * q)
                    cw = w * q * q
                    gc = nd.Gcols[k]
                    for (ii, zr) in enumerate(Zp)
                        gr = gz[zr]
                        gr == 0.0 && continue
                        for zc in gc
                            M[ii, zc] += cw * gr * gz[zc]
                            touched[zc] = true
                        end
                    end
                end
            end
            # scatter, honouring: x₁ fixed, no controls at N+1, and (reference) no mixed state–control entries
            empty!(cols)
            for zc in 1:nz
                touched[zc] && push!(cols, zc)
            end
            for (rr, zr) in enumerate(Zp)
                row_is_state = rr <= nR
                row_is_state && j == 1 && continue
                !row_is_state && j == N + 1 && continue
                row = row_is_state ? _rd3g_sxrow(lay, p, j, rr) : _rd3g_surow(lay, p, j, rr - nR)
                for zc in cols
                    col_is_state = zc <= n
                    col_is_state && j == 1 && continue
                    !col_is_state && j == N + 1 && continue
                    !full && (row_is_state != col_is_state) && continue
                    col = col_is_state ? _rd3g_xcol(lay, j, zc) : _rd3g_ucol(lay, j, zc - n)
                    _push!(T, row, col, M[rr, zc])
                end
            end
        end

        # ── dynamics multiplier columns ─────────────────────────────────────
        for p in 1:np
            R, Uc = lay.R[p], lay.Uc[p]
            if j <= N
                if j >= 2
                    Ap = nd.A[R, R]
                    for (ri, _) in enumerate(R), (di, _) in enumerate(R)
                        _push!(T, _rd3g_sxrow(lay, p, j, ri), _rd3g_lcol(lay, p, j, di), Ap[di, ri])
                    end
                end
                Bp = nd.B[R, Uc]
                for (ci, _) in enumerate(Uc), (di, _) in enumerate(R)
                    _push!(T, _rd3g_surow(lay, p, j, ci), _rd3g_lcol(lay, p, j, di), Bp[di, ci])
                end
            end
            if j >= 2   # −λ_{j−1}
                for ri in eachindex(R)
                    _push!(T, _rd3g_sxrow(lay, p, j, ri), _rd3g_lcol(lay, p, j - 1, ri), -1.0)
                end
            end
        end

        # ── dynamics rows F_j ───────────────────────────────────────────────
        if j <= N
            for s in 1:n
                row = _rd3g_dynrow(lay, j, s)
                if j >= 2
                    for c in 1:n
                        _push!(T, row, _rd3g_xcol(lay, j, c), nd.A[s, c])
                    end
                end
                for c in 1:m
                    _push!(T, row, _rd3g_ucol(lay, j, c), nd.B[s, c])
                end
                _push!(T, row, _rd3g_xcol(lay, j + 1, s), -1.0)
            end
        end

        # ── constraint multiplier columns and constraint rows ───────────────
        for (k, a) in enumerate(lay.rows_at[j])
            f = _rd3g_flat(lay, j, k)
            aset.active[f] || continue
            gz = view(nd.G, k, :)
            for (sl, s) in enumerate(_rd3g_slots(lay, f))
                kcol = aset.slot_col[s]
                col  = _rd3g_mcol(lay, kcol)
                hrow = _rd3g_hrow(lay, kcol)
                for p in _rd3g_slot_owners(lay, a, sl)
                    if j >= 2
                        for (ri, st) in enumerate(lay.R[p])
                            _push!(T, _rd3g_sxrow(lay, p, j, ri), col, gz[st])
                        end
                    end
                    if j <= N
                        for (ci, cc) in enumerate(lay.Uc[p])
                            _push!(T, _rd3g_surow(lay, p, j, ci), col, gz[n + cc])
                        end
                    end
                end
                if j >= 2
                    for st in 1:n
                        _push!(T, hrow, _rd3g_xcol(lay, j, st), gz[st])
                    end
                end
                if j <= N
                    for c in 1:m
                        _push!(T, hrow, _rd3g_ucol(lay, j, c), gz[n + c])
                    end
                end
            end
        end
    end
    return sparse(T.I, T.J, T.V, nr, nc)
end

# ── packing ─────────────────────────────────────────────────────────────────

"""
    _rd3g_pack(lay, it, aset) -> Vector

Flatten the iterate into `y = [x₂…x_{N+1} | u₁…u_N | λ | μ(active slots)]`.
"""
function _rd3g_pack(lay::RD3GLayout, it::RD3GIterate, aset::RD3GActiveSet)
    _, nc = _rd3g_dims(lay, aset.nact)
    y = zeros(nc)
    n, m, N = lay.n, lay.m, lay.N
    for j in 2:N+1, s in 1:n
        y[_rd3g_xcol(lay, j, s)] = it.X[s, j]
    end
    for j in 1:N, c in 1:m
        y[_rd3g_ucol(lay, j, c)] = it.U[c, j]
    end
    for p in 1:lay.np, j in 1:N, d in 1:length(lay.R[p])
        y[_rd3g_lcol(lay, p, j, d)] = it.Λ[p][d, j]
    end
    for s in 1:lay.nslots
        aset.slot_col[s] > 0 && (y[_rd3g_mcol(lay, aset.slot_col[s])] = it.μ[s])
    end
    return y
end

"""
    _rd3g_unpack(lay, it0, aset, y) -> RD3GIterate

Inverse of [`_rd3g_pack`](@ref); `x₁` and the multiplier slots outside the active set are taken from `it0`.
"""
function _rd3g_unpack(lay::RD3GLayout, it0::RD3GIterate, aset::RD3GActiveSet, y::AbstractVector)
    it = copy(it0)
    n, m, N = lay.n, lay.m, lay.N
    for j in 2:N+1, s in 1:n
        it.X[s, j] = y[_rd3g_xcol(lay, j, s)]
    end
    for j in 1:N, c in 1:m
        it.U[c, j] = y[_rd3g_ucol(lay, j, c)]
    end
    for p in 1:lay.np, j in 1:N, d in 1:length(lay.R[p])
        it.Λ[p][d, j] = y[_rd3g_lcol(lay, p, j, d)]
    end
    for s in 1:lay.nslots
        aset.slot_col[s] > 0 && (it.μ[s] = y[_rd3g_mcol(lay, aset.slot_col[s])])
    end
    return it
end
