# ============================================================================
# RD3G linear algebra: the least-squares Newton step  min_Δ ‖J Δ + r‖₂.
#
# The reference solves this with Eigen's LeastSquaresConjugateGradient (diagonally preconditioned CG on the
# normal equations, started at 0, tolerance 1e-5, at most 2·ncols iterations) and falls back to SparseQR when
# it does not converge. The per-player multiplier mode duplicates every pair-constraint row, so J is square but
# rank deficient; the system is consistent, and CG from zero returns its minimum-norm solution.
# Only SparseArrays/LinearAlgebra stdlib routines are used (UMFPACK `lu`, SPQR `qr`, CHOLMOD `cholesky`).
# ============================================================================

"""
    _rd3g_lscg(A, b; tol = 1e-5, maxit = 0) -> (x, converged, iters)

Preconditioned CG on `AᵀA x = Aᵀb` from `x = 0` (Eigen's LeastSquaresConjugateGradient): preconditioner
`diag(AᵀA)⁻¹` (1 for empty columns), stop when `‖Aᵀ(b − Ax)‖ < tol ‖Aᵀb‖`, at most `maxit` iterations
(`0` ⇒ `2·ncols`). Returns `converged = false` if the iteration cap is hit or a breakdown makes the iterate
non-finite.
"""
function _rd3g_lscg(A::SparseMatrixCSC{Float64}, b::AbstractVector{Float64}; tol::Float64 = 1e-5, maxit::Int = 0)
    m, n = size(A)
    maxit = maxit <= 0 ? 2n : maxit
    d = zeros(n)
    @inbounds for j in 1:n
        s = 0.0
        for k in nzrange(A, j)
            s += A.nzval[k]^2
        end
        d[j] = s > 0 ? 1 / s : 1.0
    end
    x = zeros(n)
    r = copy(b)
    g = A' * r                     # normal-equation residual
    thr = tol^2 * dot(g, g)
    thr == 0 && return x, true, 0   # Aᵀb = 0 ⇒ x = 0 solves the normal equations
    z = d .* g
    p = copy(z)
    q = zeros(m)
    γ = dot(g, z)
    it = 0
    while it < maxit && dot(g, g) >= thr
        mul!(q, A, p)
        qq = dot(q, q)
        qq > 0 || break
        α = γ / qq
        x .+= α .* p
        r .-= α .* q
        mul!(g, A', r)
        z .= d .* g
        γn = dot(g, z)
        p .= z .+ (γn / γ) .* p
        γ = γn
        it += 1
    end
    ok = all(isfinite, x) && dot(g, g) < thr
    return x, ok, it
end

# Sparse QR (SPQR) solve of the Tikhonov-regularized problem  min ‖A D y − b‖² + ε²‖y‖²,  x = D y,  via the stacked
# matrix [A D; εI], where D scales every column to unit norm and ε = 1e-8. For a consistent rank-deficient system (e.g. the
# duplicated pair-constraint rows of the per-player multiplier mode) this returns, up to O(ε²/σ²), the minimum-norm
# solution in the scaled variables. Plain `qr(A) \ b` returns a *basic* solution there, whose arbitrary null-space
# component forces tiny line-search steps (observed on pair-constraint games). The column scaling matters: barrier
# rows near the boundary make the columns of A differ by ten orders of magnitude, and an ε relative to ‖A‖ would
# wipe out the small, legitimate singular directions. Also handles wide systems.
function _rd3g_qr(A::SparseMatrixCSC{Float64}, b::AbstractVector{Float64})
    nc = size(A, 2)
    nc == 0 && return zeros(0)
    d = [norm(view(A.nzval, nzrange(A, j))) for j in 1:nc]
    d[d .== 0] .= 1.0
    As = A * spdiagm(0 => 1 ./ d)
    ε = 1e-8
    y = qr([As; ε * sparse(1.0I, nc, nc)]) \ [b; zeros(nc)]
    return Vector{Float64}(y) ./ d
end

"""
    _rd3g_reduce(J, r, drop_rows) -> (A, b, rows, cols)

Drop empty columns (always) and empty rows (`drop_rows`) of the Newton matrix; `rows`/`cols` are the kept indices.
"""
function _rd3g_reduce(J::SparseMatrixCSC{Float64}, r::AbstractVector{Float64}, drop_rows::Bool)
    colnnz = diff(J.colptr)
    cols = findall(>(0), colnnz)
    if drop_rows
        rownnz = zeros(Int, size(J, 1))
        for k in J.rowval
            rownnz[k] += 1
        end
        rows = findall(>(0), rownnz)
    else
        rows = collect(1:size(J, 1))
    end
    A = J[rows, cols]
    return A, r[rows], rows, cols
end

"""
    _rd3g_newton_step(J, r, solver) -> (Δ, info)

Solve `J Δ = −r` in the least-squares sense with `solver.linear_solver`:

- `:lscg` — LSCG only; `info.ok = false` if it does not converge;
- `:lscg_qr` — LSCG, falling back to sparse QR (the reference);
- `:qr` — sparse QR (SPQR) of the regularized problem, which yields the minimum-norm solution of rank-deficient
  and wide systems (see `_rd3g_qr`);
- `:lu` — sparse LU for the square (`:shared` multiplier) system, falling back to `:lscg_qr` if the factorization
  is singular or the reduced system is not square.

`info = (ok, used, converged_lscg, iters)`; `used` is the method that produced `Δ`. `Δ` has the full length of `y`
(zero for dropped columns). `ok = false` if the step is non-finite.
"""
function _rd3g_newton_step(J::SparseMatrixCSC{Float64}, r::AbstractVector{Float64}, solver::RD3G)
    A, b, rows, cols = _rd3g_reduce(J, -r, solver.drop_empty_rows)
    mr, nc = size(A)
    mode = solver.linear_solver
    methods = mode === :lu   ? (mr == nc ? (:lu, :lscg, :qr) : (:lscg, :qr)) :
              mode === :qr   ? (:qr,) :
              mode === :lscg ? (:lscg,) : (:lscg, :qr)

    x = zeros(nc)
    used = :none
    lscg_ok = false
    iters = 0
    ok = false
    for meth in methods
        xm, okm, itm = _rd3g_try_method(meth, A, b, solver)
        meth === :lscg && (lscg_ok = okm; iters = itm)
        if okm
            x, used, ok = xm, meth, true
            break
        end
    end

    Δ = zeros(size(J, 2))
    Δ[cols] .= x
    return Δ, (; ok, used, converged_lscg = lscg_ok, iters)
end

# One solve attempt; factorization failures are reported as `ok = false`, not thrown.
function _rd3g_try_method(meth::Symbol, A::SparseMatrixCSC{Float64}, b::Vector{Float64}, solver::RD3G)
    nc = size(A, 2)
    try
        if meth === :lscg
            return _rd3g_lscg(A, b; tol = solver.lscg_tol, maxit = solver.lscg_max_iter)
        elseif meth === :lu
            x = Vector{Float64}(lu(A) \ b)
            return x, all(isfinite, x), 0
        else  # :qr
            x = _rd3g_qr(A, b)
            return x, all(isfinite, x), 0
        end
    catch e
        e isa Union{SingularException, ZeroPivotException, PosDefException, ErrorException, ArgumentError, DimensionMismatch} ||
            rethrow()
        return zeros(nc), false, 0
    end
end
