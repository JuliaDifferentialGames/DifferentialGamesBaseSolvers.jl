# RD3G
**References:** Zhang & Tsiotras (2025), *Residual Descent Differential Dynamic Game (RD3G) – A Fast Newton Solver for Constrained General Sum Games*, ICRA. Reference implementation: https://github.com/Nick-Zhang1996/RD3G.
**Type:** Discrete-Time, Nonlinear, Constrained, Open-Loop (Generalized) Nash Equilibrium
**Description:** Newton iteration on the primal-dual KKT residual of the game (multiple shooting: the states are decision variables). Every iteration splits the inequality constraints into the *violated* ones (`h ≥ 0`, treated as equalities with a multiplier) and the *satisfied* ones (`h < 0`, kept satisfied by a log barrier whose gradient enters the residual, no multiplier), so the Newton system carries dual variables only for the violated rows. The step solves the linearised residual in the least-squares sense (sparse, LSCG with a sparse-QR fallback) and is accepted by a backtracking line search on `‖r‖`.

---

## Problem Class
- **Game type:** `GameProblem` (`PDGNEProblem`, `LQGameProblem`) with any private or shared inequality or equality constraints
- **Strategy:** open-loop (`OpenLoopStrategy`, `equilibrium_type = :OpenLoopNash`)

## Usage
```julia
sol = solve(game, RD3G())                          # the reference implementation's settings
sol = solve(game, rd3g_paper_options())            # + the paper's decreasing barrier weight
sol = solve(game, RD3G(linear_solver = :qr))       # exact sparse-QR step (robust on small games)
sol.converged, sol.solver_info[:status], sol.solver_info[:residual]
```
Full documentation, the options and the car-merging study are in the manual page *Solvers → RD3G*.

## Source layout
`src/rd3g.jl` (options, presets, capabilities) · `src/rd3g_layout.jl` (index maps, constraint probing) · `src/rd3g_derivs.jl` (cost, constraint and dynamics derivatives on their supports) · `src/rd3g_system.jl` (active set, residual, sparse Newton matrix) · `src/rd3g_linsolve.jl` (LSCG, regularised sparse QR, sparse LU) · `src/rd3g_solve.jl` (Newton loop, solution assembly).

## Capabilities
`:LQGame :NonlinearGame :GNEP :ConstrainedGame :UnconstrainedGame :DiscreteTime :SeparableDynamics :SharedConstraints :OpenLoopPolicies`

## Deviations from the reference implementation
Reference behaviour is the default. The following defects of the reference are **not** replicated:

| Reference defect | Here |
|------------------|------|
| returns the iterate *before* the converging step | returns the converged trial (reported with `:residual` and `:residual_trial`) |
| Python treats every `StopIteration` (also "not making progress") as converged | explicit statuses; converged only if `‖r‖ < tol` and no violated inequality row at the pre-step iterate |
| Python `dr_du` evaluates `dJ/du` at `x[k-1]` (`x_T` for `k = 0`) | consistent `(x_j, u_j)`; the Jacobian is verified by finite differences |
| `dynamics_residual_weight` differs between residual and Jacobian | no such weight |
| weak second-order check, Python only | none; `jacobian = :full` gives the exact curvature |

Other differences: constraint support is general (every private/shared inequality and equality of a `GameProblem`, with per-row owners; the reference has pairwise collision constraints only), the dynamics are the continuous right-hand side integrated by RK4 as in `ALGAMES` (the reference examples hand over a forward-Euler map), the `1e10` clamp of the barrier gradient is symmetric, a row that re-enters the violated set restarts its multiplier at 0, and the Python-only null-space projection of the step is not implemented. Extras, off by default: `multiplier_mode = :shared`, `jacobian = :full`, `barrier_update = :ipopt`, `tol_active`, `barrier_floor`, `fallback_full_jacobian`.

## Tests
`test/rd3g_tests.jl` (options, layout and index maps, finite-difference checks of every Jacobian block, linear solvers, LQ equilibria against an independent dense KKT solve and `ALGAMES`, constrained games against `DGSQP` and `best_response_gap`, active-set behaviour, status codes, warm starts) and `test/rd3g_merging_tests.jl` (car merging; needs DifferentialGamesBenchmarks). `test/paper_study.jl` is the scaling study of Table I of the paper (scheduled in `.github/workflows/RD3G.yml`).

## Known limitations
Local method. With the reference's constant barrier weight (`ρ = 20`, weight `0.05`) the point it returns is the equilibrium of the barrier-smoothed game, not the exact one; `rd3g_paper_options()` shrinks the weight. The reference LSCG tolerance (`1e-5`) can be too loose on small, ill-conditioned games (`linear_solver = :qr` or a tighter `lscg_tol` fixes it). The approximate Jacobian does not guarantee descent, and the line search can stall (`:line_search_failed`, the dominant failure on the 6–8 car merging games). `Float64` games only.
