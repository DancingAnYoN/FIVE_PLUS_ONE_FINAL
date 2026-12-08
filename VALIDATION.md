# Validation status and scientific limitations

**5+1 port.** The solver now runs in D dimensions (default D = 6). The 5+1
equations of the notes (Sec. 5.3) were checked symbolically (SymPy, n = 2, 3,
4): the Tangherlini IEF slice satisfies both constraints and is stationary;
the mass-parameter ODE follows from the constraints; the horizon-locking law
ḟ = κJ²(Π+Φ)²/(n(n-1)a²) is the unique solution of ∂_t(aJB) = 0 at aJB = 1;
the generalised Fortran K^r_r keeps X = arB - a² + 1 at zero where Π = Φ.
No mass function is used: a is integrated from the Hamiltonian constraint.
In D = 4 the code agrees with the stored output of the 3+1 solver (which used
the Misner–Sharp mass) to truncation error (observer signals and f to <1e-5, the
final Φ, Π to ~2e-4 of their maxima at dr = 0.5); the
D = 6 tests cover vacuum stationarity, horizon locking during accretion and a
two-resolution Hamiltonian-residual check.

**Late-time noise from the pulse cutoff (fixed).** A run with r0 = 10 M0 and the
old default cutoff (χ from 6 to 9 M0) showed, after the D = 6 ringdown, |φ| ~ 1e-11
at r = 30 M0 changing sign at almost every output sample. Diagnostic runs
(`params/diagnostics/`, t ≤ 400): halving dr cut this signal by about 1e3, and
without the cutoff it disappeared (no sign changes after t ≈ 150, |φ| < 1e-16).
The cutoff is C∞ but not analytic and was cutting into the pulse. It is now off
by default, and `warn_cutoff` warns when an enabled cutoff overlaps the pulse.
In D = 4 the same noise hides under the t^-3 tail. None of the
physics acceptance checks of Section 3 have been done for D = 6, and the
D = 4 QNM and tail references below do not apply there.

The software checks below pass; the physics acceptance checks of Section 3 are
not done. Passing tests show that the code does what it is written to do, not
that its QNM or tail results are physically converged.

## 1. Software checks

1. `julia --project=. -e "using Pkg; Pkg.test()"`: unit, integration and
   regression tests, including a comparison with stored reference output
   (`test/regression/reference/`).
2. `julia --project=. scripts/run.jl test/ci_run.toml`: end-to-end run from a
   parameter file; all values finite, versioned CSV and TOML written.
3. A vacuum run (`pulse_amplitude = 0`): `f` and `ḟ` identically zero,
   horizon mass exactly `M0`.
4. `julia --project=viz test/visual_smoke.jl`: PNG and MP4 rendered from
   saved data (needs OpenGL; not run in CI).

CI runs 1 and 2 on Julia 1.12, Linux and Windows.

## 2. Earlier defects and their guards

- Invalid GLMakie UUID: exact registry UUID in `viz/Project.toml`.
- `2f2` read as a Float32 literal: RK4 sums use `2*f2`.
- World-age failure after `include` inside `main`: modules load at top level.
- Fixed-J observer leaving the grid: explicit error with the geometry.
- Unphysical horizon growth: fail-fast mass-budget check in `run_evolution`.
- Solver and visualization coupling: GLMakie only in the `viz/` environment.
- Data not reusable: versioned portable CSV and TOML, `load_run`.
- Typos in run parameters: unknown keys in the parameter file are errors.

## 3. Physics validation ladder

1. **Vacuum:** `MMIEF.vacuum_rhs()` near machine zero; long vacuum runs stay
   static.
2. **Constraints:** compare the Hamiltonian residual, horizon residual and
   scalar reduction constraint `Φ - ∂_r φ` across resolutions.
3. **Convergence:** run `dr = 0.5, 0.25, 0.125` on the same domain and Courant
   number; check fourth-order convergence in the smooth interior, not only
   small constraints in one run. Boundary stencils and the constraint solve
   may lower the global order; KO dissipation and well-balancing are numerical
   choices that must not change the converged result.
4. **Outer boundary:** repeat with larger `rmax` to find when reflections
   appear; with `rmax = "auto"` none can reach an observer before `t_max`.
5. **Fixed background:** check scalar evolution against the analytic
   Schwarzschild potential with the same analysis pipeline.
6. **Ringdown:** the scalar spherical `l = 0` fundamental mode is
   `M_f ω = 0.110455 - 0.104896 i` with `exp(-iωT)`: period about 56.9 M_f,
   e-folding time about 9.53 M_f, so the signal drops about 390× per period
   and few cycles are visible. Judge a fit by its stability across windows,
   observers and resolutions.
7. **Tail:** the generic fixed-radius scalar tail for compact data is
   `φ ~ T^-3`; window, radius and domain size matter. Inspect the local power
   index `-d ln|φ| / d ln T` and its drift.

Propagation between observers: at `f = 0` the MMIEF outgoing travel time is
`ΔT = Δr + 4M ln[(r2 - 2M)/(r1 - 2M)]`, not the Schwarzschild tortoise delay
with coefficient `2M` (`mmief_outgoing_delay`).

## 4. Known results so far

An earlier exploratory QNM fit reported median frequency deviations of about
15% at `J = 10 M0` and 18% at `J = 30 M0`, and damping deviations of about
53% and 61%, varying strongly with the window. This is an inconclusive
extraction, not a measured error. Risks: few visible cycles, contamination of
the ringdown window by the prompt response or the tail, search-grid edges,
resolution, outer boundary and observer interpolation.
