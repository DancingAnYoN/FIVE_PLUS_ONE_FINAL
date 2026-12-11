# Agent instructions — MMIEF Einstein–Klein–Gordon project

These repository-level instructions apply to code changes, numerical experiments,
and scientific explanations involving this repository. Use the skill
`.agents/skills/mmief-ekg/SKILL.md` when working specifically on this implementation;
use the two more general skills for reusable derivations or algorithms.

## Scope and scientific status

- The repository implements a **constraint-solved**, spherically symmetric,
  massless Einstein–Klein–Gordon (EKG) evolution in **D spacetime dimensions,
  default D = 6 (5+1)** (`Config.dimension`, `[physics] dimension`; n = D - 2,
  kappa_D = 8 pi; D = 4 is the original 3+1 solver and the regression oracle) in modified ingoing
  Eddington–Finkelstein (MMIEF) coordinates, inspired by Marsa–Choptuik (1996):
  `B, Phi, Pi, varphi, f` are evolved; `a`, `A`, `fdot` are solved at every RK4 stage.
- This is a **research prototype**, not a convergence-validated QNM/Price-tail solver.
- Never represent a visual match, a grid-search fit, or a passing unit test as
  physical convergence or independent verification. Distinguish *derived*,
  *implemented*, *tested*, and *not yet validated* claims.
- Read `README.md` (workflow, source layout), `EQUATIONS.md`, `SETTINGS.md`
  and `VALIDATION.md` for code-aligned documentation.

## Mandatory mathematical conventions

- Signature `(-,+,...,+)`, units `G_D=c=1`, MTW curvature conventions.
- `M0` is the length unit: horizon radius `r_h = 2 M0` in every D; Tangherlini
  mass parameter `mu0 = (2 M0)^(D-3)`. No mass function (Misner–Sharp or other)
  is used in the solver: a is integrated from the Hamiltonian constraint.
- Extrinsic curvature `K_ij = -(1/2) L_n gamma_ij`.
- Metric `ds²=-alpha² dt²+a²(dr+beta dt)²+J² dOmega²_{D-2}`.
- Gauge: `J=r+f(t)` and `alpha=a(1-beta)`; `r` is the fixed numerical grid.
- `A=K^r_r`, `B=K^theta_theta`, `Phi=partial_r(varphi)`,
  `Pi=(a/alpha)(partial_t(varphi)-beta Phi)`.
- The scalar is `varphi`, not a generic wave variable `u` when discussing physics.
- Courant number `C=Delta t/Delta r` (reserve capital C for it).
- Observer time `T=t-f(t)`; a fixed areal radius `J_obs` corresponds to
  **moving grid coordinate** `r_obs(t)=J_obs-f(t)`.

## Code architecture and commands

- Source: Julia package `src/MMIEF.jl`; CLI entry: `scripts/run.jl PARAMETERS.toml`.
- Every run is described by a TOML parameter file; `params/example.toml`
  documents every key (format in `SETTINGS.md`). There are no size presets.
- MATLAB/NumPy-style reasoning is not a substitute for verifying Julia semantics.
- Example run: `julia --project=. scripts/run.jl params/example.toml`
  (results in `results/example/`). The example and the `Config` defaults are the
  Float128 reference run (r0 = 10, dr = 0.125, rmax = 1060, t = 1000, J = r = 30,
  about 11 h); tests pin small Float64 settings through `test/test_config.jl`.
- Core tests: `julia --project=. -e 'using Pkg; Pkg.test()'`.
- GLMakie is in **separate** `viz/` environment. First-time setup, from root:
  `julia --project=viz -e 'using Pkg; Pkg.develop(path=abspath(".")); Pkg.instantiate()'`.
- Movie: `julia --project=viz scripts/render_movie.jl results/example`.
- Observer history: `julia --project=viz scripts/render_observer_history.jl results/example`.
- QNM comparison: `julia --project=. scripts/check_qnm_vs_theory.jl results/example`.
- QNM plots: `julia --project=viz scripts/render_qnm_visualization.jl results/example`.
- Amplitude scan (viz/AmplitudeScan.jl): `julia --project=viz scripts/render_amplitude_scan.jl results/a results/b results/c`.
- `.github/workflows/viz.yml` runs every analysis/plot script on short D = 6 runs (xvfb).
- A new clone does not contain run data; generate it first. Generated outputs live
  under `results/` and should not be committed by default.

## Safe modification workflow

1. Identify the relevant equations in `EQUATIONS.md`, and inspect the corresponding
   `src/` implementation before changing either.
2. Preserve physics conventions and the boundary/horizon contracts; state any
   changed assumptions explicitly and update the reference documentation.
3. Keep generic MoL/RK4 numerics independent from physical constraint projection.
4. Do not import GLMakie in `src/`; retain a separate visualization environment.
5. Add/adjust focused tests. For physics-affecting changes, run vacuum,
   constraints, convergence and outer-boundary checks as appropriate.
6. Do not regenerate `test/regression/reference/` casually; it is the
   regression oracle. Regenerate it only for a deliberate change of the
   numerics, and say so in the commit.
7. Avoid Julia `2f2` and `2f3` in RK4 sums (Julia may parse them as Float32
   literals); use `2*f2`, `2*f3`.
8. Avoid including freshly defined visualization modules inside a function and
   immediately invoking them (Julia world-age issue). Prefer top-level imports.
9. Use `String.(strip.(split(...)))` or generic `AbstractString` interfaces when
   loading CSV headings; `split` returns `SubString` values.
10. If you cannot execute Julia/GLMakie, say so and report only the checks done.

## QNM/tail discipline

Reference values and default windows per dimension are in
`scripts/reference_values.jl` (used by every analysis script and viz module);
the ringdown/QNM scripts refuse dimensions without a tabulated mode.

- Scalar spherical (l = 0) fundamental QNM, `exp(-i omega t)`, in units of the
  horizon "mass" `M_h = J_h/2`: D = 4 (Schwarzschild) `M omega = 0.110455 - 0.104896 i`;
  D = 6 (Tangherlini) `M omega = 0.4447199 - 0.2665494 i`
  (`r_h omega = 0.8894397 - 0.5330988 i`, own spectral calculation, confirmed
  by the 5+1 fits to 1e-4). These are **not** gravitational `l=2` references.
- Check final-mass normalization, time coordinate, ringdown interval, fit
  residual, parameter-window sensitivity, multiple observers and grid resolutions.
- The MMIEF stationary outgoing null travel time is
  `Delta T = Delta r + 4M ln[(r2-2M)/(r1-2M)]` in D = 4; do not silently substitute
  the Schwarzschild tortoise delay with coefficient `2M`. Other D: `MMIEF.mmief_outgoing_delay(..., D)`.
- Fixed-radius l = 0 tails: D = 4 `varphi ~ t^(-3)`; even D > 4, linear theory
  `t^(-(3D-8))` (D = 6: `t^-10`, Cardoso et al. hep-th/0307122). In the D = 6
  reference runs the late tail is `t^-6` and is **nonlinear** (∝ ε³, shown by
  the amplitude scan, `scripts/render_amplitude_scan.jl`); the linear `t^-10`
  part dominates only before t ≈ 190 at ε = 1e-4. Do not present the `t^-6`
  tail as the linear Price tail. Inspect finite-radius/finite-domain
  reflections and local power index drift.
- See `.agents/skills/black-hole-perturbations/references/`.

## Output/communication requirements

- Include reproducible terminal and REPL commands when providing a workflow.
- Treat simulations and fits as calculations with uncertainties and assumptions.
- Prefer narrow diffs, deterministic input/output schema, and versioned metadata.
- Do not include `.git/`, simulation results, local paths or credential files in
  a GitHub-ready source archive.
