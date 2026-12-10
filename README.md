# MMIEF — Julia Einstein–Klein–Gordon solver in 5+1 dimensions

Spherically symmetric, massless Einstein–Klein–Gordon evolution of a scalar
pulse falling onto a Schwarzschild–Tangherlini black hole in **D = 6 (5+1)
spacetime dimensions**, in minimally modified ingoing Eddington–Finkelstein
(MMIEF) coordinates after Marsa & Choptuik,
[Phys. Rev. D 54, 4929 (1996)](https://arxiv.org/abs/gr-qc/9607034), with the
5+1 equations of P. Rykała's notes *Wonders of Self-Gravitating Scalar Fields*
(Sec. 5.3). The code is written for any D ≥ 4 (`[physics] dimension`, default
6); D = 4 reproduces the 3+1 solver of `tails_three_plus_one` (branch
`reconstruction`), whose stored output is the regression oracle.
Method of lines with fourth-order finite differences and RK4: `B`, `Φ`, `Π`,
`φ` and the horizon shift `f` are evolved, while `a` (Hamiltonian constraint),
`A` (momentum constraint) and `ḟ` (horizon locking) are solved at every RK4
stage. Equations: [EQUATIONS.md](EQUATIONS.md). This is a research prototype,
not a convergence-validated solver: see [VALIDATION.md](VALIDATION.md).

## 1. Run a simulation

Every run is described by one TOML text file: the black hole, the initial
scalar pulse, the grid, the run length, the observers and the numerics.
[`params/example.toml`](params/example.toml) lists every key with its
default; copy it, edit it, and run it:

```powershell
julia --project=. -e "using Pkg; Pkg.instantiate()"     # once
julia --project=. scripts/run.jl params/example.toml
julia --project=. scripts/run.jl my_run.toml --plot     # also render tail_loglog.png
```

REPL: `include("scripts/run.jl"); run_file("params/example.toml")`.
In Julia code: `p, name, plot = read_parameters("my_run.toml"); data = run_evolution(p)`.

The defaults are the reference 5+1 run: Float128, pulse at `r0 = 10 M0`,
`dr = 0.125`, `rmax = 1060 M0`, `t = 1000 M0`, observers at `J = r = 30 M0`
(about 11 h on a GitHub runner, see `.github/workflows/run_long.yml`). A minimal
file only lists what differs from them, for example a quick Float64 run to
`t = 400 M0` with observers at `J = 10, 30, 50 M0`:

```toml
[output]
name = "T400_J10-30-50"

[grid]
dr = 0.25
rmax = "auto"

[time]
tmax = 400.0

[observers]
J = [10.0, 30.0, 50.0]

[numerics]
precision = "Float64"
```

With `rmax = "auto"` the outer boundary is placed at
`r_max >= t_max + max(J, r) + 10`, so no outer-boundary signal can reach an
observer during the run. The key reference is [SETTINGS.md](SETTINGS.md).

Results go to `results/<name>/` (default name: the file name without
`.toml`); rerunning the same name overwrites the run files there.

## 2. Output files

| File | Content |
|---|---|
| `parameters.toml` | copy of the parameter file |
| `config.toml` | every resolved parameter (after `"auto"` and units of M0) |
| `metadata.toml` | schema version, coordinate and unit conventions |
| `phi_J<J>.csv` | `(t, phi)` at one fixed areal radius J, every `output_dt` |
| `phi_r<r>.csv` | `(t, phi)` at one fixed grid coordinate r, every `output_dt` |
| `observers.csv` | `(t, T_asymptotic, J_obs, phi)` for all fixed-J observers |
| `diagnostics.csv` | `f`, horizon mass, outer mass, constraint norms |
| `snapshots.csv` | `(t, f, r, J, Jphi)` radial profiles for movies |
| `final_state.csv` | the five state columns `a, B, Phi, Pi, phi` at `t_max` |

`MMIEF.load_run("results/example")` reads a run back from any Julia process.
Observer time is `T = t - f`. There is no restart format: `final_state.csv`
alone cannot resume a run.

## 3. Fit the tail and the ringdown

Fit `phi = A t^-gamma exp(B/t + C/t^2)` to the late part of a finished run
(writes `tail_fit.csv`, `tail_fit_J<J>.csv`):

```powershell
julia --project=. scripts/fit_tail.jl results/example --tmin 250
```

Fit the fundamental `l = 0` ringdown together with that tail (default window
`[90, 160]` at `J = 30`, shifted to other observers by the MMIEF delay;
writes `ringdown_fit.csv`, `ringdown_fit_J<J>.csv`, `ringdown_J<J>.png`):

```powershell
julia --project=. scripts/fit_ringdown.jl results/example [--t1 90] [--t2 160] [--no-plot]
```

Other analysis scripts: `analyze_waveforms.jl`, `check_qnm_vs_theory.jl`,
`interpret_qnm_results.jl` (all take a run directory).

## 4. Plots (separate GLMakie environment)

GLMakie lives in `viz/` so the solver never loads it. Set it up once:

```powershell
julia --project=viz -e "using Pkg; Pkg.develop(path=abspath(\".\")); Pkg.instantiate()"
```

Then, on any saved run:

```powershell
julia --project=viz scripts/render_tail.jl results/example        # tail_loglog.png
julia --project=viz scripts/render_ringdown.jl results/example    # ringdown_J<J>.png
julia --project=viz scripts/render_dashboard.jl results/example   # dashboard.png (--movie: mp4)
julia --project=viz scripts/render_movie.jl results/example       # scalar_pulse_absorption.mp4
julia --project=viz scripts/render_constrained.jl results/example # constrained_history.png
julia --project=viz scripts/render_observer_history.jl results/example
julia --project=viz scripts/render_qnm_visualization.jl results/example
```

These read the saved files; they never rerun the simulation.

### Everything in one go (PowerShell)

`scripts/run_all.ps1` runs the whole pipeline for one parameter file:
environment setup, the simulation, the tail and ringdown fits, the QNM
comparison and every plot and movie above. The ringdown/QNM steps are D = 4
only and are skipped for other dimensions; a failed plot does not stop the
remaining ones.

```powershell
.\scripts\run_all.ps1                                          # params/example.toml
.\scripts\run_all.ps1 -ParamFile params\my_run.toml -TailTMin 250 -NoMovie
.\scripts\run_all.ps1 -ParamFile params\my_run.toml -SkipSetup -SkipRun   # re-analyse a saved run
```

Other switches: `-RingdownT1`, `-RingdownT2`, `-SkipViz`, `-Julia <path>`;
`Get-Help .\scripts\run_all.ps1 -Detailed` lists them all. If script
execution is blocked, run `powershell -ExecutionPolicy Bypass -File scripts\run_all.ps1`.

## 5. Tests

```powershell
julia --project=. -e "using Pkg; Pkg.test()"     # about 20 s
julia --project=viz test/visual_smoke.jl         # optional, needs OpenGL
```

`test/unit`, `test/integration` and `test/regression` hold the tests.
`test/regression/test_reference_output.jl` compares a short run, in which the
pulse reaches the horizon, all observers and the outer boundary, with stored
output in `test/regression/reference/`. Regenerate that output with
`test/regression/make_reference.jl` only after a deliberate change of the
numerics, and say so in the commit. CI runs the tests on Julia 1.12 (Linux and
Windows) plus `scripts/run.jl test/ci_run.toml`.

## 6. Source layout

Each file in `src/` is one module, included once by `src/MMIEF.jl`, in this order:

| File | Role |
|---|---|
| `Types.jl` | `Config` (all run parameters and defaults), state column indices |
| `Grid.jl` | fixed radial grid `r_i = 2M0 + (i-1) dr`, parameter checks |
| `FiniteDifferences.jl` | fourth-order `d/dr`, sixth-derivative Kreiss–Oliger filter |
| `Geometry.jl` | gauge (`α`, `β`), Schwarzschild data, horizon locking `ḟ` |
| `ScalarField.jl` | initial pulse profile, Klein–Gordon right-hand side |
| `EinsteinEquations.jl` | evolution equation for `B` |
| `Constraints.jl` | `a` from the Hamiltonian constraint (radial ODE), `A` from the momentum constraint |
| `InitialData.jl` | constraint-satisfying initial slice (one coupled radial RK4 sweep) |
| `BoundaryConditions.jl` | approximate outgoing conditions at `r_max` |
| `Integrators.jl` | generic RK4 with a projection hook, CFL time step |
| `Observers.jl` | `φ` at fixed areal radius `J_obs` (moving grid point `J_obs - f`) |
| `Diagnostics.jl` | masses and constraint residuals |
| `DataOutput.jl` | `RunData`, versioned CSV/TOML output, `load_run` |
| `Parameters.jl` | reading the TOML parameter file |
| `Evolution.jl` | right-hand side, constraint solve per stage, `run_evolution` |
| `Analysis.jl` | exploratory QNM and tail fits |

Rules for changes: never `using GLMakie` in `src/`; include modules once at
load time (no `include` inside a running function); write `2*f2`, never
`2f2`, which Julia reads as the Float32 literal 200; add or adjust a test with
every change and run `Pkg.test()`.
