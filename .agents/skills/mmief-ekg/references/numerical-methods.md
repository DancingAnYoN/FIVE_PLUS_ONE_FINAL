# MMIEF numerical implementation and commands

## The numerical state

Store `u[i,:]=(a,B,Phi,Pi,varphi)` at fixed uniform grid points
`r_i=r_h+i Delta r`; evolve scalar gauge variable `f(t)` separately.
At each RHS evaluation compute `J=r+f`, `fdot` from horizon flux,
`A` via radial momentum, `beta/alpha` via gauge, and scalar flux arrays.

Spatial derivative (fourth-order interior):

$$ (D_r u)_i=\frac{u_{i-2}-8u_{i-1}+8u_{i+1}-u_{i+2}}
{12\Delta r}. $$

Classical RK4 for state `Y=(u,f)`:

$$k_1=F(Y_n),\ \ k_2=F(Y_n+\Delta t k_1/2),\ \ 
 k_3=F(Y_n+\Delta t k_2/2),\ \ k_4=F(Y_n+\Delta t k_3),$$

$$Y_{n+1}=Y_n+\frac{\Delta t}{6}(k_1+2k_2+2k_3+k_4).$$

Here the stage constraint solve (which includes the outer scalar boundary
condition) is an explicit callback; the generic RK4 integrator should remain
physics-agnostic.
The physical step uses Courant factor `C=Delta t/Delta r` and reduces time
step if the observed characteristic-speed bound requires it.

`a` is never evolved: at every RK4 stage the mass-constraint solve integrates
`m'` radially from `m(r_h)=J_h/2`, then reconstructs `a`; the RHS of column
`a` is zero. Only `B`, `Phi`, `Pi`, `varphi` and `f` are evolved. Vacuum well
balancing subtracts the precomputed discrete Schwarzschild `B` RHS.
An optional KO6 term damps high-frequency grid modes.

## Run parameters

Every run is described by a TOML parameter file (`params/example.toml`
documents every key; format in `SETTINGS.md`). There are no size presets.
`rmax = "auto"` places the outer boundary at `rmax >= tmax + max(J) + 10`
(no boundary signal reaches an observer before `tmax`); `scripts/run.jl`
warns when `tmax > rmax - J_obs`. Results go to `results/<name>/` with a copy
of the parameter file as `parameters.toml`. Lengths and times in the file are
in units of M0.

## Commands (shell, project root)

```powershell
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. scripts/run.jl params/example.toml
julia --project=. scripts/check_qnm_vs_theory.jl results/example
```

One-time visualization setup from Julia REPL in project root:

```julia
using Pkg
Pkg.activate("viz")
Pkg.develop(path=abspath("."))
Pkg.instantiate()
```

Graphics and movie (shell):

```powershell
julia --project=viz scripts/render_dashboard.jl results/example
julia --project=viz scripts/render_movie.jl results/example
julia --project=viz scripts/render_observer_history.jl results/example
julia --project=viz scripts/render_qnm_visualization.jl results/example
julia --project=viz scripts/render_tail.jl results/example
```

Reference values and default windows per dimension (D = 4, 6) are in
`scripts/reference_values.jl`; every analysis script and viz module uses them,
plots against coordinate time t and treats both J and r observers.

`render_tail.jl` (also run by `scripts/run.jl --plot`) writes
`tail_loglog.png`: log–log |φ| vs t with the reference slopes of the dimension
(D = 6: t⁻¹⁰ linear, t⁻⁶ nonlinear ∝ ε³; D = 4: t⁻³), and p(t) from
`local_loglog_slope` (direct local fit, only where φ keeps one sign). Do not
use the peak-envelope `local_power_index` for monotone tails without
correcting its ≈ T/(T−h) upward bias.

`scripts/fit_tail.jl <run> [--tmin 300]` fits `A t^-γ exp(b1/t + b2/t²)`
(`MMIEF.fit_tail_model`, linear least squares in ln|φ|) on
`[tmin, min(t_end, rmax − J)]` (default tmin 300 in D = 6, 150 otherwise),
with lower-order models and a window-start scan, and in D = 6 also
`W1 t⁻⁶ e^(C1/t+C2/t²) + W2 t⁻¹⁰ e^(D1/t+D2/t²)` (`MMIEF.fit_two_tails`);
quote γ with its window spread, and check resolution separately.

`scripts/fit_ringdown.jl <run> [--t1 75] [--t2 125]` (D = 4 default: 90, 160) fits one damped sinusoid
plus κ × (that tail fit extrapolated back) by variable projection
(`MMIEF.fit_qnm_tail`) over a 3 × 3 window scan, also with the tail subtracted
and with no tail term; `render_ringdown.jl` draws `ringdown_<obs>.png`. In D = 4
without a tail term the J = 30 fundamental is off by 30–120 %; with it, within ≈ 3 %.
Window shifts between observers use `MMIEF.mmief_outgoing_delay` (4M in D = 4).

`render_amplitude_scan.jl <run> <run> ...` splits runs that differ only in ε
into φ/ε = a1 + a3 ε² [+ a5 ε⁴] per time (linear and cubic parts).

`results/example/` must exist **before** analysis/visualization;
GitHub source archives omit generated simulation data.

REPL commands (if needed):

```julia
using Pkg
Pkg.activate(".")
using MMIEF
include("scripts/run.jl")
run_file("params/example.toml")

Pkg.activate("viz")
include("scripts/render_movie.jl")
movie_main(["results/example"])
```

Use a fresh REPL if old global function definitions conflict.

## Output and reproducibility

- `config.toml`, `metadata.toml`: parameters, units, coordinate conventions.
- `diagnostics.csv`: time, horizon and outer mass, constraint residuals.
- `observers.csv`: long-format `t,T_asymptotic,J_obs,phi`.
- `phi_J<J>.csv`: per observer, `t,phi` (copy of the observers.csv samples).
- `snapshots.csv`: `t,f,r,J,Jphi`.
- `final_state.csv`: final `u` (not a restart checkpoint).

For fixed areal radius `J_obs` use `r_obs=J_obs-f(t)` and interpolate;
never sample at a stationary `r=J_obs`. Report both `M0` and final `Mf`.

## Pitfalls from prior runs

- Julia parses `2f2` as a possible Float32 literal, not `2*f2`.
- An imported package `using MMIEF` does not define script-local `main`.
  `include("scripts/run.jl")` is needed before `run_file(...)`.
- The QNM script defines `qnm_check` only after `include`ing it.
- The dashboard script entry is `render_main`, not `dashboard_main`.
- `get_num_col(::Dict{String,...},...)` does not accept
  `Dict{SubString{String},...}`. Normalize headers to `String`.
- GLMakie belongs under `viz`, not the solver environment.
- User-level simulations can fail if the moving observer leaves the grid;
  do not silently clamp its coordinate to the nearest grid point.
