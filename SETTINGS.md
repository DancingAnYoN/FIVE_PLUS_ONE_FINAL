# Simulation settings

Every run is configured by one TOML text file, read by `read_parameters`
([`src/Parameters.jl`](src/Parameters.jl)) into a `Config`
([`src/Types.jl`](src/Types.jl)). [`params/example.toml`](params/example.toml)
is a complete, commented example.

```powershell
julia --project=. scripts/run.jl my_run.toml [--plot]
```

## 1. File format

The file has up to seven tables. Every key is optional: a missing key takes the
default below. An unknown table or key, a wrong type, or a value that fails the
checks of Section 3 stops the run with an error naming the file and the key.

Lengths and times are in units of `M0` and are multiplied by `M0` when read.
With `M0 = 1` (the default) the numbers are used as written.

| Table | Key | Default | Meaning |
|---|---|---|---|
| `[output]` | `name` | file name without `.toml` | output folder `results/<name>/` |
| | `plot` | `false` | render `tail_loglog.png` with the `viz/` environment (also `--plot`) |
| `[physics]` | `dimension` | 6 | spacetime dimension D ≥ 4 (integer, not scaled): 6 = the 5+1 system, 4 = the original 3+1 one |
| `[initial_data]` | `M0` | 1.0 | length unit; the horizon is held at r_h = 2·M0 (in D = 4 the black-hole mass; Tangherlini mass parameter μ0 = (2·M0)^(D-3)) |
| | `pulse_amplitude` | 1e-4 | amplitude ε; 0 gives a vacuum Schwarzschild–Tangherlini run (not scaled by M0) |
| | `pulse_r0` | 20 | pulse centre r0 |
| | `pulse_sigma` | 2 | pulse width σ |
| | `cutoff` | `false` | multiply the Gaussian by the C∞ cutoff below; keep it where the Gaussian is negligible (a warning is printed otherwise) |
| | `cutoff_start`, `cutoff_end` | 6, 9 | with `cutoff = true`: φ ≡ 0 for r ≤ cutoff_start, unmodified for r ≥ cutoff_end |
| | `kr_ansatz` | `"marsa_choptuik"` | initial K^r_r: `"marsa_choptuik"` = Tangherlini K^r_r through the local a (paper Eq. (5.5) in D = 4, without a mass function), `"fortran"` = `set_kr` of fortran_three_plus_one (see EQUATIONS.md) |
| `[grid]` | `dr` | 0.25 | radial spacing |
| | `rmax` | `"auto"` | outer boundary, a number or `"auto"` (Section 2) |
| `[time]` | `tmax` | 400 | final coordinate time t |
| | `cfl` | 0.125 | Courant number Δt/Δr, reduced automatically if a speed exceeds 1 (not scaled) |
| | `output_dt` | 0.5 | cadence of observer samples and diagnostics |
| | `snapshot_dt` | `"auto"` | cadence of radial snapshots, a number or `"auto"` |
| `[observers]` | `J` | [10, 30, 50] | fixed areal radii J_obs, one number or a list; output `phi_J<J>.csv` |
| | `r` | none | fixed grid coordinates r_obs, one number or a list; output `phi_r<r>.csv` |
| `[numerics]` | `ko_strength` | 0.025 | Kreiss–Oliger dissipation strength σ_KO (not scaled) |
| | `profile_stride` | `"auto"` | snapshots keep every n-th grid point, an integer or `"auto"` |
| | `precision` | `"Float64"` | float type of the evolution: `"Float64"` or `"Float128"` (IEEE quad via Quadmath.jl, ~10⁻³⁴ round-off, roughly 50–100× slower). Output files are always written in Float64. |

The initial pulse is

    φ(r) = ε χ(r) exp[−(r − r0)²/σ²],

where χ = 1 by default; with `cutoff = true`, χ is a C^∞ cutoff rising from 0
at `cutoff_start` to 1 at `cutoff_end`,
and Π is set for a purely ingoing wave. The metric of the initial slice is
then solved from the constraints ([`src/InitialData.jl`](src/InitialData.jl)).
The profile shape is coded in `ScalarField.gaussian`
([`src/ScalarField.jl`](src/ScalarField.jl)); a different shape, such as the
paper's φ = A r exp[−(r − c)^d/σ^d], needs a change there.

## 2. Automatic values

- `rmax = "auto"`: the smallest grid point r_max ≥ max(t_max + max(J, r) + 10, 70),
  in units of M0. Then no outer-boundary signal reaches any observer before
  t_max (see `warn_outer_boundary` in [`src/Parameters.jl`](src/Parameters.jl)).
- `snapshot_dt = "auto"`: max(2, ceil(t_max/300)), so at most about 300 snapshots.
- `profile_stride = "auto"`: max(4, ceil(N/1000)) for N grid points, so about
  1000 points per snapshot.

`config.toml` in the output folder records the values actually used.

## 3. Limits checked before a run

`Grid.check_config` ([`src/Grid.jl`](src/Grid.jl)) stops with an error unless:

- `M0 > 0`, `dr > 0` and `rmax > 2·M0 + 12·dr`;
- `(rmax − 2·M0)/dr` is an integer (to within 1e-8);
- `0 < cfl ≤ 0.5`;
- `tmax`, `output_dt`, `snapshot_dt` are positive;
- `pulse_sigma > 0` and `pulse_amplitude ≥ 0`;
- `2·M0 < pulse_r0`, and with `cutoff = true` also `2·M0 < cutoff_start < cutoff_end < pulse_r0`;
- every observer satisfies `2·M0 < J_obs < rmax` and `2·M0 ≤ r_obs ≤ rmax`;
- `0 ≤ ko_strength ≤ 0.15`;
- `profile_stride ≥ 1`.

`read_parameters` also requires distinct observer radii. `scripts/run.jl`
warns when `tmax > rmax − J_obs`: from then on φ(t, J_obs) is causally
connected to the outer boundary and may contain reflections.

## 4. From Julia, without a file

```julia
using MMIEF
p = Config(dr=0.125, rmax=1050.0, tmax=1000.0, observers=[30.0],
           pulse_r0=50.0, pulse_sigma=4.0, pulse_amplitude=1e-4)
data = run_evolution(p)
save_run(data, "results/my_run")
```

`Config` takes absolute values (not units of M0) and has no `"auto"`; fields
not passed keep the defaults of Section 1 (`rmax` 600, `snapshot_dt` 2,
`profile_stride` 4).

## 5. Practical notes

- **Cost:** halving `dr` doubles the grid and the number of steps, so the cost
  grows about 4×. The example (t_max = 600, dr = 0.25, 2561 points) takes
  under 30 s on one core, including compilation.
- **Sampling:** with `cfl = 0.125` and `dr = 2^-k` every sample falls exactly
  on a multiple of `output_dt`.
- **Dissipation:** KO is a numerical stabilizer; check that results do not
  depend on `ko_strength` under refinement.
- **Observers:** `J` are fixed *areal* radii; their grid location
  r = J − f(t) moves inward as the hole grows. `r` are fixed grid
  coordinates, whose areal radius J = r + f(t) grows with the hole; a value on
  the grid (r = 2 + k·dr) is sampled exactly, others by cubic interpolation.
  Every file holds coordinate time t; `observers.csv` and `diagnostics.csv`
  also give T = t − f(t).
