# Simulation settings

Every run of the MMIEF solver is configured by one struct, `Config`, defined in
[`src/Types.jl`](src/Types.jl). This page lists its fields, the limits checked
before a run, and the four ways to set them, from quickest to most flexible.

All lengths and times are in units of M0 (G = c = 1; every preset uses M0 = 1).

## 1. Command-line options (no code edits)

Three scripts accept options on top of a size preset:

```bash
# constraint-solved solver (recommended)
julia --project=. scripts/run_constrained.jl --standard --J 30 --tmax 600 --plot
# baseline solver
julia --project=. scripts/run_simulation.jl  --standard --J 30 --tmax 600
# one-command run for a chosen (T, J), with automatic outer boundary
julia --project=. scripts/run_TJ.jl 600 30 --dr 0.05
```

| Option | Scripts | Effect |
|---|---|---|
| `--smoke`, `--quick`, `--standard`, `--long` | `run_constrained.jl`, `run_simulation.jl` | size preset (Section 2); default `--quick` |
| `--vacuum` | `run_constrained.jl`, `run_simulation.jl` | pulse amplitude 0 (static Schwarzschild check) |
| `--J 30` or `--J 10,30,50` | `run_constrained.jl`, `run_simulation.jl`; positional in `run_TJ.jl` | observer areal radii J_obs |
| `--tmax T` | `run_constrained.jl`, `run_simulation.jl`; positional in `run_TJ.jl` | final time |
| `--dr DR` | `run_TJ.jl` only | radial spacing (default 0.25) |
| `--plot` / `--no-plot` | `--plot` in the preset scripts; `--no-plot` in `run_TJ.jl` | render `tail_loglog.png` with the `viz/` environment |

`run_TJ.jl` uses the `--standard` constraint-solved settings with `cfl = 0.125`
and places the outer boundary at the smallest grid-aligned
r_max ≥ max(T + J + 10, 70), so no outer-boundary signal reaches the observer
during the run.

Results go to `results/<preset>[_vacuum]` or, with `--J`/`--tmax`,
`results/<preset>[_vacuum]_T<T>_J<J>` (`run_TJ.jl`: `results/T<T>_J<J>[_dr<DR>]_run`).

## 2. Size presets

To change a preset, edit the function that defines it:

- constraint-solved solver: `constrained_config` in
  [`scripts/run_constrained.jl`](scripts/run_constrained.jl);
- baseline solver: `configuration` in
  [`scripts/run_simulation.jl`](scripts/run_simulation.jl).

| Preset | rmax | dr | tmax | cfl (constrained / baseline) | ko_strength (constrained / baseline) |
|---|---|---|---|---|---|
| `--smoke` | 70 | 0.5 | 2 | 0.15 / 0.2 | 0.025 / 0.045 |
| `--quick` | 180 (constrained), 160 (baseline) | 0.5 | 75 (constrained), 65 (baseline) | 0.15 / 0.2 | 0.025 / 0.045 |
| `--standard` | 700 | 0.25 | 350 | 0.15 / 0.2 | 0.025 / 0.045 |
| `--long` | 1700 | 0.25 | 800 | 0.15 / 0.2 | 0.025 / 0.045 |

All presets use pulse amplitude 1e-4 (0 with `--vacuum`); the other fields keep
their defaults (Section 4).

## 3. Any parameter, from Julia

```julia
using MMIEF
p = Config(dr=0.05, rmax=600.0, tmax=1000.0, cfl=0.25,
           pulse_r0=50.0, pulse_sigma=4.0, pulse_amplitude=1e-4,
           ko_strength=0.06, observers=[30.0])
data = run_constraint_solved(p)      # or run_evolution(p) for the baseline solver
save_run(data, "results/my_run")
```

Fields not passed keep their defaults.

## 4. Fields and defaults (`src/Types.jl`)

| Field | Default | Meaning |
|---|---|---|
| `M0` | 1.0 | initial black-hole mass; horizon held at r_h = 2·M0 |
| `rmax` | 600.0 | outer boundary in the grid coordinate r |
| `dr` | 0.25 | radial spacing |
| `cfl` | 0.25 | Courant number Δt/Δr (reduced automatically if a speed exceeds 1) |
| `tmax` | 400.0 | final coordinate time t |
| `pulse_r0` | 20.0 | pulse centre r0 |
| `pulse_sigma` | 2.0 | pulse width σ in exp[−(r − r0)²/σ²] |
| `pulse_amplitude` | 1e-4 | amplitude ε; 0 gives a vacuum run |
| `cutoff_start`, `cutoff_end` | 6.0, 9.0 | φ ≡ 0 for r ≤ cutoff_start, unmodified for r ≥ cutoff_end |
| `ko_strength` | 0.06 | Kreiss–Oliger dissipation strength σ_KO |
| `output_dt` | 0.5 | cadence of diagnostics and observer samples |
| `snapshot_dt` | 2.0 | cadence of radial profile snapshots |
| `profile_stride` | 4 | snapshots keep every n-th grid point |
| `observers` | [10, 30, 50] | fixed areal radii J_obs (absolute values) |
| `check_mass_budget` | true | stop if the horizon mass exceeds the initial outer mass by too much |
| `mass_budget_fraction` | 0.01 | tolerance of that check, as a fraction of M0 |

The initial pulse is φ = ε χ(r) exp[−(r − r0)²/σ²], with χ a C^∞ cutoff rising
from 0 at `cutoff_start` to 1 at `cutoff_end`; Π is set for a purely ingoing
wave. The profile is hard-coded in `ScalarField.gaussian`
([`src/ScalarField.jl`](src/ScalarField.jl)) and the initial slice in
[`src/InitialData.jl`](src/InitialData.jl); other pulse shapes (e.g. the
paper's φ = A r exp[−(r − c)^d/σ^d]) require editing those functions.

## 5. Limits checked before a run

`Grid.check_config` ([`src/Grid.jl`](src/Grid.jl)) stops with an error unless:

- `M0 > 0`, `dr > 0` and `rmax > 2·M0 + 12·dr`;
- `(rmax − 2·M0)/dr` is an integer (to within 1e-8);
- `0 < cfl ≤ 0.5`;
- `tmax`, `output_dt`, `snapshot_dt` are positive;
- `pulse_sigma > 0` and `pulse_amplitude ≥ 0`;
- `2·M0 < cutoff_start < cutoff_end < pulse_r0`;
- every observer satisfies `2·M0 < J_obs < rmax`;
- `0 ≤ ko_strength ≤ 0.15`;
- `profile_stride ≥ 1` and `mass_budget_fraction ≥ 0`.

The run scripts also warn when `tmax > rmax − J_obs`: from then on φ(t, J_obs)
is causally connected to the outer boundary and may contain reflections.

## 6. Practical notes

- **Resolution:** halving `dr` doubles the grid and the number of steps, so the
  cost grows about 4×. `run_TJ.jl` prints an estimate (about 2 µs per grid
  point and step).
- **Outer boundary:** for clean late-time tails, keep `rmax ≥ tmax + J_obs`.
- **Dissipation:** the constrained presets use `ko_strength = 0.025` and the
  baseline presets 0.045 (the `Config` default is 0.06). KO is a numerical
  stabilizer; check that results do not depend on it under refinement.
- **Observers:** `observers` are fixed *areal* radii J; their grid location
  r = J − f(t) moves inward as the hole grows. Output also includes
  T = t − f(t).
