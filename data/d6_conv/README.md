# N = 6 (5+1) convergence and stability data

Data behind `d6_convergence_report.pdf` / `d6_convergence_summary.pdf`.
Each run is the paper's reference set-up unless the table says otherwise.

## Common physical and numerical set-up

| quantity | value |
|---|---|
| spacetime dimension | N = 6 |
| background | Tangherlini black hole, horizon r_h = 2 M0 (M0 = length unit) |
| initial data | ingoing Gaussian, phi = eps exp(-((r - r0)/sigma)^2), eps = 1e-4, r0 = 10 M0, sigma = 2 M0, no cutoff |
| observer | fixed grid coordinate r = 30 M0 |
| time stepping | RK4, Courant number C = dt/dr = 0.125 |
| space | 4th-order finite differences |
| dissipation | 6th-order Kreiss–Oliger, sigma_KO = 0.025 |
| outer boundary | r_max = 1060 M0 (boundary signal reaches r = 30 only at t ≈ 1030) |
| final time | t_max = 1000 M0 |
| output cadence | every 0.5 M0 |

## Runs

| file stem | precision | dr | what differs | purpose |
|---|---|---|---|---|
| D6_T1000_obs30_f64_dr0p25 | Float64 | 0.25 | – | convergence (coarsest) |
| D6_T1000_obs30_f64_dr0p125 | Float64 | 0.125 | – | convergence; baseline for the variations |
| D6_T1000_obs30_f64_dr0p0625 | Float64 | 0.0625 | – | convergence |
| D6_T1000_obs30_f64_dr0p03125 | Float64 | 0.03125 | – | convergence (finest) |
| D6_T1000_obs30_f64_dr0p125_ko0 | Float64 | 0.125 | sigma_KO = 0 | dissipation check |
| D6_T1000_obs30_f64_dr0p125_ko0p05 | Float64 | 0.125 | sigma_KO = 0.05 | dissipation check |
| D6_T1000_obs30_f64_dr0p125_rmax560 | Float64 | 0.125 | r_max = 560 | outer-boundary check |
| D6_T2000_obs30_f64_dr0p125 | Float64 | 0.125 | t_max = 2000, r_max = 2040 | long-time stability |
| D6_T1000_obs30_f128_dr0p25 | Float128 | 0.25 | – | tail convergence, precision check |
| D6_T1000_obs30_f128_dr0p125 | Float128 | 0.125 | – | tail convergence; identical bit for bit to the earlier reference run T1000_r0_10_obs30_f128_rmax1060 |
| D6_T1000_obs30_f128_dr0p0625 | Float128 | 0.0625 | – | tail convergence; finest Float128 grid (8 chained jobs, ~41 h) |
| D6_T2000_obs30_f128_dr0p25 | Float128 | 0.25 | t_max = 2000, r_max = 2040 | long-time stability of the tail |

Parameter files: `params/d6_conv/<file stem>.toml` on branch `d6-convergence`.
GitHub Actions run ids: `runs.tsv`.

## File formats

`<stem>.csv`: waveform at the observer, one row per output time.

| column | meaning |
|---|---|
| t | coordinate time t / M0 |
| f | gauge shift f(t) / M0 (J = r + f; horizon mass scale M_h = (2 + f)/2) |
| phi | scalar field varphi(t, r = 30 M0) |

The rows start at the first output after t = 0. Each sample is taken at the first time step
after a multiple of 0.5 M0, so t is offset by about one time step (dt = 0.125 dr) and
the offset differs between resolutions. Interpolate to common times before differencing
runs (the report uses 10-point local Lagrange interpolation; cubic splines are not
accurate enough during the ringdown).

`<stem>_diagnostics.csv`: slice diagnostics, same cadence (row t = 0 included).

| column | meaning |
|---|---|
| t | coordinate time / M0 |
| T_asymptotic | asymptotic observer time |
| f | gauge shift f(t) / M0 |
| M_h | horizon mass scale J_h / 2 |
| hamiltonian_L2 | RMS of the Hamiltonian-constraint residual over interior points (evaluated independently of the constraint solve) |
| scalar_definition_L2 | RMS of the reduction constraint Phi − d(varphi)/dr |
| horizon_error | a J B − 1 at the horizon (0 on the apparent horizon) |
| horizon_preprojection_error | the same before the horizon projection |

## Caveats

- In Float64 the field at r = 30 hits a round-off floor of about 1e-21 (8e-21 at dr = 0.0625)
  from t ≈ 350 on; the Float64 tail beyond that is noise. Use the Float128 files for the tail.
- dr = 0.25 is too coarse for the tail (66% off at t = 300).
- hamiltonian_L2 is a point average, so it also depends on r_max (compare runs with the same r_max).

## Richardson extrapolation (`richardson/`)

`d6_richardson_phi_r30.csv` (made by `d6_richardson.py`): best estimate of varphi(t, r = 30 M0) on t = 10, 10.5, ..., 1000.

| column | meaning |
|---|---|
| t | coordinate time / M0 (common grid) |
| phi_best | t < 150: Richardson extrapolation (p = 4) of Float64 dr = 0.0625, 0.03125; t ≥ 150: Richardson extrapolation (p = 4) of Float128 dr = 0.125, 0.0625 |
| err_estimate | absolute error estimate of phi_best. t < 150: difference between the extrapolations from (0.0625, 0.03125) and (0.125, 0.0625). t ≥ 150: abs(phi_0.0625 − phi_0.125)/7, which covers any order p ≥ 3 (measured effective order 3.6) |
| source | which of the two above |
| phi_f128_dr0p0625, phi_f128_dr0p125 | the Float128 runs, interpolated to t |
| phi_RE_f128 | Float128 extrapolation at all t |
| phi_RE_f64_fine | Float64 extrapolation at all t (unreliable for t > 200: round-off) |

Relative error of phi_best: ≤ 4e-6 for t < 150, ≤ 4e-4 for t = 150–400, 1e-4 at t = 600–800, 5e-5 at t = 800–1000.
The Float128 pair (0.25, 0.125) is not used: dr = 0.25 is outside the asymptotic regime in the tail.
`d6_richardson.json` holds the per-window numbers.
