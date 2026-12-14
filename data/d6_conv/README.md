# N = 6 convergence / stability run data

Extracted from the GitHub Actions job logs (SAMPLE lines and the printed diagnostics.csv)
of the runs listed in runs.tsv (parameter files in params/d6_conv/).

- `<name>.csv`: t, f, phi with phi = varphi(t, r = 30 M0) (fixed grid coordinate).
  Sample times are the first step after each multiple of 0.5 M0, so they differ
  between resolutions by about one time step; interpolate before differencing.
- `<name>_diagnostics.csv`: t, T_asymptotic, f, M_h, hamiltonian_L2,
  scalar_definition_L2, horizon_error, horizon_preprojection_error.
