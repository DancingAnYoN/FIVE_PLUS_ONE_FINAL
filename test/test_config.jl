# Config for the tests. The tests use small Float64 grids and were written
# against the solver defaults of that time; Config's own defaults are now the
# Float128 t = 1000 reference run, so the tests pin the old values here and
# override them per call (the rightmost keyword wins).
const TEST_DEFAULTS = (rmax=600.0, dr=0.25, tmax=400.0, pulse_r0=20.0, precision="Float64",
                       observers=[10.0, 30.0, 50.0], observers_r=Float64[],
                       snapshot_dt=2.0, profile_stride=4)
test_config(; kw...) = Config(; TEST_DEFAULTS..., kw...)
