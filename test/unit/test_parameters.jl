using Test
using MMIEF

@testset "Parameter file" begin
    root = joinpath(@__DIR__, "..", "..")
    # The shipped example is the reference run, i.e. the defaults: Float128,
    # r0 = 10, dr = 0.125, rmax = 1060, T = 1000, J = r = 30.
    p, name, plot = read_parameters(joinpath(root, "params", "example.toml"))
    @test name == "example" && plot == false
    @test p.dimension == 6 && p.precision == "Float128"
    @test p.tmax == 1000.0 && p.observers == [30.0] && p.observers_r == [30.0] && p.dr == 0.125
    @test p.cfl == 0.125 && p.ko_strength == 0.025 && p.pulse_amplitude == 1e-4
    @test p.pulse_r0 == 10.0 && p.pulse_sigma == 2.0 && p.cutoff == false
    @test p.rmax == 1060.0
    @test p.snapshot_dt == 4.0 && p.profile_stride == 9
    # ... and so is the parameter file it was run from.
    ref, _, _ = read_parameters(joinpath(root, "params", "T1000_r0_10_obs30_f128_rmax1060.toml"))
    @test all(getfield(ref, k) == getfield(Config(), k) for k in fieldnames(Config))
    mktempdir() do dir
        file(text) = (path = joinpath(dir, "run_a.toml"); write(path, text); path)
        # Empty file: every value from the defaults (= Config()); name from the file name.
        q, qname, _ = read_parameters(file(""))
        @test qname == "run_a"
        @test all(getfield(q, k) == getfield(Config(), k) for k in fieldnames(Config))
        # rmax = "auto": smallest grid point >= tmax + max(J, r) + 10.
        q, _, _ = read_parameters(file("[grid]\nrmax = \"auto\"\n"))
        @test q.rmax == 2 + 0.125*ceil((1000 + 30 + 10 - 2)/0.125)
        # Lengths are in units of M0.
        q, _, _ = read_parameters(file("[initial_data]\nM0 = 2.0\n[grid]\nrmax = 100\ndr = 0.5\n[time]\ntmax = 10\n[observers]\nJ = 20\n"))
        @test q.M0 == 2.0 && q.rmax == 200.0 && q.dr == 1.0 && q.tmax == 20.0
        @test q.observers == [40.0] && q.observers_r == [60.0] && q.pulse_r0 == 20.0
        # Typos and wrong types are errors, not silently ignored.
        @test_throws ErrorException read_parameters(file("[time]\ntmx = 10\n"))
        @test_throws ErrorException read_parameters(file("[timing]\ntmax = 10\n"))
        @test_throws ErrorException read_parameters(file("[time]\ntmax = \"long\"\n"))
        @test_throws ErrorException read_parameters(file("[observers]\nJ = [30, 30]\n"))
        @test_throws ErrorException read_parameters(file("[grid]\nrmax = 10\n"))   # observers outside
        # Initial K^r_r choice: paper (5.5) by default, or the Fortran code's.
        @test read_parameters(file(""))[1].kr_ansatz == "marsa_choptuik"
        @test read_parameters(file("[initial_data]\nkr_ansatz = \"fortran\"\n"))[1].kr_ansatz == "fortran"
        @test_throws ErrorException read_parameters(file("[initial_data]\nkr_ansatz = \"vaidya\"\n"))
        @test read_parameters(file(""))[1].pulse_profile == "gaussian"
        @test read_parameters(file("[initial_data]\npulse_profile = \"odd\"\n"))[1].pulse_profile == "odd"
        @test_throws ErrorException read_parameters(file("[initial_data]\npulse_profile = \"square\"\n"))
        # Spacetime dimension: 6 (the 5+1 system) by default; [physics] dimension = D.
        @test read_parameters(file(""))[1].dimension == 6
        @test read_parameters(file("[physics]\ndimension = 4\n"))[1].dimension == 4
        @test_throws ErrorException read_parameters(file("[physics]\ndimension = 3\n"))
        @test_throws ErrorException read_parameters(file("[physics]\ndimension = 6.0\n"))
        # Pulse cutoff: off by default.
        @test read_parameters(file(""))[1].cutoff == false
        @test read_parameters(file("[initial_data]\ncutoff = true\n"))[1].cutoff == true
    end
end

@testset "Fixed coordinate-radius observers" begin
    mktempdir() do dir
        path = joinpath(dir, "rcase.toml")
        write(path, "[grid]\ndr = 0.5\nrmax = 70\n[time]\ntmax = 3\n[observers]\nJ = 30\nr = [30, 12.25]\n" *
                    "[numerics]\nprecision = \"Float64\"\n")
        p, _, _ = read_parameters(path)
        @test p.observers == [30.0] && p.observers_r == [30.0, 12.25]
        data = run_evolution(p; verbose=false)
        i30 = findfirst(==(30.0), data.r)                  # r = 30 is a grid point
        @test data.signals_r[1][end] == data.final_state[i30, 5]
        @test any(!iszero, data.signals_r[2])
        out = save_run(data, joinpath(dir, "out"))
        @test isfile(joinpath(out, "phi_r30.csv")) && isfile(joinpath(out, "phi_r12.25.csv"))
        back = load_run(out)
        @test back.signals_r == data.signals_r
        @test back.settings.observers_r == p.observers_r
        # Only r observers: allowed. No observers at all: an error.
        write(path, "[observers]\nJ = []\nr = 30\n")
        @test read_parameters(path)[1].observers == Float64[]
        write(path, "[observers]\nJ = []\nr = []\n")
        @test_throws ErrorException read_parameters(path)
    end
end
