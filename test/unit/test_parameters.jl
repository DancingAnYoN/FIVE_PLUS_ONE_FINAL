using Test
using MMIEF

@testset "Parameter file" begin
    root = joinpath(@__DIR__, "..", "..")
    # The shipped example: T = 600, J = 30, automatic outer boundary.
    p, name, plot = read_parameters(joinpath(root, "params", "example.toml"))
    @test name == "example" && plot == false
    @test p.dimension == 6
    @test p.tmax == 600.0 && p.observers == [30.0] && p.dr == 0.25
    @test p.cfl == 0.125 && p.ko_strength == 0.025 && p.pulse_amplitude == 1e-4
    @test p.rmax == 640.0                        # smallest grid point >= 600 + 30 + 10
    @test p.snapshot_dt == 2.0 && p.profile_stride == 4
    mktempdir() do dir
        file(text) = (path = joinpath(dir, "run_a.toml"); write(path, text); path)
        # Empty file: every value from the defaults; name from the file name.
        q, qname, _ = read_parameters(file(""))
        @test qname == "run_a"
        @test q.rmax == 2 + 0.25*ceil((400 + 50 + 10 - 2)/0.25)
        # Lengths are in units of M0.
        q, _, _ = read_parameters(file("[initial_data]\nM0 = 2.0\n[grid]\nrmax = 100\ndr = 0.5\n[time]\ntmax = 10\n[observers]\nJ = 20\n"))
        @test q.M0 == 2.0 && q.rmax == 200.0 && q.dr == 1.0 && q.tmax == 20.0
        @test q.observers == [40.0] && q.pulse_r0 == 40.0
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
        write(path, "[grid]\ndr = 0.5\nrmax = 70\n[time]\ntmax = 3\n[observers]\nJ = 30\nr = [30, 12.25]\n")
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
        write(path, "[observers]\nJ = []\n")
        @test_throws ErrorException read_parameters(path)
    end
end
