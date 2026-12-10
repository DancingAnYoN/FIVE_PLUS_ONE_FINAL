# Regenerates the stored reference output used by test_reference_output.jl.
# Run ONLY after a deliberate change of the numerics, and say so in the commit:
#   julia --project=. test/regression/make_reference.jl
# The files were first written by the constraint-solved solver of commit
# 24b98e9 (before the simplification); the simplified solver reproduces them
# bit for bit.
using MMIEF, Printf

# dimension = 4: the oracle is the 3+1 solver of the tails_three_plus_one
# reconstruction branch; the D-dimensional code must reproduce it in D = 4.
const REFERENCE_CONFIG = (dimension=4, cutoff=true, rmax=80.0, dr=0.5, cfl=0.15, tmax=80.0, ko_strength=0.025,
                          pulse_amplitude=1e-4, pulse_r0=20.0, output_dt=0.5, snapshot_dt=1.0,
                          profile_stride=2, observers=[10.0, 30.0, 50.0], observers_r=Float64[],
                          precision="Float64")

function write_reference(data, dir)
    open(joinpath(dir, "series.csv"), "w") do io
        println(io, "t,f,M_outer,phi_J10,phi_J30,phi_J50")
        for i in eachindex(data.times)
            # Column 3 held the outer Misner–Sharp mass of the old solver; the
            # current solver has no mass function, so it is written as NaN.
            row = (data.times[i], data.shifts[i], NaN,
                   (s[i] for s in data.signals)...)
            println(io, join((@sprintf("%.17g", x) for x in row), ","))
        end
    end
    open(joinpath(dir, "final_state.csv"), "w") do io
        println(io, "r,a,B,Phi,Pi,phi")
        for i in eachindex(data.r)
            row = (data.r[i], data.final_state[i, :]...)
            println(io, join((@sprintf("%.17g", x) for x in row), ","))
        end
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    data = run_evolution(MMIEF.Config(; REFERENCE_CONFIG...); verbose=false)
    dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "reference")
    write_reference(data, dir)
    println("Wrote ", dir)
end
