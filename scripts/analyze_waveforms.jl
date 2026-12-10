# Print a quick single-mode ringdown fit for every observer of a saved run
# (fixed areal radii J and fixed grid coordinates r), compared with the scalar
# l = 0 mode of the run's dimension (scripts/reference_values.jl).
#   julia --project=. scripts/analyze_waveforms.jl results/example
# Exploratory only; scripts/check_qnm_vs_theory.jl scans several fit windows
# and scripts/fit_ringdown.jl includes the late-time tail in the fit.
using MMIEF
using Printf
isdefined(@__MODULE__, :ReferenceValues) || include(joinpath(@__DIR__, "reference_values.jl"))
using .ReferenceValues

function analyze_main(args::Vector{String}=ARGS)
    length(args)==1 || error("Usage: analyze_waveforms.jl <run_directory>")
    data=load_run(abspath(args[1]))
    p=data.settings; M0=p.M0; D=p.dimension
    ref=qnm_reference(D)
    # Observer time T = t - f, and the final horizon mass as M_f.
    times=data.times.-data.shifts
    M=data.masses_h[end]
    # Middle window of check_qnm_vs_theory.jl, not delay-shifted between observers.
    tlo,thi=default_qnm_windows(D)[3] .* M0
    println("Exploratory analysis only — validate convergence and fit windows.")
    @printf("D = %d; window T in [%g, %g] M0; reference: %s\n", D, tlo/M0, thi/M0,
            ref === nothing ? "none tabulated" : ref.label)
    series=[[(observer_name(:J,J,M0),data.signals[k]) for (k,J) in enumerate(p.observers)];
            [(observer_name(:r,r,M0),data.signals_r[k]) for (k,r) in enumerate(p.observers_r)]]
    for (name,phi) in series
        @printf("%s; max |phi| = %.5e\n",name,maximum(abs,phi))
        fit = ref === nothing ? nothing :
              fit_qnm(times,phi;tlo=tlo,thi=min(thi,times[end]),mass=M,box=qnm_coarse_box(ref),refinements=5)
        if fit===nothing
            println("    QNM fit unavailable (short run or no reference mode).")
        else
            @printf("    exploratory M omega_R = %.6f (%+.2f %%), M gamma = %.6f (%+.2f %%), residual = %.3e\n",
                    fit.omegaM,100*(fit.omegaM/ref.omegaM-1),fit.gammaM,100*(fit.gammaM/ref.gammaM-1),
                    fit.rel_error)
        end
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    analyze_main(ARGS)
end
