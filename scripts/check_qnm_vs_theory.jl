# Compare MMIEF scalar l=0 ringdown estimates with the fundamental mode of the
# run's dimension (scripts/reference_values.jl): D = 4 Schwarzschild
# M_f ω = 0.110455 - 0.104896 i, D = 6 Tangherlini M_f ω = 0.4447199 - 0.2665494 i.
# These are raw single-mode fits without a tail term; scripts/fit_ringdown.jl
# includes the fitted tail and is the more accurate estimate.
# Run at project root:
#   julia --project=. scripts/check_qnm_vs_theory.jl results/example
# Or in VS Code Julia REPL:
#   include("scripts/check_qnm_vs_theory.jl")
#   qnm_check("results/example")
#
# No GLMakie required. Results are exploratory, not a QNM validation.

using MMIEF
using Printf

# Load interpretation code at top-level to avoid Julia 1.12 world-age issues.
include(joinpath(@__DIR__, "interpret_qnm_results.jl"))
isdefined(@__MODULE__, :ReferenceValues) || include(joinpath(@__DIR__, "reference_values.jl"))
using .ReferenceValues

# Fit windows are shifted between observers by MMIEF.mmief_outgoing_delay, the
# stationary outgoing null delay in observer time on the final
# Schwarzschild–Tangherlini background of dimension D; in D = 4 it is
# ΔT = (J - J_ref) + 4M ln[(J-2M)/(J_ref-2M)] (AGENTS.md). The delay is a
# heuristic window shift, not a QNM fit parameter.

# Fit five windows at each observer, print the fitted M_f ω_R and M_f γ with
# their percentage deviation from the reference mode, write qnm_comparison.csv
# into the run directory, then run the automatic interpretation.
function qnm_check(run_directory::AbstractString="results/example")
    run_dir = abspath(run_directory)
    data = MMIEF.load_run(run_dir)
    p = data.settings
    D = p.dimension
    ref = qnm_reference(D)
    ref === nothing && error("No reference scalar l = 0 QNM for D = $D; see scripts/reference_values.jl.")
    SCALAR_L0_OMEGA_R, SCALAR_L0_GAMMA = ref.omegaM, ref.gammaM
    box = qnm_coarse_box(ref)
    M0 = p.M0
    # Final horizon mass sets the reference frequency scale.
    Mf = data.masses_h[end]
    isfinite(Mf) && Mf > 0 || error("Final horizon mass must be positive and finite")
    T = data.times .- data.shifts  # Asymptotically normalized time in MMIEF gauge.
    issorted(T) || error("Asymptotic times are not monotone")

    @printf("\nMMIEF scalar l=0 fundamental QNM comparison\n")
    @printf("Run: %s\n", run_dir)
    @printf("Initial mass M0=%.9g, final horizon mass Mf=%.9g\n", M0, Mf)
    @printf("Reference (%s): Mf*omega_R=%.6f, Mf*gamma=%.6f\n",
            ref.name, SCALAR_L0_OMEGA_R, SCALAR_L0_GAMMA)
    @printf("Reference physical frequencies: omega_R=%.9f, gamma=%.9f\n",
            SCALAR_L0_OMEGA_R/Mf, SCALAR_L0_GAMMA/Mf)
    @printf("T span [%.3f, %.3f] M0\n", T[1]/M0, T[end]/M0)
    @printf("NOTE: These single-mode fits must be checked for window and resolution stability.\n")

    # These windows are proposed at J=30 M0; shift by outgoing null travel time
    # to compare approximately corresponding waveform phases at other observers.
    baseline_windows = default_qnm_windows(D)
    J_ref = 30*M0
    out_path = joinpath(run_dir, "qnm_comparison.csv")
    open(out_path, "w") do io
        println(io, "J_over_M0,Tlo_over_M0,Thi_over_M0,Mf_omegaR,Mf_gamma,omegaR_error_pct,gamma_error_pct,relative_fit_residual")
        for (j, J) in enumerate(p.observers)
            phi = data.signals[j]
            shift = mmief_outgoing_delay(J, J_ref, Mf, D)
            @printf("\nObserver J/M0 = %g (outgoing delay from J = 30 M0: %.2f M0)\n",
                    J/M0, shift/M0)
            @printf("  %12s %12s %13s %13s %12s %12s %12s\n",
                    "Tlo/M0", "Thi/M0", "Mf*omegaR", "Mf*gamma", "deltaR %", "deltaI %", "fit err")
            for (left, right) in baseline_windows
                tlo = M0*left + shift
                thi = M0*right + shift
                if tlo < T[1] || thi > T[end]
                    @printf("  %12.2f %12.2f  (window outside saved data)\n", tlo/M0, thi/M0)
                    continue
                end
                fit = MMIEF.fit_qnm(T, phi; tlo=tlo, thi=thi, mass=Mf, box=box, refinements=5)
                if fit === nothing
                    @printf("  %12.2f %12.2f  (insufficient data / fit failed)\n",tlo/M0,thi/M0)
                    continue
                end
                dR = 100*(fit.omegaM/SCALAR_L0_OMEGA_R - 1)
                dI = 100*(fit.gammaM/SCALAR_L0_GAMMA - 1)
                @printf("  %12.2f %12.2f %13.6f %13.6f %+12.2f %+12.2f %12.3g\n",
                        tlo/M0, thi/M0, fit.omegaM, fit.gammaM, dR, dI, fit.rel_error)
                @printf(io, "%.8g,%.8g,%.8g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                        J/M0, tlo/M0, thi/M0, fit.omegaM, fit.gammaM, dR, dI, fit.rel_error)
            end
        end
    end
    println("\nSaved comparison table: ",out_path)
    println("Do not identify a QNM from numerical proximity alone; require stability across windows, radii and resolutions.")
    QNMInterpretation.interpret_qnm(run_dir)
    return out_path
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    length(ARGS) <= 1 || error("Usage: julia --project=. scripts/check_qnm_vs_theory.jl [results/example]")
    qnm_check(isempty(ARGS) ? "results/example" : ARGS[1])
end
