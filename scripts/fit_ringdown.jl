# Fundamental scalar l = 0 ringdown fit with the late-time tail included:
#     phi(T) = e^{-Γτ}(a cos ωτ + b sin ωτ) + κ tail(t),    τ = T - T1,
# where tail(t) is the run's tail fit extrapolated back into the ringdown
# (from scripts/fit_tail.jl; made here if missing): the two-tail fit
# W1 t^-6 e^(…) + W2 t^-10 e^(…) in D = 6, else A t^-γ exp(B/t + C/t²).
# a, b, κ, ω, Γ are fitted (MMIEF.fit_qnm_tail). Every window is also fitted
# with the tail subtracted (κ = 1 fixed) and with no tail term. Results are
# compared with the scalar l = 0 fundamental mode of the dimension
# (scripts/reference_values.jl): D = 4 Schwarzschild M ω = 0.110455 - 0.104896 i,
# D = 6 Tangherlini M ω = 0.4447199 - 0.2665494 i (exp(-iωT)), using the final
# horizon mass M_f = J_h/2 and observer time T = t - f.
#
# Windows are given at J = 30 M0 (default [75, 125] in D = 6, [90, 160] in
# D = 4), scanned over T1 ± 5 and T2 - 3L/7, T2 + 4L/7 (L = T2 - T1), and shifted
# to other observers by the MMIEF outgoing delay of the dimension; windows
# beyond t = rmax - radius (outer-boundary influence) are skipped. Both kinds
# of observers are fitted: fixed areal radius J and fixed grid coordinate r.
#   julia --project=. scripts/fit_ringdown.jl results/example [--t1 75] [--t2 125] [--no-plot]
# REPL: include("scripts/fit_ringdown.jl"); fit_ringdown("results/example")
# Writes into the run directory:
#   ringdown_fit.csv          every window and method (frequencies, errors, κ, residual)
#   ringdown_fit_<obs>.csv    T, t, phi, mode, tail, model, residual for the reference window
#   ringdown_<obs>.png        via scripts/render_ringdown.jl (viz environment), unless --no-plot
# Exploratory: judge the mode by its stability over windows, observers and
# resolutions, not by one fit.
using MMIEF
using Printf
include(joinpath(@__DIR__, "fit_tail.jl"))     # fit_tail, tail fits and models, ReferenceValues
include(joinpath(@__DIR__, "render_in_viz.jl"))

const RINGDOWN_JREF = 30.0                  # windows are specified at this radius (in M0)
const RINGDOWN_METHODS = ("joint", "subtracted", "no_tail")

"""
    fit_ringdown(run_dir; t1=default, t2=default, plot=true) -> path of ringdown_fit.csv

Fit the fundamental ringdown at every observer of `run_dir` with the tail fit
included, scan the windows and write the result files (see the file header).
"""
function fit_ringdown(run_dir::AbstractString; t1::Union{Nothing,Real}=nothing,
                      t2::Union{Nothing,Real}=nothing, plot::Bool=true)
    run_dir = abspath(run_dir)
    d = MMIEF.load_run(run_dir)
    p = d.settings; M0 = p.M0; D = p.dimension
    ref = qnm_reference(D)
    ref === nothing && error("No reference scalar l = 0 QNM for D = $D (tabulated: " *
                             "$(join(sort(collect(keys(ReferenceValues.QNM_L0))), ", "))); see scripts/reference_values.jl.")
    w1, w2 = default_ringdown_window(D)
    t1 = Float64(something(t1, w1)); t2 = Float64(something(t2, w2))
    t2 > t1 + 20 || error("The reference window [t1, t2] must be longer than 20 M0")
    L = t2 - t1
    scan2 = (t2 - round(3L/7), t2, t2 + round(4L/7))
    box = qnm_search_box(ref)
    fits = read_tail_fits(run_dir)
    if isempty(fits)
        println("tail_fit.csv not found: fitting the tail first.")
        fit_tail(run_dir)
        fits = read_tail_fits(run_dir)
    end
    fits_two = read_two_tail_fits(run_dir)
    t = d.times; T = d.times .- d.shifts; Mf = d.masses_h[end]
    @printf("Ringdown + tail fit   run: %s   D = %d   M_f = %.8f M0\n", basename(run_dir), D, Mf/M0)
    @printf("Reference: %s\n", ref.label)
    rows = String[]
    observers = [[(:J, J, d.signals[k], J) for (k, J) in enumerate(p.observers)];
                 [(:r, r, d.signals_r[k], r + d.shifts[end]) for (k, r) in enumerate(p.observers_r)]]
    for (kind, radius, y, Jarea) in observers
        label = observer_label(kind, radius)
        name = observer_name(kind, radius, M0)
        # A two-tail fit to a short or noisy window can blow up when extrapolated
        # back to the ringdown; use it only if it stays below the signal there.
        ring = findall(x -> M0*(t1 - 5) <= x <= M0*scan2[end], t)
        two_tails_ok = haskey(fits_two, label) &&
            all(i -> abs(two_tail_model(fits_two[label], t[i])) <= maximum(abs, view(y, ring)), ring)
        template, tname = if two_tails_ok
            f2 = fits_two[label]
            (two_tail_model.(Ref(f2), t),
             @sprintf("two tails t^-%g + t^-%g from t = %g", f2.p1, f2.p2, f2.tmin))
        elseif haskey(fits, label)
            fp = fits[label]
            (tail_model.(Ref(fp), t), @sprintf("A t^-γ e^(B/t+C/t²) from t = %g (γ = %.4f)", fp.tmin, fp.gamma))
        else
            @printf("\n%s: no tail fit in tail_fit.csv, skipped (run fit_tail.jl)\n", name)
            continue
        end
        # Tail fits are made in coordinate t; T = t - f differs by f ≪ 1 M0.
        shift = mmief_outgoing_delay(Jarea, RINGDOWN_JREF*M0, Mf, D)
        Tlim = T[max(searchsortedlast(t, p.rmax - radius), 1)]   # boundary-free samples
        @printf("\n%s: windows shifted by %+.2f M0 from J = %g; tail: %s\n",
                name, shift/M0, RINGDOWN_JREF, tname)
        @printf("  %-14s %11s %11s %9s %9s %9s %9s\n", "window", "Mf*omegaR", "Mf*Gamma",
                "dwR %", "dG %", "kappa", "rel rms")
        errs = Dict(m => Float64[] for m in RINGDOWN_METHODS)
        best = nothing
        for a1 in (t1 - 5, t1, t1 + 5), a2 in scan2
            # ±1e-3 M0 so that samples at the nominal ends (T = t - f, f > 0) are included.
            lo, hi = M0*a1 + shift - 1e-3*M0, M0*a2 + shift + 1e-3*M0
            if lo < T[1] || hi > Tlim
                @printf("  [%5.1f,%5.1f]  outside the boundary-free data, skipped\n", lo/M0, hi/M0)
                continue
            end
            isref = a1 == t1 && a2 == t2
            for m in RINGDOWN_METHODS
                kw = (tlo=lo, thi=hi, mass=Mf, grange=(box[1], box[2]), wrange=(box[3], box[4]),
                      refinements=3)
                f = m == "joint"      ? fit_qnm_tail(T, y; tail=template, kw...) :
                    m == "subtracted" ? fit_qnm_tail(T, y .- template; kw...) :
                                        fit_qnm_tail(T, y; kw...)
                f === nothing && continue
                dR = 100*(f.omegaM/ref.omegaM - 1); dI = 100*(f.gammaM/ref.gammaM - 1)
                append!(errs[m], (dR, dI))
                push!(rows, @sprintf("%s,%g,%.10g,%.10g,%s,%d,%.10g,%.10g,%.6g,%.6g,%.10g,%.10g,%.10g,%.6g,%d",
                      label, radius/M0, f.tlo/M0, f.thi/M0, m, isref, f.omegaM, f.gammaM, dR, dI,
                      f.kappa, f.a, f.b, f.rel_rms, f.n))
                if m == "joint"
                    @printf("  [%5.1f,%5.1f]%s %11.6f %11.6f %+9.3f %+9.3f %9.4f %9.2e\n",
                            f.tlo/M0, f.thi/M0, isref ? "*" : " ", f.omegaM, f.gammaM, dR, dI, f.kappa, f.rel_rms)
                    isref && (best = f)
                end
            end
        end
        for m in RINGDOWN_METHODS
            isempty(errs[m]) && continue
            e = errs[m]
            @printf("  %-11s omegaR error %+7.3f .. %+7.3f %%   Gamma error %+7.3f .. %+7.3f %%\n", m,
                    minimum(e[1:2:end]), maximum(e[1:2:end]), minimum(e[2:2:end]), maximum(e[2:2:end]))
        end
        best === nothing && continue
        # Decomposition of the reference-window joint fit, shown a bit beyond the window.
        w, G = best.omegaM/Mf, best.gammaM/Mf
        open(joinpath(run_dir, "ringdown_fit_$label.csv"), "w") do io
            println(io, "T,t,phi,mode,tail,model,residual")
            for i in eachindex(T)
                (best.tlo - 30*M0 <= T[i] <= min(best.thi + 120*M0, Tlim)) || continue
                tau = T[i] - best.tlo
                mode = exp(-G*tau)*(best.a*cos(w*tau) + best.b*sin(w*tau))
                tl = best.kappa*template[i]
                @printf(io, "%.10g,%.10g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                        T[i], t[i], y[i], mode, tl, mode + tl, y[i] - mode - tl)
            end
        end
    end
    path = joinpath(run_dir, "ringdown_fit.csv")
    open(path, "w") do io
        println(io, "observer,radius,Tlo,Thi,method,reference,Mf_omegaR,Mf_gamma,omegaR_error_pct,gamma_error_pct,kappa,a,b,rel_rms,n")
        foreach(r -> println(io, r), rows)
    end
    println("\n* = reference window. Saved: ", path, " and ringdown_fit_<observer>.csv")
    plot && render_in_viz("render_ringdown.jl", run_dir)
    return path
end

function fit_ringdown_main(args::Vector{String}=ARGS)
    (isempty(args) || "--help" in args) &&
        return println("Usage: julia --project=. scripts/fit_ringdown.jl <run_directory> [--t1 75] [--t2 125] [--no-plot]")
    value(name) = (i = findfirst(==(name), args);
        i === nothing ? nothing : (i < length(args) ? parse(Float64, args[i+1]) : error("$name needs a value")))
    return fit_ringdown(args[1]; t1=value("--t1"), t2=value("--t2"), plot=!("--no-plot" in args))
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    fit_ringdown_main(ARGS)
end
