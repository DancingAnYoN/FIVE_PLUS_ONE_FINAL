# Fit the late-time tail at every observer of a run, from the phi_J<J>.csv and
# phi_r<r>.csv files (coordinate time t; for weak pulses T = t - f differs by
# < 1e-4 M0):
#   single tail  phi(t) = A t^(-gamma) exp(B/t + C/t^2)      (MMIEF.fit_tail_model)
#   two tails    phi(t) = W1 t^-p1 exp(C1/t + C2/t^2) + W2 t^-p2 exp(D1/t + D2/t^2)
#                with the fixed exponents of the dimension (D = 6: p1 = 6, the
#                nonlinear part ∝ ε³, and p2 = 10, the linear part; MMIEF.fit_two_tails)
# The single fit is linear least squares in ln|phi|; the two-tail fit minimises
# the relative residual. B, C are just the fit coefficients of the correction
# terms, unrelated to the extrinsic curvature B = K^θ_θ and the Courant number.
#   julia --project=. scripts/fit_tail.jl results/example [--tmin 300] [--tmax 1000]
# REPL: include("scripts/fit_tail.jl"); fit_tail("results/example")
# Default window: t >= 300 M0 in D = 6 (150 M0 otherwise) up to the last sample
# free of outer-boundary influence, t <= rmax - radius. Prints the fits, the
# single fit with fewer correction terms, and its dependence on the window
# start. Writes into the run directory:
#   tail_fit.csv        one row per single fit (observer, window, order, A, gamma, B, C, residuals);
#                       order = number of correction terms: 0 power law, 1 + B/t, 2 + C/t^2
#   tail_fit_two.csv    the two-tail fit per observer (dimensions with two reference exponents)
#   tail_fit_<obs>.csv  t, phi, phi_fit, ln_residual [, phi_fit_two, rel_residual_two]
#                       for the requested window (obs = J30, r30, ...)
# No GLMakie needed. The fits are exploratory: their residuals are systematic,
# so judge gamma by its window, observer and resolution dependence.
using MMIEF
using Printf
isdefined(@__MODULE__, :ReferenceValues) || include(joinpath(@__DIR__, "reference_values.jl"))
using .ReferenceValues

const ORDER_NAMES = ("A t^-gamma", "A t^-gamma exp(B/t)", "A t^-gamma exp(B/t + C/t^2)")

# CSV with a header -> (header, rows of strings).
function read_csv_rows(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    header = String.(strip.(split(lines[1], ',')))
    return header, [String.(strip.(split(l, ','))) for l in lines[2:end]]
end

"""
    read_tail_fits(run_dir) -> Dict(observer label => parameters)

Single-tail fits written by `fit_tail` to tail_fit.csv: per observer ("J30",
"r30", ...), the first full-model row (order 2), i.e. the fit on the requested
window, as (radius, tmin, tmax, A, gamma, B, C, rms). Empty if the file does
not exist. Files written before the r observers existed (column J) are read too.
"""
function read_tail_fits(run_dir::AbstractString)
    fits = Dict{String,NamedTuple}()
    path = joinpath(run_dir, "tail_fit.csv")
    isfile(path) || return fits
    header, rows = read_csv_rows(path)
    col(name) = something(findfirst(==(name), header), 0)
    for v in rows
        num(name) = parse(Float64, v[col(name)])
        label, radius = col("observer") > 0 ? (v[col("observer")], num("radius")) :
                                              (observer_label(:J, num("J")), num("J"))
        (num("order") == 2 && !haskey(fits, label)) || continue
        fits[label] = (radius=radius, tmin=num("tmin"), tmax=num("tmax"), A=num("A"),
                       gamma=num("gamma"), B=num("B"), C=num("C"), rms=num("rms_ln_residual"))
    end
    return fits
end

"""
    read_two_tail_fits(run_dir) -> Dict(observer label => parameters)

Two-tail fits from tail_fit_two.csv as (radius, tmin, tmax, p1, W1, C1, C2, p2,
W2, D1, D2, rms); empty if the file does not exist.
"""
function read_two_tail_fits(run_dir::AbstractString)
    fits = Dict{String,NamedTuple}()
    path = joinpath(run_dir, "tail_fit_two.csv")
    isfile(path) || return fits
    header, rows = read_csv_rows(path)
    for v in rows
        d = Dict(zip(header, v))
        num(name) = parse(Float64, d[name])
        fits[d["observer"]] = (radius=num("radius"), tmin=num("tmin"), tmax=num("tmax"),
            p1=num("p1"), W1=num("W1"), C1=num("C1"), C2=num("C2"),
            p2=num("p2"), W2=num("W2"), D1=num("D1"), D2=num("D2"), rms=num("rms_rel_residual"))
    end
    return fits
end

"""Value of a fitted single tail A t^-γ exp(B/t + C/t²) (from `read_tail_fits`) at t."""
tail_model(fp, t::Real) = fp.A * t^(-fp.gamma) * exp(fp.B/t + fp.C/t^2)

"""Value of a fitted two-tail model (from `read_two_tail_fits` or MMIEF.fit_two_tails) at t."""
two_tail_model(fp, t::Real) = fp.W1 * t^(-fp.p1) * exp(fp.C1/t + fp.C2/t^2) +
                              fp.W2 * t^(-fp.p2) * exp(fp.D1/t + fp.D2/t^2)

"""
    fit_tail(run_dir; tmin=default, tmax=Inf) -> path of tail_fit.csv

Fit every observer of `run_dir` on tmin <= t <= min(t_end, rmax - radius, tmax).
The upper limit keeps the window free of outer-boundary influence. The default
tmin is 300 M0 in D = 6 and 150 M0 otherwise.
"""
function fit_tail(run_dir::AbstractString; tmin::Union{Nothing,Real}=nothing, tmax::Real=Inf)
    run_dir = abspath(run_dir)
    D = run_dimension(run_dir)
    M0 = Float64(run_config_value(run_dir, "M0", 1.0))
    rmax = Float64(run_config_value(run_dir, "rmax", Inf))
    tmin = Float64(something(tmin, default_tail_tmin(D)*M0))
    refs = tail_references(D)
    two = length(refs) >= 2 ? (refs[1].p, refs[2].p) : nothing
    rows = String[]
    rows_two = String[]
    println("Tail fit  phi(t) = A t^-gamma exp(B/t + C/t^2)   run: ", basename(run_dir), "   (D = $D)")
    two === nothing ||
        @printf("Two-tail fit  phi(t) = W1 t^-%g exp(C1/t + C2/t^2) + W2 t^-%g exp(D1/t + D2/t^2)\n", two...)
    println("Times in M0 (M0 = $M0); single-fit residuals are in ln|phi| (relative residuals of phi).")
    for w in read_waveforms(run_dir)
        t, phi = w.t, w.phi
        label = observer_label(w)
        t_hi = min(t[end], rmax - w.radius, tmax)   # boundary-free part (warn_outer_boundary)
        if !(t_hi > tmin + 50)
            @printf("\n%s: window [%g, %g] too short, skipped\n", observer_name(w, M0), tmin, t_hi)
            continue
        end
        @printf("\n%s, window t in [%g, %g]%s\n", observer_name(w, M0), tmin, t_hi,
                t_hi < t[end] ? @sprintf(" (data end at %g)", t[end]) : "")
        @printf("  %-30s %12s %9s %10s %11s %10s %10s\n",
                "model", "A", "gamma", "B", "C", "rms res", "max res")
        fits = try
            [fit_tail_model(t, phi; tmin=tmin, tmax=t_hi, order=k) for k in 0:2]
        catch err
            err isa ErrorException || rethrow()
            println("  skipped: ", err.msg)    # e.g. phi still changes sign: use a later --tmin
            continue
        end
        row(f, k) = @sprintf("%s,%g,%g,%g,%d,%.12g,%.12g,%.12g,%.12g,%.6g,%.6g,%d",
                             label, w.radius, f.tmin, f.tmax, k, f.A, f.gamma, f.b1, f.b2,
                             f.rms, f.maxabs, f.n)
        for (k, f) in enumerate(fits)         # k = order + 1
            @printf("  %-30s %12.5e %9.5f %10.3f %11.2f %10.2e %10.2e\n",
                    ORDER_NAMES[k], f.A, f.gamma, f.b1, f.b2, f.rms, f.maxabs)
            push!(rows, row(f, k - 1))
        end
        # Window-start dependence of the full model (systematic uncertainty).
        println("  window-start dependence of the full model:")
        @printf("  %8s %9s %10s %11s %10s\n", "t_min", "gamma", "B", "C", "rms res")
        for t1 in unique(sort([tmin, 200.0, 250.0, 300.0, 400.0, 500.0, 700.0, 900.0] .* [1; fill(M0, 7)]))
            (t1 >= tmin && t1 <= t_hi - 100*M0) || continue
            f = fit_tail_model(t, phi; tmin=t1, tmax=t_hi, order=2)
            @printf("  %8g %9.5f %10.3f %11.2f %10.2e\n", t1, f.gamma, f.b1, f.b2, f.rms)
            t1 == tmin || push!(rows, row(f, 2))
        end
        # Two tails with the fixed exponents of this dimension.
        ftwo = nothing
        if two !== nothing
            ftwo = try
                fit_two_tails(t, phi; tmin=tmin, tmax=t_hi, p1=two[1], p2=two[2])
            catch err
                err isa ErrorException || rethrow()
                println("  two-tail fit skipped: ", err.msg)
                nothing
            end
        end
        if ftwo !== nothing
            @printf("  two tails: W1 = %.6e (C1 = %.4g, C2 = %.4g), W2 = %.6e (D1 = %.4g, D2 = %.4g),\n",
                    ftwo.W1, ftwo.C1, ftwo.C2, ftwo.W2, ftwo.D1, ftwo.D2)
            @printf("             rms relative residual %.2e, max %.2e (%d LM iterations)\n",
                    ftwo.rms, ftwo.maxabs, ftwo.iterations)
            # Share of the second (linear in D = 6) term at both window ends.
            for tt in (ftwo.tmin, ftwo.tmax)
                second = ftwo.W2 * tt^(-ftwo.p2) * exp(ftwo.D1/tt + ftwo.D2/tt^2)
                @printf("             t = %g: t^-%g term / total = %.3e\n", tt, ftwo.p2,
                        second/two_tail_model(ftwo, tt))
            end
            push!(rows_two, @sprintf("%s,%g,%g,%g,%g,%.12g,%.12g,%.12g,%g,%.12g,%.12g,%.12g,%.6g,%.6g,%d",
                  label, w.radius, ftwo.tmin, ftwo.tmax, ftwo.p1, ftwo.W1, ftwo.C1, ftwo.C2,
                  ftwo.p2, ftwo.W2, ftwo.D1, ftwo.D2, ftwo.rms, ftwo.maxabs, ftwo.n))
        end
        # Data, fits and residuals of the requested window.
        f = fits[3]
        open(joinpath(run_dir, "tail_fit_$label.csv"), "w") do io
            println(io, "t,phi,phi_fit,ln_residual", ftwo === nothing ? "" : ",phi_fit_two,rel_residual_two")
            for i in eachindex(t)
                tmin <= t[i] <= t_hi || continue
                model = f.A * t[i]^(-f.gamma) * exp(f.b1/t[i] + f.b2/t[i]^2)
                @printf(io, "%.17g,%.17g,%.17g,%.6e", t[i], phi[i], model, log(phi[i]/model))
                if ftwo !== nothing
                    m2 = two_tail_model(ftwo, t[i])
                    @printf(io, ",%.17g,%.6e", m2, (m2 - phi[i])/phi[i])
                end
                println(io)
            end
        end
    end
    path = joinpath(run_dir, "tail_fit.csv")
    open(path, "w") do io
        println(io, "observer,radius,tmin,tmax,order,A,gamma,B,C,rms_ln_residual,max_ln_residual,n")
        foreach(r -> println(io, r), rows)
    end
    path_two = joinpath(run_dir, "tail_fit_two.csv")
    if isempty(rows_two)
        isfile(path_two) && rm(path_two)    # no stale two-tail fit from an earlier call
    else
        open(path_two, "w") do io
            println(io, "observer,radius,tmin,tmax,p1,W1,C1,C2,p2,W2,D1,D2,rms_rel_residual,max_rel_residual,n")
            foreach(r -> println(io, r), rows_two)
        end
    end
    println("\nSaved: ", path, isempty(rows_two) ? "" : ", tail_fit_two.csv",
            " and tail_fit_<observer>.csv (data, fit, residual)")
    return path
end

function fit_tail_main(args::Vector{String}=ARGS)
    (isempty(args) || "--help" in args) &&
        return println("Usage: julia --project=. scripts/fit_tail.jl <run_directory> [--tmin 300] [--tmax 1000]")
    value(name) = (i = findfirst(==(name), args);
        i === nothing ? nothing : (i < length(args) ? parse(Float64, args[i+1]) : error("$name needs a value")))
    return fit_tail(args[1]; tmin=value("--tmin"), tmax=something(value("--tmax"), Inf))
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    fit_tail_main(ARGS)
end
