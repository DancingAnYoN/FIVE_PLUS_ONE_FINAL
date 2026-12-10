# Late-time tail plot for a saved run: |φ| against coordinate time t on
# log–log axes at every observer (fixed areal radius J and fixed grid
# coordinate r), with reference power laws for the dimension, the fits of
# scripts/fit_tail.jl, and the local power index p(t) = -d ln|φ| / d ln t.
#   julia --project=viz scripts/render_tail.jl results/example [--slopes 10@150,9@150,6@end] [--time T] [--show]
# Reference lines (default by dimension, scripts/reference_values.jl):
#   D = 6: t⁻¹⁰ (linear, anchored at t = 150 M0) and t⁻⁶ (nonlinear ∝ ε³,
#          anchored at the last boundary-free sample, t = 1000 M0 in the default run);
#   D = 4: t⁻³ (Price), anchored at the last boundary-free sample.
# --slopes p@t,... replaces them: exponent p through |φ| of the first observer
# at time t (in M0) or at the end ("end"). --time T plots against observer
# time T = t - f instead (differs by f ≲ 1e-6 M0 for ε = 1e-4).
# Writes tail_loglog.png into the run directory and prints a short p(t)
# summary. The run scripts call this with --plot. Reads the saved output only.
using MMIEF
using GLMakie
using Printf
include(joinpath(@__DIR__, "fit_tail.jl"))   # read_tail_fits, read_two_tail_fits, models, ReferenceValues

const LPI_HALFWIDTH = 25.0   # half-width of the local log–log fit window, in M0
const PALETTE = [:dodgerblue, :darkorange, :seagreen, :purple, :firebrick, :goldenrod]
const REF_STYLES = [:dash, :dashdot, :dot, :dashdotdot]
# Fit lines, one colour per observer: single tail fits and two-tail fits.
const FIT_COLORS = [:red, :magenta3, :darkgreen, :saddlebrown]
const FIT2_COLORS = [:black, :gray45, :navy, :olive]

"""
    make_tail_plot(run_dir; slopes=nothing, observer_time=false, show_window=false) -> path

Save `tail_loglog.png` in `run_dir`. Left: |φ| against t on log–log axes with
reference power laws and the tail fits. Right: p(t) from `local_loglog_slope`,
defined only where φ keeps one sign over the fit window. Dotted vertical lines
mark t = rmax - radius, after which the outer boundary can influence the observer.
"""
function make_tail_plot(run_dir::AbstractString; slopes=nothing, observer_time::Bool=false,
                        show_window::Bool=false)
    data = MMIEF.load_run(run_dir)
    p = data.settings
    M = p.M0
    D = p.dimension
    t = observer_time ? data.times .- data.shifts : copy(data.times)
    tname = observer_time ? "T" : "t"
    series = [[(:J, J, data.signals[k]) for (k, J) in enumerate(p.observers)];
              [(:r, r, data.signals_r[k]) for (k, r) in enumerate(p.observers_r)]]
    if !any(s -> any(!iszero, s[3]), series)
        println("phi is identically zero at every observer (vacuum run?): no tail to plot.")
        return nothing
    end
    refs = slopes === nothing ? tail_references(D) : parse_slopes(slopes)
    GLMakie.activate!()

    fig = Figure(size=(1600, 780), fontsize=17)
    Label(fig[0, 1:2], @sprintf("Late-time scalar tail | %s | %s",
                                basename(normpath(run_dir)), run_summary(run_dir)),
          fontsize=21, font=:bold)
    ax1 = Axis(fig[1, 1], xscale=log10, yscale=log10,
               xlabel="$tname / M₀", ylabel="|φ|", title="Log–log amplitude")
    ax2 = Axis(fig[1, 2], xlabel="$tname / M₀", ylabel="p($tname) = −d ln|φ| / d ln $tname",
               title=@sprintf("Local power index (fit window ±%g M₀)", LPI_HALFWIDTH))

    # y-range: from below the late-time amplitudes to above the peak; the deep
    # spikes at zero crossings of the ringdown are clipped.
    ymax = maximum(maximum(abs, s[3]) for s in series)
    ylate = minimum(minimum(abs, s[3][max(1, end - length(s[3]) ÷ 10):end]) for s in series)
    ylo = max(0.2*ylate, 1e-30*ymax)

    fits = read_tail_fits(run_dir)
    fits_two = read_two_tail_fits(run_dir)
    println("Local power index p($tname) = -d ln|phi| / d ln $tname (exploratory):")
    first_series = nothing    # (t, |φ|, last boundary-free index) for the reference lines
    pmax_seen = 0.0
    any_index = false
    for (k, (kind, radius, y)) in enumerate(series)
        col = PALETTE[mod1(k, length(PALETTE))]
        name = observer_name(kind, radius, M)
        label = observer_label(kind, radius)
        keep = findall(i -> t[i] > 0 && y[i] != 0, eachindex(t))
        lines!(ax1, t[keep] ./ M, abs.(y[keep]); color=col, linewidth=2, label=name)

        # Last sample not yet causally connected to the outer boundary:
        # coordinate time t <= rmax - radius (warn_outer_boundary in src/Parameters.jl).
        iclean = searchsortedlast(data.times, p.rmax - radius)
        if iclean < length(t)
            for ax in (ax1, ax2)
                vlines!(ax, [t[max(iclean, 1)]/M]; color=col, linestyle=:dot, linewidth=2)
            end
        end
        iclean = max(iclean, 1)
        # Tail region: after the peak of |φ| and the last sign change of φ
        # within the boundary-free samples.
        zc = findlast(i -> sign(y[i]) != sign(y[i+1]), 1:iclean-1)
        ipeak = argmax(abs.(view(y, 1:iclean)))
        itail = max(zc === nothing ? 1 : zc + 1, ipeak)
        first_series === nothing && (first_series = (t, abs.(y), iclean, itail))

        slope = local_loglog_slope(t, y; halfwidth=LPI_HALFWIDTH*M, tstart=t[itail])
        lines!(ax2, t ./ M, slope; color=col, linewidth=2, label=name)
        good = [i for i in itail:iclean if isfinite(slope[i])]
        isempty(good) || (pmax_seen = max(pmax_seen, maximum(slope[good])))
        any_index |= !isempty(good)

        # Fits of scripts/fit_tail.jl on their windows: single tail (red/magenta,
        # dashed) and two tails (black/grey, dashed), with their local exponents.
        if haskey(fits, label)
            fp = fits[label]
            tf = range(fp.tmin, fp.tmax, length=400)
            flabel = @sprintf("fit A t^−γ e^(B/t+C/t²), %s, t ≥ %g: γ = %.4f", label, fp.tmin/M, fp.gamma)
            fcol = FIT_COLORS[mod1(k, length(FIT_COLORS))]
            lines!(ax1, tf ./ M, abs.(tail_model.(Ref(fp), tf)); color=fcol, linestyle=:dash,
                   linewidth=3, label=flabel)
            lines!(ax2, tf ./ M, fp.gamma .+ fp.B ./ tf .+ 2 .* fp.C ./ tf.^2; color=fcol,
                   linestyle=:dash, linewidth=3, label=flabel)
            @printf("  %s: fit A t^-gamma exp(B/t + C/t^2) on t in [%g, %g]: A = %.5e, gamma = %.5f, B = %.3f, C = %.2f, rms ln-residual = %.2e\n",
                    name, fp.tmin, fp.tmax, fp.A, fp.gamma, fp.B, fp.C, fp.rms)
        end
        if haskey(fits_two, label)
            f2 = fits_two[label]
            tf = range(f2.tmin, f2.tmax, length=400)
            m2 = two_tail_model.(Ref(f2), tf)
            flabel = @sprintf("fit W₁t^−%g e^(…) + W₂t^−%g e^(…), %s", f2.p1, f2.p2, label)
            f2col = FIT2_COLORS[mod1(k, length(FIT2_COLORS))]
            lines!(ax1, tf ./ M, abs.(m2); color=f2col, linestyle=:dash, linewidth=2.5, label=flabel)
            # Local exponent of the two-tail model, by differentiating ln|model|.
            h = 1e-4 .* tf
            pm = -(log.(abs.(two_tail_model.(Ref(f2), tf .+ h))) .-
                   log.(abs.(two_tail_model.(Ref(f2), tf .- h)))) ./
                  (log.(tf .+ h) .- log.(tf .- h))
            lines!(ax2, tf ./ M, pm; color=f2col, linestyle=:dash, linewidth=2.5, label=flabel)
            @printf("  %s: two tails on t in [%g, %g]: W1 = %.5e, W2 = %.5e, rms rel. residual = %.2e\n",
                    name, f2.tmin, f2.tmax, f2.W1, f2.W2, f2.rms)
        end

        if isempty(good)
            @printf("  %s: no tail window yet (peak of |phi| at %s = %.1f M0, last sign change at %s M0)\n",
                    name, tname, t[ipeak]/M, zc === nothing ? "none" : @sprintf("%.1f", t[zc]/M))
        else
            tlo = t[good[1]] + 0.75*(t[good[end]] - t[good[1]])
            last_q = [slope[i] for i in good if t[i] >= tlo]
            @printf("  %s: candidate tail %s >= %.1f M0; p(%.1f M0) = %.4f; p over [%.1f, %.1f] M0: %.4f .. %.4f\n",
                    name, tname, t[itail]/M, t[good[end]]/M, slope[good[end]],
                    tlo/M, t[good[end]]/M, minimum(last_q), maximum(last_q))
        end
    end

    # Reference power laws through the first observer's |φ| at the anchor time
    # (:early = EARLY_ANCHOR, :late = last boundary-free sample, or a number),
    # drawn over the tail region: a decade before a :late anchor, from 2/3 of
    # an early anchor onwards.
    pmax_ref = 0.0
    if first_series !== nothing
        ts, ya, iclean, itail = first_series
        for (j, ref) in enumerate(refs)
            ta = ref.anchor === :late ? ts[iclean] :
                 ref.anchor === :early ? EARLY_ANCHOR*M : Float64(ref.anchor)*M
            (ts[1] < ta <= ts[iclean]) || continue
            ia = clamp(searchsortedfirst(ts, ta), 1, iclean)
            amp = ya[ia]
            amp > 0 || continue
            lo = max(ts[itail], ref.anchor === :late ? ta/10 : ta/1.5)
            hi = ref.anchor === :late ? ta : min(ts[iclean], 10ta)
            hi > lo || continue
            tg = exp.(range(log(lo), log(hi), length=60))
            lines!(ax1, tg ./ M, amp .* (ts[ia] ./ tg).^ref.p; color=:gray25,
                   linestyle=REF_STYLES[mod1(j, length(REF_STYLES))], linewidth=2,
                   label=ref.label * @sprintf(" (anchored at %s/M₀ = %.0f)", tname, ts[ia]/M))
            hlines!(ax2, [ref.p]; color=:gray25, linestyle=REF_STYLES[mod1(j, length(REF_STYLES))],
                    linewidth=2, label=@sprintf("p = %g", ref.p))
            pmax_ref = max(pmax_ref, ref.p)
        end
    end
    any_index || text!(ax2, 0.5, 0.55; space=:relative, align=(:center, :center),
                       text="No sign-definite tail window in range yet:\nincrease tmax",
                       fontsize=16, color=:gray40)

    # Start where |φ| of some observer first exceeds the lower y-limit: before
    # that, φ is the exponentially small Gaussian tail of the initial data.
    i0 = minimum(something(findfirst(i -> t[i] > 0 && abs(s[3][i]) >= ylo, eachindex(t)), length(t))
                 for s in series)
    tstart = max(0.8*t[i0]/M, t[findfirst(>(0), t)]/M)
    xlims!(ax1, tstart, 1.1*t[end]/M)
    ax1.xticks = log_ticks(tstart, 1.1*t[end]/M)
    ylims!(ax1, ylo, 3*ymax)
    xlims!(ax2, 0, t[end]/M)
    ylims!(ax2, 0, max(8.0, ceil(max(pmax_ref, min(pmax_seen, 20.0))) + 2))
    # Lower left: below the rise of the pulse, clear of the ringdown and the tail.
    axislegend(ax1, position=:lb, labelsize=13)
    axislegend(ax2, position=:rb, labelsize=13)
    Label(fig[2, 1:2],
          "$tname is $(observer_time ? "observer time T = t − f" : "coordinate time t (T = t − f differs by f ≪ 1 M₀ for weak pulses)"). " *
          "p is a local least-squares slope of ln|φ| against ln $tname, shown after the peak and the last sign change of φ.\n" *
          "Dotted vertical lines: t = rmax − radius; later samples can contain outer-boundary signals. " *
          (D == 6 ? "D = 6: the t⁻¹⁰ part is linear in ε, the t⁻⁶ part ∝ ε³ (amplitude scan); at ε = 1e-4 the t⁻⁶ part dominates after t ≈ 190 M₀." :
                    "Exploratory: compare resolutions, observers and rmax before quoting p."),
          fontsize=13, tellwidth=false, justification=:left)

    outpath = joinpath(abspath(run_dir), "tail_loglog.png")
    save(outpath, fig)
    println("Saved tail plot: ", outpath)
    show_window && display(fig)
    return outpath
end

function tail_main(args::Vector{String}=ARGS)
    isempty(args) && error("Usage: render_tail.jl <run_directory> [--slopes 10@150,6@end] [--time T] [--show]")
    rest = args[2:end]
    slopes = nothing; observer_time = false; show = false
    i = 1
    while i <= length(rest)
        a = rest[i]
        if a == "--show"
            show = true
        elseif a in ("--slopes", "--time") && i < length(rest)
            a == "--slopes" ? (slopes = rest[i+1]) : (observer_time = rest[i+1] == "T")
            a == "--time" && !(rest[i+1] in ("t", "T")) && error("--time takes t or T")
            i += 1
        else
            error("Unknown render option $a")
        end
        i += 1
    end
    return make_tail_plot(args[1]; slopes=slopes, observer_time=observer_time, show_window=show)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    tail_main(ARGS)
end
