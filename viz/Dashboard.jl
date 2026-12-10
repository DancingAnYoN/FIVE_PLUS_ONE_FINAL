# Six-panel GLMakie dashboard for a saved run: pulse profile, horizon mass,
# observer waveforms (fixed areal radii J and fixed grid coordinates r), log–log
# tail with the reference power laws of the dimension, local decay exponent and
# constraint residuals. Optionally animates the stored snapshots into dashboard.mp4.
module Dashboard
using GLMakie
using Printf
using MMIEF: RunData, fit_qnm, local_loglog_slope
using ..ReferenceValues: qnm_reference, qnm_coarse_box, tail_references, default_qnm_windows, log_plot_window,
                         EARLY_ANCHOR, observer_name

export make_dashboard

"""
GLMakie visualization for the MMIEF evolution.

The simulation is run beforehand; animation uses stored snapshots only.
The QNM fit and tail indicators are exploratory, not convergence-certified.
"""

@inline p2(x::Real, y::Real) = Point2f(Float32(x), Float32(y))

# Helpers turning the first n samples of a time series into plot points, with
# time in units of M. Used to reveal the histories frame by frame.

# (t/M, y)
function trace_points(t, y, n, M)
    return Point2f[p2(t[i] / M, y[i]) for i in 1:n]
end

# (log10 t/M, log10 |y|), skipping t <= 0 and exact zeros.
function log_points(t, y, n, M)
    points = Point2f[]
    for i in 1:n
        if t[i] > 0.0 && abs(y[i]) > 1e-300
            push!(points, p2(log10(t[i] / M), log10(abs(y[i]))))
        end
    end
    return points
end

# (t/M, log10 |y|) with |y| floored at 1e-18 so exact zeros stay plottable.
function residual_points(t, y, n, M)
    return Point2f[p2(t[i] / M, log10(max(abs(y[i]), 1e-18))) for i in 1:n]
end

# (t/M, y) for finite local power indices inside the plotted range [-4, 16].
function lpi_points(t, y, n, M)
    points = Point2f[]
    for i in 1:n
        if isfinite(y[i]) && -4.0 <= y[i] <= 16.0
            push!(points, p2(t[i] / M, y[i]))
        end
    end
    return points
end

"""
    make_dashboard(data; outdir="results", movie=true, fps=20, show_window=false)

Save `dashboard.png` and optionally `dashboard.mp4` in outdir.
Set show_window=true to open an interactive GLMakie window after rendering.
GLMakie requires a working OpenGL context, even when show_window=false.
"""
function make_dashboard(data::RunData;
                        outdir::AbstractString="results", movie::Bool=true,
                        fps::Int=20, show_window::Bool=false)
    isempty(data.frame_times) && error("No simulation snapshots to plot")
    mkpath(outdir)
    GLMakie.activate!()
    p = data.settings
    M = p.M0
    D = p.dimension
    ref = qnm_reference(D)
    refs = tail_references(D)
    times = data.times
    # T = t - f(t) is asymptotically normalized in these gauge conventions; the
    # waveforms are plotted against coordinate time t (T differs by f ≪ M0).
    T = times .- data.shifts
    npts = length(T)
    nframes = length(data.frame_times)
    # Every observer: fixed areal radii J, then fixed grid coordinates r.
    names = [[observer_name(:J, J, M) for J in p.observers];
             [observer_name(:r, r, M) for r in p.observers_r]]
    signals = [data.signals; data.signals_r]
    radii = [p.observers; p.observers_r]
    # Reference waveform for the fit and the tail slope: observer nearest 30 M0.
    kref = argmin(abs.(radii .- 30*M))
    refwave = signals[kref]

    # An illustrative, single-mode fit (not a precision QNM measurement), on
    # the middle window of check_qnm_vs_theory.jl.
    fit = nothing
    tlo, thi = default_qnm_windows(D)[3] .* M
    if ref !== nothing && T[end] >= thi && maximum(abs, refwave) > 1e-300
        fit = fit_qnm(T, refwave; tlo=tlo, thi=thi, mass=data.masses_h[end],
                      box=qnm_coarse_box(ref), refinements=5)
    end
    # Local power index p = -d ln|φ| / d ln T (local least-squares slope over
    # ±25 M0, as in render_tail.jl), after the peak of |φ| and its last sign
    # change, where the tail is monotone. (The peak-envelope estimate
    # local_power_index needs oscillations and is biased on monotone tails.)
    function tail_start(y)
        zc = findlast(i -> sign(y[i]) != sign(y[i+1]), 1:length(y)-1)
        return T[max(zc === nothing ? 1 : zc + 1, argmax(abs.(y)))]
    end
    lpis = [local_loglog_slope(T, signal; halfwidth=25.0*M, tstart=tail_start(signal))
            for signal in signals]

    fig = Figure(size=(1550, 1040), fontsize=17)
    Label(fig[0, 1:2], @sprintf("Einstein–Klein–Gordon, D = %d | MMIEF | Method of Lines + RK4 | %s | ε = %g, r₀ = %g M₀",
                                D, p.precision, p.pulse_amplitude, p.pulse_r0/M),
          fontsize=21, font=:bold)

    ax_pulse = Axis(fig[1,1], title="Scalar pulse and apparent horizon",
                    xlabel="J / M₀", ylabel="J φ")
    ax_mass = Axis(fig[1,2], title="Horizon mass growth",
                   xlabel="t / M₀", ylabel="(Mₕ − Mₕ(0)) / M₀")
    ax_wave = Axis(fig[2,1], title="Scalar field at the observers (ringdown)",
                   xlabel="t / M₀", ylabel="φ(t)")
    ax_tail = Axis(fig[2,2], title="Power-law tail (log–log)",
                   xlabel="log₁₀(t / M₀)", ylabel="log₁₀ |φ|")
    ax_lpi = Axis(fig[3,1], title="Local power index of the tail (fit window ±25 M₀)",
                  xlabel="t / M₀", ylabel="p = −d ln|φ| / d ln t")
    ax_constraints = Axis(fig[3,2], title="Constraint diagnostics",
                          xlabel="t / M₀", ylabel="log₁₀ |residual|")

    colors = [:dodgerblue, :darkorange, :seagreen, :purple, :firebrick]
    # Each plotted line is bound to an Observable; update_frame! below refills
    # them for a given snapshot, which redraws the figure.
    pulse_obs = Observable(Point2f[])
    horizon_obs = Observable(Float32[2.0])
    # The initial pulse as a reference: the PNG shows the final snapshot, by
    # which the pulse has long left the window.
    lines!(ax_pulse, Point2f[p2((data.r[1:p.profile_stride:end][i] + data.frame_shift[1])/M,
                                data.frame_profiles[1][i]) for i in eachindex(data.frame_profiles[1])];
           color=:gray60, linestyle=:dash, linewidth=2, label="t = 0")
    lines!(ax_pulse, pulse_obs; color=:royalblue, linewidth=2.5, label="current snapshot")
    vlines!(ax_pulse, horizon_obs; color=:firebrick, linestyle=:dash,
            linewidth=2, label="Apparent horizon")
    xlims!(ax_pulse, 2.0, min(p.rmax/M, max(60.0, 4p.pulse_r0/M)))
    ylim = max(1e-9, maximum(maximum(abs, profile)
                            for profile in data.frame_profiles))
    ylims!(ax_pulse, -1.2*ylim, 1.2*ylim)
    axislegend(ax_pulse, position=:rt)

    horizon_mass = Observable(Point2f[])
    lines!(ax_mass, horizon_mass; color=:firebrick, linewidth=2.3,
           label="Mₕ = Jₕ/2")
    axislegend(ax_mass, position=:rb)
    mgrowth = data.masses_h .- data.masses_h[1]
    ylims!(ax_mass, -0.05*max(maximum(mgrowth)/M, 1e-30), 1.15*max(maximum(mgrowth)/M, 1e-30))
    xlims!(ax_mass, 0, max(times[end]/M, 1.0))

    obs_wave = [Observable(Point2f[]) for _ in signals]
    obs_tail = [Observable(Point2f[]) for _ in signals]
    obs_lpi = [Observable(Point2f[]) for _ in signals]
    for k in eachindex(signals)
        col = colors[mod1(k, length(colors))]
        label = names[k]
        lines!(ax_wave, obs_wave[k]; color=col, linewidth=2,
               label=label)
        lines!(ax_tail, obs_tail[k]; color=col, linewidth=2,
               label=label)
        lines!(ax_lpi, obs_lpi[k]; color=col, linewidth=2,
               label=label)
    end
    xlims!(ax_wave, 0, max(min(times[end]/M, 200.0), 1.0))
    for (j, rf) in enumerate(refs)
        hlines!(ax_lpi, [rf.p]; color=:black, linestyle=(j == 1 ? :dash : :dot), linewidth=2,
                label=@sprintf("p = %g", rf.p))
    end
    isempty(refs) || axislegend(ax_lpi, position=:rb)
    xlims!(ax_lpi, 0, max(T[end]/M,1.0))
    ylims!(ax_lpi, -1, isempty(refs) ? 8 : maximum(rf.p for rf in refs) + 3)

    # Overlay the fitted damped sinusoid on its window (rates are per unit M_f).
    if fit !== nothing
        overlay = Point2f[]
        for (i, t) in enumerate(T)
            if fit.tlo <= t <= fit.thi
                tau = t-fit.tlo
                envelope = exp(-fit.gammaM / fit.mass * tau)
                value = envelope * (fit.C*cos(fit.omegaM / fit.mass * tau) +
                                    fit.S*sin(fit.omegaM / fit.mass * tau))
                push!(overlay, p2(times[i]/M, value))
            end
        end
        lines!(ax_wave, overlay; color=:black, linestyle=:dash,
               linewidth=2, label=@sprintf("Exploratory QNM fit, Mω = %.4f − %.4f i", fit.omegaM, fit.gammaM))
    end

    # Visual guides only: the reference tail power laws of the dimension
    # (D = 6: t⁻¹⁰ linear, anchored at t = 150 M0; t⁻⁶ ∝ ε³, anchored at the
    # end), through the reference waveform's local peak amplitude.
    if times[end] > 120*M
        for (j, rf) in enumerate(refs)
            ta = rf.anchor === :early && EARLY_ANCHOR*M < times[end] ? EARLY_ANCHOR*M : times[end]
            ref_idx = clamp(searchsortedfirst(times, ta), 1, npts)
            reference_amplitude = maximum(abs, view(refwave, max(1,ref_idx-10):min(npts,ref_idx+10)))
            reference_amplitude > 0 || continue
            lo = rf.anchor === :early ? ta/1.5 : max(100*M, ta/10)
            tail_ref = Point2f[p2(log10(t/M), log10(reference_amplitude*(ta/t)^rf.p))
                               for t in range(lo, times[end], length=100)]
            lines!(ax_tail, tail_ref; color=:black, linestyle=(j == 1 ? :dash : :dot),
                   linewidth=2, label=rf.label)
        end
    end
    axislegend(ax_wave, position=:rt)
    axislegend(ax_tail, position=:lb)
    # Log–log limits from the arrival of the pulse at the observers to the end,
    # down to the smallest tail value (log_plot_window): earlier samples are the
    # exponentially small Gaussian tail of the initial data.
    if any(s -> any(!iszero, s), signals)
        wins = [log_plot_window(times ./ M, s) for s in signals if any(!iszero, s)]
        tl = minimum(w[1] for w in wins); yl = minimum(w[2] for w in wins)
        peak = maximum(maximum(abs, s) for s in signals)
        xlims!(ax_tail, log10(tl), log10(max(times[end]/M, 1.0)) + 0.05)
        ylims!(ax_tail, log10(yl) - 0.5, log10(peak) + 0.5)
    end

    ham_obs = Observable(Point2f[])
    def_obs = Observable(Point2f[])
    horizon_drift_obs = Observable(Point2f[])
    lines!(ax_constraints, ham_obs; color=:dodgerblue, label="Hamiltonian L₂")
    lines!(ax_constraints, def_obs; color=:seagreen, label="Φ − ∂ᵣφ L₂")
    lines!(ax_constraints, horizon_drift_obs; color=:firebrick,
           label="Preprojection horizon drift")
    axislegend(ax_constraints, position=:rb)

    # Snapshot k: draw profile k against J = r + f and reveal the time series up
    # to that snapshot's time.
    r_frame = data.r[1:p.profile_stride:end]
    function update_frame!(k::Int)
        k = clamp(k, 1, nframes)
        t = data.frame_times[k]
        f = data.frame_shift[k]
        profile = data.frame_profiles[k]
        pulse_obs[] = Point2f[p2((r_frame[i]+f)/M, profile[i])
                               for i in eachindex(profile)]
        horizon_obs[] = Float32[(2*p.M0+f)/M]
        idx = clamp(searchsortedlast(times, t+1e-10), 1, npts)
        horizon_mass[] = Point2f[p2(times[i]/M, mgrowth[i]/M) for i in 1:idx]
        for j in eachindex(signals)
            obs_wave[j][] = trace_points(times, signals[j], idx, M)
            obs_tail[j][] = log_points(times, signals[j], idx, M)
            obs_lpi[j][] = lpi_points(times, lpis[j], idx, M)
        end
        ham_obs[] = residual_points(times, data.ham_l2, idx, M)
        def_obs[] = residual_points(times, data.scalar_constraint_l2, idx, M)
        horizon_drift_obs[] = residual_points(times,
                                   data.horizon_preprojection, idx, M)
        ax_pulse.title = @sprintf("Scalar profile at t/M₀ = %.1f", t/M)
    end

    # The PNG shows the final snapshot; the movie (if requested) steps through all.
    update_frame!(nframes)
    png = joinpath(outdir, "dashboard.png")
    save(png, fig)
    println("Saved GLMakie dashboard: ", png)
    if movie
        mp4 = joinpath(outdir, "dashboard.mp4")
        record(fig, mp4, 1:nframes; framerate=fps) do i
            update_frame!(i)
        end
        println("Saved GLMakie animation: ", mp4)
        update_frame!(nframes)
    end
    if show_window
        display(fig)
    end
    return (figure=fig, qnm_fit=fit, local_power_indices=lpis)
end

end # module Dashboard
