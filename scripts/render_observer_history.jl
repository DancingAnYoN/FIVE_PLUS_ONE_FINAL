# Plot the full stored waveform history at every observer of a run: fixed
# areal radii J (phi_J<J>.csv) and fixed grid coordinates r (phi_r<r>.csv),
# against coordinate time t.
#   julia --project=viz scripts/render_observer_history.jl results/example [--show]
# Panels: raw φ over the ringdown (t ≤ 200 M0), log10|φ| over the whole run,
# |φ| on log–log axes, and the compensated amplitude t^p |φ| with the late-time
# exponent p of the dimension (p = 6 in D = 6, 3 in D = 4: flat where φ ∝ t^-p).
# Writes observer_history_<obs1>_<obs2>....png into the run directory, e.g.
# observer_history_J30_r30.png for the default observers. Standalone: reads the
# CSV files directly and does not load MMIEF.
using GLMakie
using Printf
isdefined(@__MODULE__, :ReferenceValues) || include(joinpath(@__DIR__, "reference_values.jl"))
using .ReferenceValues

const RINGDOWN_SPAN = 200.0   # t range of the raw-waveform panel, in M0
const HISTORY_PALETTE = [:dodgerblue, :darkorange, :seagreen, :purple, :firebrick, :goldenrod]

function make_observer_history(run_dir::AbstractString; show_window::Bool=false)
    waves = read_waveforms(run_dir)
    M0 = Float64(run_config_value(run_dir, "M0", 1.0))
    D = run_dimension(run_dir)
    refs = tail_references(D)
    pcomp = isempty(refs) ? nothing : minimum(r.p for r in refs)   # slowest (late-time) decay

    fig = Figure(size=(1600, 1200), fontsize=16)
    Label(fig[0, 1:2], "Waveform history | " * basename(normpath(run_dir)) * " | " * run_summary(run_dir),
          fontsize=20, font=:bold)
    ax1 = Axis(fig[1,1], xlabel="t / M₀", ylabel="φ",
               title=@sprintf("Waveform, t ≤ %g M₀ (ringdown)", RINGDOWN_SPAN))
    ax2 = Axis(fig[1,2], xlabel="t / M₀", ylabel="log₁₀ |φ|", title="Amplitude history: log₁₀|φ(t)|")
    ax3 = Axis(fig[2,1], xscale=log10, yscale=log10, xlabel="t / M₀", ylabel="|φ|",
               title="Log–log amplitude")
    ax4 = pcomp === nothing ?
        Axis(fig[2,2], xlabel="t / M₀", ylabel="cumulative max |φ|", title="Running envelope max{|φ|}") :
        Axis(fig[2,2], xscale=log10, yscale=log10, xlabel="t / M₀",
             ylabel=@sprintf("(t/M₀)^%g |φ|", pcomp),
             title=@sprintf("Compensated amplitude: flat where φ ∝ t^−%g", pcomp))

    for (k, w) in enumerate(waves)
        col = HISTORY_PALETTE[mod1(k, length(HISTORY_PALETTE))]
        name = observer_name(w, M0)
        t = w.t ./ M0
        early = findall(<=(RINGDOWN_SPAN), t)
        lines!(ax1, t[early], w.phi[early]; color=col, linewidth=2, label=name)
        # 1e-300 avoids log10(0) at exact zeros.
        lines!(ax2, t, log10.(abs.(w.phi) .+ 1e-300); color=col, linewidth=2, label=name)
        keep = findall(i -> t[i] > 0 && w.phi[i] != 0, eachindex(t))
        lines!(ax3, t[keep], abs.(w.phi[keep]); color=col, linewidth=2, label=name)
        if pcomp === nothing
            lines!(ax4, t, accumulate(max, abs.(w.phi)); color=col, linewidth=2, label=name)
        else
            late = [i for i in keep if t[i] >= 10]
            lines!(ax4, t[late], t[late].^pcomp .* abs.(w.phi[late]); color=col, linewidth=2, label=name)
        end
    end

    axislegend(ax1, position=:rt)
    axislegend(ax2, position=:rt)
    axislegend(ax3, position=:lb)
    axislegend(ax4, position=:rb)

    Label(fig[3,1:2],
          "Full stored history of the scalar field at " *
          join([observer_name(w, M0) for w in waves], ", ") *
          " (J: fixed areal radius, r: fixed grid coordinate), against coordinate time t.\n" *
          (pcomp === nothing ? "" :
           @sprintf("Bottom right: t^%g |φ|, constant for a pure t^−%g tail (D = %d). ", pcomp, pcomp, D)) *
          "Deep spikes are zero crossings of the ringdown.",
          tellwidth=false, justification=:left)

    outpath = joinpath(abspath(run_dir),
                       "observer_history_" * join([observer_label(w) for w in waves], "_") * ".png")
    save(outpath, fig)
    println("Saved observer-history figure: $outpath")
    show_window && display(fig)
    return outpath
end

function observer_history_main(args::Vector{String}=ARGS)
    isempty(args) && error("Usage: render_observer_history.jl <run_directory> [--show]")
    run_dir = abspath(args[1])
    all(x -> x == "--show", args[2:end]) || error("Unknown render option")
    return make_observer_history(run_dir; show_window=("--show" in args))
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    observer_history_main(ARGS)
end
