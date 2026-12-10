# Visualise the ringdown + tail fit of scripts/fit_ringdown.jl: one figure
# ringdown_<obs>.png per observer (obs = J30, r30, ...), from ringdown_fit.csv
# and ringdown_fit_<obs>.csv.
#   julia --project=viz scripts/render_ringdown.jl results/example [--show]
# Panels: signal with the joint model (QNM + tail) and its two parts; the
# ringdown with the fitted tail removed; the residual; the frequencies of all
# windows and methods against the scalar l = 0 fundamental mode of the run's
# dimension (scripts/reference_values.jl: D = 4 Schwarzschild, D = 6 Tangherlini).
using GLMakie
using Printf
isdefined(@__MODULE__, :ReferenceValues) || include(joinpath(@__DIR__, "reference_values.jl"))
using .ReferenceValues

# CSV with a header row -> Dict(column => vector of strings).
function read_columns(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    header = String.(strip.(split(lines[1], ',')))
    cols = Dict(h => String[] for h in header)
    for line in lines[2:end], (h, v) in zip(header, split(line, ','))
        push!(cols[h], String(strip(v)))
    end
    return cols
end
num(cols, name) = parse.(Float64, cols[name])

"""
    make_ringdown_plot(run_dir, label; show_window=false) -> path

Save ringdown_<label>.png in `run_dir` for the observer `label` ("J30", "r30", ...).
"""
function make_ringdown_plot(run_dir::AbstractString, label::AbstractString; show_window::Bool=false)
    ref = qnm_reference(run_dimension(run_dir))
    ref === nothing && error("No reference QNM for D = $(run_dimension(run_dir))")
    RD_WR, RD_WI = ref.omegaM, ref.gammaM
    oname = string(label[1], " = ", label[2:end], " M₀")
    dec = read_columns(joinpath(run_dir, "ringdown_fit_$label.csv"))
    T = num(dec, "T"); phi = num(dec, "phi"); mode = num(dec, "mode")
    tl = num(dec, "tail"); model = num(dec, "model"); res = num(dec, "residual")
    all_fits = read_columns(joinpath(run_dir, "ringdown_fit.csv"))
    sel = findall(==(label), all_fits["observer"])
    method = all_fits["method"][sel]; isref = all_fits["reference"][sel] .== "1"
    wR = num(all_fits, "Mf_omegaR")[sel]; G = num(all_fits, "Mf_gamma")[sel]
    Tlo = num(all_fits, "Tlo")[sel]; Thi = num(all_fits, "Thi")[sel]
    kap = num(all_fits, "kappa")[sel]
    r = findfirst(i -> isref[i] && method[i] == "joint", eachindex(method))
    r === nothing && error("No reference-window joint fit for $label in ringdown_fit.csv")

    GLMakie.activate!()
    fig = Figure(size=(1500, 1060), fontsize=17)
    Label(fig[-1, 1:2], @sprintf("Ringdown + tail fit | %s | %s | window [%.0f, %.0f] M₀: M_f ω = %.5f − %.5f i (κ = %.3f)",
                                basename(normpath(run_dir)), oname, Tlo[r], Thi[r], wR[r], G[r], kap[r]),
          fontsize=21, font=:bold)
    Label(fig[0, 1:2], run_summary(run_dir) * "  |  reference: " * ref.label, fontsize=15, color=:gray30)
    pos(x) = [abs(v) > 0 ? abs(v) : NaN for v in x]   # |x| for log axes, zeros hidden
    shade!(ax) = vspan!(ax, [Tlo[r]], [Thi[r]]; color=(:gray, 0.15))

    ax1 = Axis(fig[1, 1], yscale=log10, xlabel="T / M₀", ylabel="|φ|",
               title="Signal and joint model  φ = mode + κ·tail")
    shade!(ax1)
    lines!(ax1, T, pos(phi); color=:dodgerblue, linewidth=3, label="data")
    lines!(ax1, T, pos(model); color=:red, linestyle=:dash, linewidth=2.5, label="mode + κ·tail")
    lines!(ax1, T, pos(tl); color=:black, linestyle=:dot, linewidth=2, label="κ·tail (extrapolated fit)")
    lines!(ax1, T, pos(mode); color=:darkorange, linestyle=:dashdot, linewidth=2, label="fitted mode")
    axislegend(ax1, position=:rt)

    ax2 = Axis(fig[1, 2], yscale=log10, xlabel="T / M₀", ylabel="|φ − κ·tail|",
               title="Ringdown with the fitted tail removed")
    shade!(ax2)
    lines!(ax2, T, pos(phi .- tl); color=:dodgerblue, linewidth=3, label="data − κ·tail")
    lines!(ax2, T, pos(mode); color=:red, linestyle=:dash, linewidth=2.5,
           label=@sprintf("mode, M_f ω_R = %.4f, M_f Γ = %.4f", wR[r], G[r]))
    # Envelope sqrt(a² + b²) e^{-Γτ} of the fitted mode.
    a = num(all_fits, "a")[sel][r]; b = num(all_fits, "b")[sel][r]
    lines!(ax2, T, hypot(a, b) .* exp.(-G[r] .* (T .- Tlo[r])); color=:black, linestyle=:dot,
           linewidth=2, label="mode envelope ∝ exp(−Γτ)")
    axislegend(ax2, position=:rt)

    ax3 = Axis(fig[2, 1], yscale=log10, xlabel="T / M₀", ylabel="|residual|",
               title="Residual of the joint fit  |φ − model|")
    shade!(ax3)
    lines!(ax3, T, pos(phi); color=(:gray, 0.6), linewidth=2, label="|φ| for scale")
    lines!(ax3, T, pos(res); color=:dodgerblue, linewidth=2, label="|φ − model|")
    axislegend(ax3, position=:rt)

    # Frequencies of all windows; zoomed to ±8 % of the reference, off-scale fits counted.
    ax4 = Axis(fig[2, 2], xlabel="M_f ω_R", ylabel="M_f Γ",
               title="All windows and methods vs $(ref.name) l = 0 fundamental")
    style = Dict("joint" => (:red, :circle, "joint: mode + κ·tail"),
                 "subtracted" => (:dodgerblue, :rect, "tail subtracted (κ = 1)"),
                 "no_tail" => (:gray50, :utriangle, "no tail term"))
    xl = (0.92RD_WR, 1.08RD_WR); yl = (0.92RD_WI, 1.08RD_WI)
    offscale = String[]
    for m in ("no_tail", "subtracted", "joint")
        k = findall(==(m), method)
        isempty(k) && continue
        inside = [i for i in k if xl[1] <= wR[i] <= xl[2] && yl[1] <= G[i] <= yl[2]]
        length(inside) < length(k) && push!(offscale, @sprintf("%s: %d of %d off scale", m, length(k) - length(inside), length(k)))
        col, mk, lab = style[m]
        scatter!(ax4, wR[inside], G[inside]; color=col, marker=mk, markersize=14, label=lab)
    end
    scatter!(ax4, [wR[r]], [G[r]]; color=:transparent, strokecolor=:red, strokewidth=3,
             markersize=26, label="reference window (joint)")
    scatter!(ax4, [RD_WR], [RD_WI]; color=:black, marker=:star5, markersize=24,
             label=@sprintf("%s %.6f − %.6f i", ref.name, RD_WR, RD_WI))
    xlims!(ax4, xl...); ylims!(ax4, yl...)
    axislegend(ax4, position=:lb)
    isempty(offscale) || text!(ax4, 0.98, 0.97; space=:relative, align=(:right, :top),
                               text=join(offscale, "\n"), fontsize=14, color=:gray30)

    Label(fig[3, 1:2],
          "Shaded: reference fit window. The tail term is the t ≥ tmin tail fit A t^−γ exp(B/t + C/t²) extrapolated back, scaled by a fitted κ. " *
          "Frequencies in units of the final horizon mass M_f; T = t − f.\n" *
          "Exploratory single-mode fits: compare windows, observers and resolutions before identifying a QNM.",
          fontsize=13, tellwidth=false, justification=:left)

    path = joinpath(abspath(run_dir), "ringdown_$label.png")
    save(path, fig)
    println("Saved ringdown plot: ", path)
    show_window && display(fig)
    return path
end

# Plot every observer that has a ringdown_fit_<obs>.csv in run_dir.
function render_ringdown_main(args::Vector{String}=ARGS)
    isempty(args) && error("Usage: render_ringdown.jl <run_directory> [--show]")
    all(x -> x == "--show", args[2:end]) || error("Unknown render option")
    run_dir = args[1]
    labels = String[]
    for name in readdir(run_dir)
        m = match(r"^ringdown_fit_([Jr][-+.0-9eE]+)\.csv$", name)
        m === nothing || push!(labels, m.captures[1])
    end
    isempty(labels) && error("No ringdown_fit_<observer>.csv in $run_dir: run scripts/fit_ringdown.jl first")
    return [make_ringdown_plot(run_dir, l; show_window=("--show" in args)) for l in sort(labels)]
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    render_ringdown_main(ARGS)
end
