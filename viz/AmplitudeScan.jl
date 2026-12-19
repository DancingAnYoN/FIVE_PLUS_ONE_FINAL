# Amplitude scan: runs that differ only in the pulse amplitude ε, compared at
# one observer, and the per-time split of φ/ε into the part linear in ε and the
# nonlinear parts, φ(t; ε)/ε = a1(t) + a3(t) ε² [+ a5(t) ε⁴] (a5 with four or
# more runs). This is how the 5+1 analysis showed that the t⁻⁶ tail at
# ε = 1e-4 is the nonlinear part ∝ ε³ while the linear part decays as t⁻¹⁰.
# Runs with different sample times are interpolated (4-point Lagrange) onto the
# times of the smallest-amplitude run. Command line: scripts/render_amplitude_scan.jl.
module AmplitudeScan
import MMIEF
using GLMakie
using Printf
using ..ReferenceValues

export make_amplitude_scan

const SLOPE_HALFWIDTH = 50.0      # half-width of the local-slope windows, in M0
const TXT2 = RGBf(0.4, 0.4, 0.4)
# One look per run of figure 1, smallest amplitude first. The colours get
# lighter down the list (CIE L* 22, 38, 52, 67, 74) and every run has its own
# dash pattern and marker, so the curves stay apart in greyscale print too.
const RUN_COLORS = [RGBf(0.200, 0.133, 0.533),   # indigo  #332288
                    RGBf(0.698, 0.094, 0.169),   # crimson #b2182b
                    RGBf(0.145, 0.490, 0.878),   # blue    #257de0
                    RGBf(0.000, 0.722, 0.580),   # aqua    #00b894
                    RGBf(0.949, 0.651, 0.000)]   # gold    #f2a600
const RUN_STYLES = [:dot, :dashdot, :solid, :dashdotdot, :dash]
const RUN_MARKERS = [:circle, :utriangle, :rect, :diamond, :dtriangle]
const MK = GLMakie.Makie      # Makie's own superscript/rich (ReferenceValues exports a superscript too)

# The papers are set in CM Bright (LaTeX package cmbright); CMU Bright is its
# OpenType version (package fonts-cmu on Debian/Ubuntu, or the cm-unicode fonts).
# Figure 1 uses it where it is installed and Makie's default font otherwise.
function paper_fonts()
    find(s) = (f = MK.FreeTypeAbstraction.findfont(s); f !== nothing && f.family_name == "CMU Bright" ? f : nothing)
    reg = find("CMU Bright Roman")
    reg === nothing && return nothing
    pick(s) = something(find(s), reg)
    return (; regular=reg, bold=pick("CMU Bright Bold"), italic=pick("CMU Bright Oblique"),
            bold_italic=pick("CMU Bright BoldOblique"))
end
# "10⁻⁵" as rich text, so that it needs no superscript glyphs in the font.
pow10_label(k::Integer) = MK.rich("10", MK.superscript(replace(string(k), "-" => "−")))

# 4-point Lagrange interpolation of ys(ts) at x (exact at the nodes).
function interp4(ts::Vector{Float64}, ys::Vector{Float64}, x::Float64)
    n = length(ts)
    i = clamp(searchsortedlast(ts, x), 2, n - 2)
    idx = i-1:i+2
    s = 0.0
    for j in idx
        w = 1.0
        for k in idx
            k == j && continue
            w *= (x - ts[k])/(ts[j] - ts[k])
        end
        s += w*ys[j]
    end
    return s
end

# Least-squares slope of ln|y| against ln t on [c - h, c + h]; NaN if y changes sign.
function window_slope(t, y, c, h)
    idx = findall(i -> c - h <= t[i] <= c + h, eachindex(t))
    length(idx) >= 5 || return NaN
    s = sign(y[idx[1]])
    (s != 0 && all(i -> sign(y[i]) == s, idx)) || return NaN
    x = log.(t[idx]); z = log.(abs.(y[idx]))
    xb = sum(x)/length(x); zb = sum(z)/length(z)
    return sum((x .- xb) .* (z .- zb)) / sum((x .- xb).^2)
end

# Per time: least-squares coefficients of φ/ε in powers 0, 2, (4) of ε.
function split_amplitudes(eps::Vector{Float64}, Y::Matrix{Float64}, nterms::Int)
    emax = maximum(eps)
    X = hcat([(eps ./ emax).^(2k) for k in 0:nterms-1]...)
    C = zeros(size(Y, 1), nterms)
    for i in axes(Y, 1)
        c = MMIEF.Analysis.lstsq_small(X, Y[i, :])
        C[i, :] .= c ./ [emax^(2k) for k in 0:nterms-1]
    end
    return C
end

"""
    make_amplitude_scan(run_dirs; observer=nothing, eps_show=nothing, out=nothing) -> paths

Compare runs that differ only in the pulse amplitude ε (at least two; the
5+1 scan uses ε = 2.5e-5 … 4e-4 in factors of 2) at one observer and save
three figures and a CSV into `out` (default results/amplitude_scan_<observer>):
1. |φ|/ε of every run (curves that coincide are linear in ε; a part ∝ ε³
   rises by 4 per doubling of ε), with grey reference power laws (t⁻⁶, t⁻¹⁰
   in D = 6); the ratios of consecutive runs at the end are printed;
2. the split φ/ε = a₁ + a₃ε² [+ a₅ε⁴] (per time, least squares over the runs)
   at `eps_show` (default: the middle run): linear part a₁ε and cubic part a₃ε³,
   with the reference tails of the dimension;
3. local log–log slopes of a₁ and a₃ (100 M0 windows).
`observer` is a label such as "r30" or "J30" (default: the first r observer).
"""
function make_amplitude_scan(run_dirs::Vector{String}; observer=nothing, eps_show=nothing, out=nothing)
    length(run_dirs) >= 2 || error("Give at least two runs that differ only in the amplitude")
    runs = []
    for dir in run_dirs
        dir = abspath(dir)
        waves = read_waveforms(dir)
        if observer === nothing
            k = something(findfirst(w -> w.kind == :r, waves), 1)
            observer = observer_label(waves[k])
        end
        k = findfirst(w -> observer_label(w) == observer, waves)
        k === nothing && error("Run $dir has no observer $observer")
        push!(runs, (dir=dir, D=run_dimension(dir), M0=Float64(run_config_value(dir, "M0", 1.0)),
                     eps=Float64(run_config_value(dir, "pulse_amplitude", NaN)), w=waves[k]))
    end
    sort!(runs; by=r -> r.eps)
    D = runs[1].D; M = runs[1].M0
    all(r -> r.D == D && r.M0 == M, runs) || error("The runs must have the same dimension and M0")
    allunique([r.eps for r in runs]) || error("Two runs have the same amplitude")
    eps = [r.eps for r in runs]
    n = length(runs)
    eps_show = Float64(something(eps_show, eps[(n + 1) ÷ 2]))
    out = abspath(something(out, joinpath("results", "amplitude_scan_$observer")))
    mkpath(out)

    # Common times: those of the smallest-amplitude run inside every run's range.
    tlo = maximum(r.w.t[1] for r in runs); thi = minimum(r.w.t[end] for r in runs)
    t = [x for x in runs[1].w.t if tlo <= x <= thi]
    Y = zeros(length(t), n)
    for (j, r) in enumerate(runs)
        same = length(r.w.t) >= length(t) && r.w.t[1:length(t)] == t
        Y[:, j] .= (same ? r.w.phi[1:length(t)] : [interp4(r.w.t, r.w.phi, x) for x in t]) ./ r.eps
    end
    nterms = n >= 4 ? 3 : 2
    C = split_amplitudes(eps, Y, nterms)
    a1, a3 = C[:, 1], C[:, 2]
    C2 = nterms == 3 ? split_amplitudes(eps, Y, 2) : nothing
    # Largest misfit of the split after the early transient, relative to the
    # local envelope of φ/ε (max over the runs and ±10 M0), so that zero
    # crossings of the ringdown do not dominate it.
    model = hcat([sum(C[:, k] .* eps[j]^(2k - 2) for k in 1:nterms) for j in 1:n]...)
    late = findall(>=(100M), t)
    amax = vec(maximum(abs, Y; dims=2))
    envelope(i) = maximum(view(amax, searchsortedfirst(t, t[i] - 10M):searchsortedlast(t, t[i] + 10M)))
    misfit = isempty(late) ? NaN :
        maximum(maximum(abs, view(model, i, :) .- view(Y, i, :)) / envelope(i) for i in late)

    csv = joinpath(out, "amplitude_scan_$observer.csv")
    open(csv, "w") do io
        println(io, "t,", join([@sprintf("phi_over_eps(eps=%g)", e) for e in eps], ","), ",a1,a3",
                nterms == 3 ? ",a5,a1_two_term,a3_two_term" : "")
        for i in eachindex(t)
            vals = [t[i]; Y[i, :]; C[i, :]; C2 === nothing ? Float64[] : C2[i, :]]
            println(io, join([@sprintf("%.12e", v) for v in vals], ","))
        end
    end

    GLMakie.activate!()
    n > length(RUN_COLORS) && @warn "More than $(length(RUN_COLORS)) runs: line looks repeat in figure 1"
    look(j) = (color=RUN_COLORS[mod1(j, end)], linestyle=RUN_STYLES[mod1(j, end)],
               marker=RUN_MARKERS[mod1(j, end)])
    blue = RGBf(0.145, 0.49, 0.878); orange = RGBf(0.957, 0.447, 0.188); light = RGBf(0.518, 0.725, 0.953)
    sub = @sprintf("D = %d · observer %s · %s · %d runs, ε = %s", D, observer_name(runs[1].w, M),
                   run_config_value(runs[1].dir, "precision", "Float64"), n,
                   join([@sprintf("%g", e) for e in eps], ", "))
    paths = String[]
    pos(x) = [v != 0 ? abs(v) : NaN for v in x]

    # 1. |φ|/ε for every run, in a paper style: boxed axes with inward major and
    # minor ticks, no grid and no title, saved at 3 pixels per unit.
    fk = paper_fonts()
    # Extra right padding: the last x tick label sits on the right edge of the axes.
    fig = fk === nothing ? Figure(size=(1000, 720), fontsize=22, figure_padding=(16, 40, 16, 16)) :
                           Figure(size=(1000, 720), fontsize=22, figure_padding=(16, 40, 16, 16), fonts=fk)
    ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="t / M₀",
              ylabel="|φ| / ε  at " * observer_name(runs[1].w, M),
              xgridvisible=false, ygridvisible=false, xtickalign=1, ytickalign=1,
              xminortickalign=1, yminortickalign=1, xminorticksvisible=true, yminorticksvisible=true,
              xticksmirrored=true, yticksmirrored=true, spinewidth=1.2)
    k10 = findall(>=(10M), t)
    # Markers sit on the late tail, where the runs separate: five per run on a
    # log grid over the last 0.7 decades, shifted from run to run so that they
    # do not cover each other where the curves still coincide.
    tm0, tm1 = 0.2*t[end], t[end]
    for (j, r) in enumerate(runs)
        lk = look(j); lab = @sprintf("ε = %g (%g×)", r.eps, r.eps/eps_show)
        lines!(ax, t[k10] ./ M, pos(Y[k10, j]); color=lk.color, linestyle=lk.linestyle,
               linewidth=3, label=lab)
        imk = unique([clamp(searchsortedfirst(t, tm0*(tm1/tm0)^((m - 1 + (j - 0.5)/n)/5)), 1, length(t))
                     for m in 1:5])
        scatter!(ax, t[imk] ./ M, pos(Y[imk, j]); color=lk.color, marker=lk.marker, markersize=16,
                 strokecolor=:white, strokewidth=1.5, label=lab)
    end
    # Reference power laws of tail_references(D) in grey, from EARLY_ANCHOR to
    # 0.78 of the last time, offset so that they do not hide the data: a
    # late-anchored one (t⁻⁶ in D = 6) 3× above the largest-ε run at the last
    # time, labelled above the line; an early-anchored one (t⁻¹⁰) 3× below the
    # smallest-ε run at EARLY_ANCHOR, labelled below it.
    refgrey = RGBf(0.55, 0.55, 0.55)
    reflow = Inf
    if 0.78*t[end] > 1.5*EARLY_ANCHOR*M
        ta0, ta1 = EARLY_ANCHOR*M, 0.78*t[end]
        tr = exp.(range(log(ta0), log(ta1), length=60))
        for (k, rf) in enumerate(tail_references(D))
            islate = rf.anchor === :late
            ia, jr, fac = islate ? (length(t), n, 3.0) :
                                 (clamp(searchsortedfirst(t, ta0), 1, length(t)), 1, 1/3)
            Y[ia, jr] == 0 && continue
            amp = fac*abs(Y[ia, jr])*t[ia]^rf.p
            lines!(ax, tr ./ M, amp .* tr.^(-rf.p); color=refgrey, linewidth=1.8,
                   label=k == 1 ? "reference power laws" : nothing)
            reflow = min(reflow, amp*ta1^(-rf.p))
            tx = ta0*(ta1/ta0)^(islate ? 0.6 : 0.35)
            text!(ax, tx/M, amp*tx^(-rf.p)*(islate ? 2.2 : 1/3);
                  text=MK.rich("t", MK.superscript("−" * string(Int(rf.p)))),
                  align=(:center, islate ? :bottom : :top), color=TXT2, fontsize=24)
        end
    end
    wins = [log_plot_window(t[k10], Y[k10, j]) for j in 1:n if any(!iszero, Y[k10, j])]
    if !isempty(wins)
        tl = minimum(w[1] for w in wins)/M; th = t[end]/M
        ylo = min(minimum(w[2] for w in wins), reflow/3)
        yhi = 8*maximum(abs, filter(isfinite, Y[k10, :]))
        xlims!(ax, tl, th); ax.xticks = log_ticks(tl, th)
        yv = decade_ticks(ylo, yhi; maxticks=8)[1]
        ylims!(ax, ylo, yhi); ax.yticks = (yv, [pow10_label(round(Int, log10(v))) for v in yv])
        ax.xminorticks = [m*10.0^d for d in floor(Int, log10(tl)):ceil(Int, log10(th)) for m in 2:9
                          if tl <= m*10.0^d <= th]
        ax.yminorticks = [10.0^d for d in floor(Int, log10(ylo)):ceil(Int, log10(yhi))]
    end
    axislegend(ax, position=:rt, merge=true, patchsize=(56, 20), framevisible=false)
    # Scaling of the late tail between consecutive runs (printed at the end):
    # φ/ε grows by (ε'/ε)² where the cubic part dominates and stays put where
    # the linear part does.
    ratios = [Y[end, j+1]/Y[end, j] for j in 1:n-1]
    expect = [(eps[j+1]/eps[j])^2 for j in 1:n-1]
    push!(paths, joinpath(out, "amplitude_scan_fig1_signal_over_eps.png")); save(paths[end], fig; px_per_unit=3)

    # 2. Linear and cubic parts at eps_show, with the reference tails.
    fig = Figure(size=(1150, 760), fontsize=17)
    ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="t / M₀", ylabel="|φ|",
              title=@sprintf("Linear and cubic parts at ε = %g: φ/ε = a₁ + a₃ε²%s per time (misfit ≤ %.1e of |φ|/ε)\n",
                             eps_show, nterms == 3 ? " + a₅ε⁴" : "", misfit) * sub, titlealign=:left)
    k50 = findall(>=(50M), t)
    jshow = findfirst(r -> isapprox(r.eps, eps_show; rtol=1e-9), runs)
    full = jshow === nothing ? sum(C[:, k] .* eps_show^(2k - 1) for k in 1:nterms) :
                               Y[:, jshow] .* eps_show
    lin = a1 .* eps_show; cub = a3 .* eps_show^3
    lines!(ax, t[k50] ./ M, pos(full[k50]); color=:black, linewidth=3, label=@sprintf("full signal, ε = %g", eps_show))
    lines!(ax, t[k50] ./ M, pos(lin[k50]); color=blue, linewidth=2, label="linear part a₁ε")
    lines!(ax, t[k50] ./ M, pos(cub[k50]); color=orange, linewidth=2, label="cubic part a₃ε³")
    # Crossing: first time after 100 M0 from which the cubic part stays larger.
    icross = findfirst(i -> t[i] >= 100M && all(j -> abs(cub[j]) > abs(lin[j]), i:length(t)), eachindex(t))
    if icross !== nothing
        vlines!(ax, [t[icross]/M]; color=TXT2, linestyle=:dot, linewidth=1.5)
        text!(ax, t[icross]/M, maximum(abs, full[k50]); text=@sprintf("  cubic > linear\n  from t ≈ %.0f M₀", t[icross]/M),
              align=(:left, :top), fontsize=14, color=TXT2)
    end
    # Each reference line goes with the part whose late slope is closest to it,
    # offset by a factor so that it does not hide the data.
    tend = t[end]
    for (j, rf) in enumerate(tail_references(D))
        sl = [window_slope(t, a1, tend - SLOPE_HALFWIDTH*M, SLOPE_HALFWIDTH*M),
              window_slope(t, a3, tend - SLOPE_HALFWIDTH*M, SLOPE_HALFWIDTH*M)]
        part, factor = abs(-rf.p - sl[1]) < abs(-rf.p - sl[2]) || isnan(sl[2]) ? (lin, 0.02) : (cub, 50.0)
        ta = rf.anchor === :early ? min(2EARLY_ANCHOR*M, tend) : tend
        ia = clamp(searchsortedfirst(t, ta), 1, length(t))
        tg = exp.(range(log(max(2EARLY_ANCHOR*M/1.5, 0.2tend)), log(tend), length=50))
        lines!(ax, tg ./ M, factor .* abs(part[ia]) .* (t[ia] ./ tg).^rf.p; color=TXT2, linestyle=:dash,
               linewidth=1.5, label=@sprintf("%s (×%g, anchored at t/M₀ = %.0f)", rf.label, factor, t[ia]/M))
    end
    xlims!(ax, 0.95*t[k50[1]]/M, 1.05*tend/M); ax.xticks = log_ticks(0.95*t[k50[1]]/M, 1.05*tend/M)
    axislegend(ax, position=:lb)
    push!(paths, joinpath(out, "amplitude_scan_fig2_linear_cubic_split.png")); save(paths[end], fig)

    # 3. Local slopes of a1 and a3.
    fig = Figure(size=(1150, 700), fontsize=17)
    ax = Axis(fig[1, 1], xlabel="t / M₀ (centre of a $(Int(2SLOPE_HALFWIDTH)) M₀ window)",
              ylabel="local slope d ln|·| / d ln t", title="Local power-law slopes of the linear and cubic parts\n" * sub,
              titlealign=:left)
    cs = collect(250M:5M:(tend - SLOPE_HALFWIDTH*M))
    if !isempty(cs)
        h = SLOPE_HALFWIDTH*M
        lines!(ax, cs ./ M, [window_slope(t, a3, c, h) for c in cs]; color=orange, linewidth=2.5, label="cubic part a₃")
        lines!(ax, cs ./ M, [window_slope(t, a1, c, h) for c in cs]; color=blue, linewidth=2.5,
               label=nterms == 3 ? "linear part a₁ (fit with ε⁴ term)" : "linear part a₁")
        C2 === nothing || lines!(ax, cs ./ M, [window_slope(t, C2[:, 1], c, h) for c in cs]; color=light,
                                 linewidth=2, linestyle=:dash, label="linear part a₁ (fit without ε⁴ term)")
    end
    for rf in tail_references(D)
        hlines!(ax, [-rf.p]; color=TXT2, linestyle=:dot, linewidth=1.2)
    end
    axislegend(ax, position=:lc)
    push!(paths, joinpath(out, "amplitude_scan_fig3_local_slopes.png")); save(paths[end], fig)

    println("Amplitude scan at ", observer, " over ε = ", join([@sprintf("%g", e) for e in eps], ", "),
            @sprintf(": split misfit ≤ %.2e of the local envelope after t = 100 M0", misfit))
    println(@sprintf("  φ/ε ratio of consecutive runs at t = %g M0: ", t[end]/M),
            join([@sprintf("%.3f", r) for r in ratios], ", "), "  ((ε'/ε)² = ",
            join([@sprintf("%.3f", e) for e in expect], ", "), ")")
    if !isempty(cs)
        for (c1, c2) in ((300, 400), (400, 500), (500, 600), (700, 800), (900, 1000))
            c2*M <= tend || continue
            @printf("  slopes on t in [%d, %d]: a1 %.3f, a3 %.3f\n", c1, c2,
                    window_slope(t, a1, (c1 + c2)*M/2, (c2 - c1)*M/2), window_slope(t, a3, (c1 + c2)*M/2, (c2 - c1)*M/2))
        end
    end
    println("Saved: ", csv)
    foreach(p -> println("Saved: ", p), paths)
    return paths
end

end # module AmplitudeScan
