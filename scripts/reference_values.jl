# Reference values and run-file readers shared by the analysis and plotting
# scripts, by spacetime dimension D: the scalar l = 0 fundamental QNM, the
# late-time tail exponents, the default fit windows, and readers for
# config.toml and the phi_J<J>.csv / phi_r<r>.csv waveform files.
# Uses only Base and Printf, so the standalone viz scripts can include it too:
#   isdefined(@__MODULE__, :ReferenceValues) || include(joinpath(@__DIR__, "reference_values.jl"))
#   using .ReferenceValues
module ReferenceValues
using Printf

export run_config_value, run_dimension, run_summary, qnm_reference, qnm_search_box,
       qnm_coarse_box, tail_references, parse_slopes, superscript, EARLY_ANCHOR,
       default_tail_tmin, default_ringdown_window, default_qnm_windows,
       Waveform, read_waveforms, observer_label, observer_name, log_plot_window, log_ticks,
       decade_ticks

# ---------------------------------------------------------------------------
# Scalar l = 0 fundamental quasinormal mode, ω = ω_R - iΓ for exp(-iωt), in
# units of the horizon mass M = r_h/2 (the solver's M_h = J_h/2; at t = 0
# r_h = 2 M0 in every D, so M = M0 up to the tiny growth of the hole):
#   D = 4  Schwarzschild:  M ω = 0.110455 - 0.104896 i.
#   D = 6  Tangherlini:    M ω = 0.4447199 - 0.2665494 i, i.e. r_h ω =
#          0.8894397 - 0.5330988 i, from a Chebyshev spectral calculation in
#          ingoing Eddington–Finkelstein coordinates (σ = r_h/r), confirmed by a
#          linear time-domain evolution (r_h ω = 0.8893 - 0.5335 i). The 5+1
#          Float128 run (r0 = 10, observer r = 30) gives 0.44473 - 0.26669 i on
#          75–125 M0 after subtracting the fitted t⁻⁶ + t⁻¹⁰ tail.
# Other dimensions have no tabulated value: the QNM scripts then stop.
const QNM_L0 = Dict(4 => (0.110455, 0.104896), 6 => (0.4447199, 0.2665494))

"""
    qnm_reference(D) -> NamedTuple or nothing

The scalar l = 0 fundamental mode for dimension D as (omegaM, gammaM, name,
label), in units of the horizon mass; `nothing` if D is not tabulated.
"""
function qnm_reference(D::Integer)
    haskey(QNM_L0, D) || return nothing
    wR, G = QNM_L0[D]
    name = D == 4 ? "Schwarzschild" : "Tangherlini D = $D"
    return (omegaM=wR, gammaM=G, name=name,
            label=@sprintf("%s l = 0: M ω = %.6f − %.6f i", name, wR, G))
end

"""
Search box (γM_min, γM_max, ωM_min, ωM_max) of `MMIEF.fit_qnm_tail` around the
reference mode `ref`; for D = 4 it is the original [0.03, 0.25]².
"""
qnm_search_box(ref) = (0.29ref.gammaM, 2.4ref.gammaM, 0.27ref.omegaM, 2.3ref.omegaM)

"""
Narrower coarse box for `MMIEF.fit_qnm` (the `box` keyword); for D = 4 it is
the original (0.045, 0.16, 0.055, 0.18).
"""
qnm_coarse_box(ref) = (0.43ref.gammaM, 1.53ref.gammaM, 0.5ref.omegaM, 1.63ref.omegaM)

# ---------------------------------------------------------------------------
# Late-time tails φ ∝ t^-p at a fixed radius, shown as reference lines.
# Linear theory, l = 0: p = 3 in D = 4 (Price); p = 3D - 8 in even D > 4
# (Cardoso, Yoshida, Dias, Lemos 2003, hep-th/0307122), so p = 10 in D = 6.
# In D = 6 the amplitude scan of the 5+1 run (ε = 2.5e-5 … 4e-4, Float128)
# showed that the tail actually seen at ε = 1e-4 after t ≈ 190 M0 is the
# nonlinear part ∝ ε³, which decays as t⁻⁶ (fitted exponent 6.00); the part
# ∝ ε decays as t⁻¹⁰.
# anchor: :early = the line passes through |φ| at t = EARLY_ANCHOR (where the
# linear tail still matters), :late = through the last boundary-free sample.
const EARLY_ANCHOR = 150.0

"""
    tail_references(D) -> Vector of (p, label, anchor)

Reference tail exponents for dimension D (see the comment above), sorted by p.
Empty for odd D (no tabulated value).
"""
function tail_references(D::Integer)
    D == 4 && return [(p=3.0, label="t⁻³ linear (Price, l = 0)", anchor=:late)]
    D == 6 && return [(p=6.0, label="t⁻⁶ nonlinear, ∝ ε³ (amplitude scan)", anchor=:late),
                      (p=10.0, label="t⁻¹⁰ linear, p = 3D − 8", anchor=:early)]
    if iseven(D) && D > 4
        p = 3D - 8
        return [(p=Float64(p), label="t" * superscript(-p) * " linear, p = 3D − 8", anchor=:late)]
    end
    return NamedTuple{(:p, :label, :anchor),Tuple{Float64,String,Symbol}}[]
end

"""
    parse_slopes(text) -> Vector of (p, label, anchor)

Reference lines from a command-line list "p@t,…", e.g. "10@150,9@150,6@end":
exponent p, anchored at t (in M0) or at the end ("end").
"""
function parse_slopes(text::AbstractString)
    out = NamedTuple{(:p, :label, :anchor),Tuple{Float64,String,Any}}[]
    for item in split(text, ',')
        item = strip(item)
        isempty(item) && continue
        parts = split(item, '@')
        length(parts) == 2 || error("Reference slope \"$item\": use p@t or p@end")
        p = parse(Float64, parts[1])
        a = strip(parts[2]) == "end" ? :late : parse(Float64, parts[2])
        pl = isinteger(p) ? superscript(-Int(p)) : "^-" * @sprintf("%g", p)
        push!(out, (p=p, label="t" * pl, anchor=a))
    end
    return out
end

"""Unicode superscript of an integer, e.g. superscript(-10) == "⁻¹⁰"."""
function superscript(n::Integer)
    digits = Dict('0'=>'⁰','1'=>'¹','2'=>'²','3'=>'³','4'=>'⁴','5'=>'⁵',
                  '6'=>'⁶','7'=>'⁷','8'=>'⁸','9'=>'⁹','-'=>'⁻')
    return join(digits[c] for c in string(n))
end

# ---------------------------------------------------------------------------
# Default windows, in units of M0, at the observer J = r = 30 M0. In D = 6
# the ringdown at r = 30 lasts until t ≈ 130 and φ keeps one sign after
# t ≈ 140; the windows below are the ones used for the 5+1 analysis.
default_tail_tmin(D::Integer) = D == 6 ? 300.0 : 150.0
default_ringdown_window(D::Integer) = D == 6 ? (75.0, 125.0) : (90.0, 160.0)
"""Windows of the raw single-mode fits of check_qnm_vs_theory.jl (no tail term)."""
default_qnm_windows(D::Integer) = D == 6 ?
    ((50.0, 90.0), (55.0, 95.0), (60.0, 100.0), (65.0, 105.0), (70.0, 110.0)) :
    ((35.0, 80.0), (40.0, 90.0), (45.0, 100.0), (50.0, 110.0), (55.0, 120.0))

# ---------------------------------------------------------------------------
# Run files.

"""
    run_config_value(run_dir, key, default) -> value

`key` from config.toml of a saved run: a number, a quoted string or a list of
numbers, read without the TOML package (so the viz environment needs nothing
extra); `default` if the key or the file is missing.
"""
function run_config_value(run_dir::AbstractString, key::AbstractString, default)
    path = joinpath(run_dir, "config.toml")
    isfile(path) || return default
    for line in eachline(path)
        pair = split(split(line, '#'; limit=2)[1], '='; limit=2)
        (length(pair) == 2 && strip(pair[1]) == key) || continue
        v = strip(pair[2])
        if startswith(v, '"')
            return strip(v, '"')
        elseif startswith(v, '[')
            inner = strip(v[2:end-1])
            return isempty(inner) ? Float64[] : [parse(Float64, strip(x)) for x in split(inner, ',')]
        elseif v in ("true", "false")
            return v == "true"
        else
            x = tryparse(Int, v)
            return x === nothing ? parse(Float64, v) : x
        end
    end
    return default
end

"""Spacetime dimension of a saved run (4 for runs saved before the D-dimensional port)."""
run_dimension(run_dir::AbstractString) = Int(run_config_value(run_dir, "dimension", 4))

"""One-line description of a run for plot titles, e.g. "D = 6 · ε = 0.0001 · r₀ = 10 M₀ · …"."""
function run_summary(run_dir::AbstractString)
    M0 = Float64(run_config_value(run_dir, "M0", 1.0))
    v(key) = Float64(run_config_value(run_dir, key, NaN))
    return @sprintf("D = %d · ε = %g · r₀ = %g M₀ · dr = %g · rmax = %g M₀ · %s",
                    run_dimension(run_dir), v("pulse_amplitude"), v("pulse_r0")/M0,
                    v("dr")/M0, v("rmax")/M0, run_config_value(run_dir, "precision", "Float64"))
end

"""
A saved waveform: `kind` :J (fixed areal radius, phi_J<J>.csv) or :r (fixed
grid coordinate, phi_r<r>.csv), its radius (absolute), coordinate time t and φ.
"""
struct Waveform
    kind::Symbol
    radius::Float64
    t::Vector{Float64}
    phi::Vector{Float64}
end

"""File-name label of an observer: "J30", "r30", "r12.25"."""
observer_label(kind::Symbol, radius::Real) = @sprintf("%s%g", kind, radius)
observer_label(w::Waveform) = observer_label(w.kind, w.radius)
"""Plot label of an observer, e.g. "r = 30 M₀" (radius divided by M0)."""
observer_name(kind::Symbol, radius::Real, M0::Real=1.0) = @sprintf("%s = %g M₀", kind, radius/M0)
observer_name(w::Waveform, M0::Real=1.0) = observer_name(w.kind, w.radius, M0)

"""
    read_waveforms(run_dir) -> Vector{Waveform}

Every phi_J<J>.csv and phi_r<r>.csv of a run (header `t,phi`, coordinate time
t), J observers first, each kind sorted by radius.
"""
function read_waveforms(run_dir::AbstractString)
    out = Waveform[]
    for name in readdir(run_dir)
        m = match(r"^phi_([Jr])([-+.0-9eE]+)\.csv$", name)
        m === nothing && continue
        lines = readlines(joinpath(run_dir, name))
        strip(lines[1]) == "t,phi" || error("Unexpected header in $name")
        rows = [parse.(Float64, split(l, ',')) for l in lines[2:end] if !isempty(strip(l))]
        push!(out, Waveform(Symbol(m.captures[1]), parse(Float64, m.captures[2]),
                            [r[1] for r in rows], [r[2] for r in rows]))
    end
    isempty(out) && error("No phi_J<J>.csv or phi_r<r>.csv files in $run_dir")
    return sort(out; by=w -> (w.kind == :J ? 0 : 1, w.radius))
end

# ---------------------------------------------------------------------------
# Log-axis limits for waveforms. Before the pulse arrives, φ at an observer is
# the exponentially small Gaussian tail of the initial data (|φ| down to
# 1e-45 at r = 30); on a log axis it would take most of the range.

"""
    log_plot_window(t, phi; margin=3.0) -> (tlo, ylo)

Lower limits for |φ| on a log axis: `ylo` is the smallest nonzero |φ| from
the peak of |φ| to the end, divided by `margin` (so the whole tail is shown),
and `tlo` the first time with |φ| >= ylo (at least the first t > 0).
"""
function log_plot_window(t::AbstractVector{<:Real}, phi::AbstractVector{<:Real}; margin::Real=3.0)
    a = abs.(Float64.(phi))
    ip = argmax(a)
    late = filter(>(0), a[ip:end])
    ylo = isempty(late) ? a[ip]*1e-12 : minimum(late)/margin
    i0 = something(findfirst(i -> t[i] > 0 && a[i] >= ylo, eachindex(t)),
                   something(findfirst(>(0), t), 1))
    return Float64(t[i0]), ylo
end

"""
    log_ticks(lo, hi) -> (values, labels)

Ticks for a log time axis with plain-number labels: 1, 2, 5 × 10^k inside
[lo, hi] (only 10^k when that gives more than eight ticks). Makie's default
log ticks show fractional exponents (10^1.2) on ranges shorter than a few decades.
"""
function log_ticks(lo::Real, hi::Real)
    lo > 0 && hi > lo || return (Float64[], String[])
    cands = Float64[]; decades = Float64[]
    for k in floor(Int, log10(lo)):ceil(Int, log10(hi)), m in (1, 2, 5)
        v = m*10.0^k
        lo <= v <= hi || continue
        push!(cands, v)
        m == 1 && push!(decades, v)
    end
    length(cands) > 8 && (cands = decades)
    length(cands) < 2 && (cands = [lo, sqrt(lo*hi), hi])    # less than a factor 2
    labels = [v >= 1 && isinteger(round(v; sigdigits=3)) ? @sprintf("%d", round(Int, v)) :
              @sprintf("%.3g", v) for v in cands]
    return cands, labels
end

"""
    decade_ticks(lo, hi; maxticks=7) -> (values, labels)

Ticks 10^k (labels "10⁻⁵") for a log |φ| axis over [lo, hi], every
`step` decades with the smallest step that gives at most `maxticks` ticks.
"""
function decade_ticks(lo::Real, hi::Real; maxticks::Int=7)
    (lo > 0 && hi > lo) || return (Float64[], String[])
    k1, k2 = ceil(Int, log10(lo)), floor(Int, log10(hi))
    k2 >= k1 || return ([Float64(lo), Float64(hi)], [@sprintf("%.1e", lo), @sprintf("%.1e", hi)])
    step = max(1, cld(k2 - k1 + 1, maxticks))
    ks = [k for k in k1:k2 if mod(k, step) == 0]
    isempty(ks) && (ks = [k1])
    return 10.0 .^ ks, ["10" * superscript(k) for k in ks]
end

end # module ReferenceValues
