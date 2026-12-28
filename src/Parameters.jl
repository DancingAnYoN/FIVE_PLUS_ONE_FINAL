# Run parameters from a TOML text file (see params/example.toml and SETTINGS.md).
#
# The file has one table per topic; every key is optional and a missing key
# takes the `Config` default. Unknown tables or keys are errors, so a typo
# cannot be silently ignored. Lengths and times are in units of M0.
module Parameters
using Printf, TOML
using ..Types: Config
using ..Grid: check_config
using ..DataOutput: waveform_filename, waveform_filename_r
export read_parameters, warn_outer_boundary, warn_cutoff

# Table => keys allowed in it. Except where noted, a key is the `Config` field
# of the same name (see src/Types.jl).
const SECTIONS = Dict(
    "output"       => ("name", "plot"),
    "physics"      => ("dimension",),
    "initial_data" => ("M0", "pulse_amplitude", "pulse_r0", "pulse_sigma",
                       "cutoff", "cutoff_start", "cutoff_end", "kr_ansatz"),
    "grid"         => ("dr", "rmax"),
    "time"         => ("tmax", "cfl", "output_dt", "snapshot_dt", "fixed_dt", "profile_dt"),
    "observers"    => ("J", "r", "profile_dr", "profile_rmax"),              # Config fields `observers`, `observers_r`
    "numerics"     => ("ko_strength", "ko_horizon", "phi_constraint_speed",
                       "profile_stride", "precision"),
)

# rmax = "auto": the outer boundary sits at least this far beyond tmax + max(J, r),
# and never closer than AUTO_MIN_RMAX (keeps a pulse near the hole far from the
# boundary). Both in units of M0.
const AUTO_MARGIN = 10.0
const AUTO_MIN_RMAX = 70.0

"""
    read_parameters(path) -> (p::Config, name::String, plot::Bool)

Read a parameter file. Lengths and times are given in units of M0 and scaled
by `M0` (every key except `dimension`, `M0`, `pulse_amplitude`, `cfl`, `ko_strength`,
`ko_horizon`, `phi_constraint_speed`, `profile_stride`). A missing key takes the `Config` default (the reference run:
Float128, r0 = 10, dr = 0.125, rmax = 1060, tmax = 1000, J = r = 30). Automatic values:

- `grid.rmax = "auto"` (only when set): the smallest grid-aligned
  r_max >= max(tmax + max(J, r) + 10, 70), so no outer-boundary signal can reach
  an observer before tmax;
- `time.snapshot_dt` (missing or "auto"): max(2, ceil(tmax/300)), at most about
  300 snapshots;
- `numerics.profile_stride` (missing or "auto"): max(4, ceil(N/1000)), about
  1000 points each.

`name` (the output folder under results/) defaults to the file name without
`.toml`; `plot` defaults to false.
"""
function read_parameters(path::AbstractString)
    raw = TOML.parsefile(path)
    flat = Dict{String,Any}()
    for (section, table) in raw
        haskey(SECTIONS, section) ||
            error("$path: unknown table [$section]; allowed: $(join(sort(collect(keys(SECTIONS))), ", "))")
        table isa AbstractDict || error("$path: \"$section\" must be a table [$section]")
        for (key, value) in table
            key in SECTIONS[section] ||
                error("$path: unknown key \"$key\" in [$section]; allowed: $(join(SECTIONS[section], ", "))")
            flat[key] = value
        end
    end
    name = String(get(flat, "name", splitext(basename(path))[1]))
    plot = get(flat, "plot", false)::Bool
    return build_config(flat, path), name, plot
end

# Missing or "auto".
isauto(flat, key) = (x = get(flat, key, "auto"); x isa AbstractString && x == "auto")

function number(flat, key, default, path)
    x = get(flat, key, default)
    x isa Real && !(x isa Bool) || error("$path: \"$key\" must be a number, got $(repr(x))")
    return Float64(x)
end

function build_config(flat::Dict{String,Any}, path::AbstractString)
    d = Config()   # defaults
    dimension = get(flat, "dimension", d.dimension)
    (dimension isa Integer && !(dimension isa Bool) && dimension >= 4) ||
        error("$path: \"dimension\" must be an integer >= 4 (6 for the 5+1 system), got $(repr(dimension))")
    M0 = number(flat, "M0", d.M0, path)
    len(key, default) = M0 * number(flat, key, default/d.M0, path)   # lengths, times in M0
    radii(key, default) = (x = get(flat, key, default); x isa Real ? [x] : x)
    J, R = radii("J", d.observers ./ d.M0), radii("r", d.observers_r ./ d.M0)
    for (key, x) in (("J", J), ("r", R))
        (x isa AbstractVector && all(v -> v isa Real, x)) ||
            error("$path: observers.$key must be a number or a list of numbers")
    end
    isempty(J) && isempty(R) && error("$path: give at least one observer, J or r")
    observers = M0 .* Float64.(J)
    observers_r = M0 .* Float64.(R)
    tmax = len("tmax", d.tmax)
    dr = len("dr", d.dr)
    rh = 2*M0
    rmax = if get(flat, "rmax", nothing) == "auto"
        target = M0*max(tmax/M0 + maximum([J; R]) + AUTO_MARGIN, AUTO_MIN_RMAX)
        rh + dr*ceil((target - rh)/dr - 1e-9)        # (rmax - 2M0)/dr is an integer
    else
        len("rmax", d.rmax)
    end
    N = round(Int, (rmax - rh)/dr) + 1
    snapshot_dt = isauto(flat, "snapshot_dt") ?
        M0*max(2.0, ceil(tmax/M0/300)) : len("snapshot_dt", d.snapshot_dt)
    profile_stride = isauto(flat, "profile_stride") ?
        max(4, cld(N, 1000)) : flat["profile_stride"]
    profile_stride isa Integer || error("$path: \"profile_stride\" must be an integer or \"auto\"")
    cutoff = get(flat, "cutoff", d.cutoff)
    cutoff isa Bool || error("$path: \"cutoff\" must be true or false")
    kr_ansatz = get(flat, "kr_ansatz", d.kr_ansatz)
    kr_ansatz isa AbstractString || error("$path: \"kr_ansatz\" must be a string")
    fixed_dt = get(flat, "fixed_dt", d.fixed_dt)
    fixed_dt isa Bool || error("$path: \"fixed_dt\" must be true or false")
    precision = get(flat, "precision", d.precision)
    precision isa AbstractString || error("$path: \"precision\" must be \"Float64\" or \"Float128\"")
    p = Config(dimension=Int(dimension), M0=M0, rmax=rmax, dr=dr,
               cfl=number(flat, "cfl", d.cfl, path), tmax=tmax,
               pulse_r0=len("pulse_r0", d.pulse_r0),
               pulse_sigma=len("pulse_sigma", d.pulse_sigma),
               pulse_amplitude=number(flat, "pulse_amplitude", d.pulse_amplitude, path),
               cutoff_start=len("cutoff_start", d.cutoff_start),
               cutoff_end=len("cutoff_end", d.cutoff_end), cutoff=cutoff,
               kr_ansatz=String(kr_ansatz), precision=String(precision),
               ko_strength=number(flat, "ko_strength", d.ko_strength, path),
               ko_horizon=number(flat, "ko_horizon", d.ko_horizon, path),
               phi_constraint_speed=number(flat, "phi_constraint_speed", d.phi_constraint_speed, path),
               output_dt=len("output_dt", d.output_dt), fixed_dt=fixed_dt,
               profile_dt=len("profile_dt", d.profile_dt), profile_dr=len("profile_dr", d.profile_dr),
               profile_rmax=len("profile_rmax", d.profile_rmax),
               snapshot_dt=snapshot_dt, profile_stride=Int(profile_stride),
               observers=observers, observers_r=observers_r)
    check_config(p)
    allunique(observers) || error("$path: observer radii J must be distinct")
    allunique(observers_r) || error("$path: observer radii r must be distinct")
    allunique(waveform_filename.(observers)) && allunique(waveform_filename_r.(observers_r)) ||
        error("$path: observer radii are too close: they share a phi_J<J>.csv or phi_r<r>.csv file name")
    return p
end

"""
Warn when the optional C∞ cutoff overlaps the Gaussian pulse.

The cutoff χ is not analytic: its Fourier spectrum falls off only like
exp(-c√(k w)), so where it multiplies a non-negligible part of the pulse it
adds high-frequency content that the grid cannot resolve. In D = 6, where the
physical late-time signal is very small, this content dominates after the
ringdown (sign flips at the output cadence). Warn if the Gaussian at
cutoff_end exceeds 1e-12 of its peak.
"""
function warn_cutoff(p::Config)
    p.cutoff || return nothing
    g = exp(-((p.cutoff_end - p.pulse_r0)/p.pulse_sigma)^2)
    if g > 1e-12
        @printf("""
        WARNING: the cutoff (%g to %g M0) cuts into the pulse (r0 = %g, sigma = %g M0):
                 the Gaussian there is %.1e of its peak. The cutoff then injects
                 unresolved high-frequency noise. Use cutoff = false or move the cutoff.
        """, p.cutoff_start/p.M0, p.cutoff_end/p.M0, p.pulse_r0/p.M0, p.pulse_sigma/p.M0, g)
    end
    return nothing
end

"""
Warn when an observer can see the outer boundary before t_max.

In this gauge (α = a(1-β)) the ingoing scalar characteristic has coordinate
speed exactly 1. B is carried inward more slowly; on the vacuum
background its speed is 1 - β(1-β) <= 1. a and A are reconstructed from the
horizon outward, and ḟ uses horizon data only. The observer's grid point
r_obs = J - f(t) moves only inward (f >= 0). Hence, for the continuum
equations, nothing from the outer boundary r = rmax reaches J before
t = rmax - J. Below that time φ(t, J) cannot contain boundary reflections. This
is a sufficient condition, not an estimate of the reflection amplitude.
"""
function warn_outer_boundary(p::Config)
    for J in [p.observers; p.observers_r]   # a fixed r_obs is as far from rmax as J = r_obs at f = 0
        t_causal = p.rmax - J
        if p.tmax > t_causal
            @printf("""
            WARNING: tmax/M0 = %g exceeds (rmax - J)/M0 = %g for the observer at J/M0 = %g.
                     From t/M0 = %g on, phi(t,J) is causally connected to the outer
                     boundary at rmax/M0 = %g and may contain boundary reflections.
                     Use rmax = "auto" or a larger rmax before using the late-time data.
            """, p.tmax/p.M0, t_causal/p.M0, J/p.M0, t_causal/p.M0, p.rmax/p.M0)
        end
    end
end

end # module Parameters
