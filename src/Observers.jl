# Waveform extraction at fixed physical areal radius. Because J = r + f(t), an
# observer at fixed J_obs sits at the moving grid coordinate r_obs(t) = J_obs - f(t).
module Observers
using Printf
using ..Types: Config, IFIELD
using ..Geometry: fdot_horizon
export sample_fixed_J, sample_fixed_r
"""Cubic Lagrange interpolation at fixed physical areal radius J_obs.

A fixed-J observer must remain outside the horizon and within the shifted
physical grid. If not, throw an error with the actual geometry and time;
silently clamping the interpolation point would produce a false waveform.
"""
function sample_fixed_J(u::AbstractMatrix{T}, r::AbstractVector, f::Real,
                        J_obs::Real, p::Config; time::Real=NaN) where {T}
    x = J_obs-f    # grid coordinate of the observer at this time
    if !(isfinite(x) && r[1] <= x <= r[end])
        fd = isfinite(f) ? Float64(fdot_horizon(u,f,p)) : NaN
        f = Float64(f); x = Float64(x); time = Float64(time)
        error(@sprintf("""
        Fixed-J observer is outside the computational grid at t/M0=%.9g.
        Requested J_obs/M0=%.9g; f/M0=%.9g; observer coordinate r_obs/M0=%.9g.
        Coordinate grid r/M0=[%.9g, %.9g]; physical J/M0=[%.9g, %.9g].
        Horizon mass M_h/M0=%.9g; fdot=%.9g; initial pulse amplitude=%.9g.
        If J_obs <= J_h, the observer is inside/at the tracked horizon.
        For a weak pulse this suggests numerical instability; inspect the
        mass-budget diagnostic, lower the CFL number, and test --vacuum.
        """, time/p.M0, J_obs/p.M0, f/p.M0, x/p.M0,
        Float64(r[1])/p.M0, Float64(r[end])/p.M0, (r[1]+f)/p.M0, (r[end]+f)/p.M0,
        (r[1]+f)/(2*p.M0), fd, p.pulse_amplitude))
    end
    n = length(r)
    # Four-point stencil i0..i0+3 with x between its 2nd and 3rd points.
    # Near the grid edges the *stencil* is shifted inward (off-centred);
    # the sample point x itself is never moved.
    i0 = clamp(floor(Int,(x-r[1])/p.dr),1,n-3)
    i0 = max(1,i0)  # 4-point stencil i0:i0+3
    # Lagrange form: φ(x) = Σ_j φ_j Π_{k≠j} (x - r_k)/(r_j - r_k).
    val = zero(T)
    @inbounds for j in i0:i0+3
        w = one(T)
        for k in i0:i0+3
            if k != j
                w *= (x-r[k])/(r[j]-r[k])
            end
        end
        val += w*u[j,IFIELD]
    end
    return val
end


"""φ at the fixed grid coordinate `r_obs` (not a fixed areal radius: there
J = r_obs + f(t) grows with the hole). Exact grid-point value when `r_obs` is a
grid point, cubic Lagrange interpolation otherwise."""
sample_fixed_r(u::AbstractMatrix, r::AbstractVector, r_obs::Real, p::Config) =
    sample_fixed_J(u, r, 0, r_obs, p)

end # module Observers
