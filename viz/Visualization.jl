# GLMakie front end, loaded only in the separate viz/ environment so the core
# MMIEF package never depends on GLMakie. Scripts include this file at top level
# (not inside a function) to avoid Julia world-age errors.
module MMIEFVisualization
using MMIEF
using GLMakie
# D-dependent reference QNM and tail exponents, shared with scripts/.
include(joinpath(@__DIR__, "..", "scripts", "reference_values.jl"))
include("Dashboard.jl")
include("PulseMovie.jl")
include("AmplitudeScan.jl")
using .Dashboard: make_dashboard
using .PulseMovie: make_pulse_movie
using .AmplitudeScan: make_amplitude_scan
export make_dashboard, make_pulse_movie, make_amplitude_scan
end # module MMIEFVisualization
