# Amplitude-scan figures (viz/AmplitudeScan.jl) for runs that differ only in
# the pulse amplitude ε:
#   julia --project=viz scripts/render_amplitude_scan.jl results/amp0.5x results/example results/amp2x \
#         [--observer r30] [--eps 1e-4] [--out results/amplitude_scan]
# --observer: observer label (default: the first r observer, else the first J
# observer); --eps: amplitude at which the split is shown (default: the middle
# run); --out: output folder (default results/amplitude_scan_<observer>).
# Julia REPL: include("scripts/render_amplitude_scan.jl"); amplitude_scan_main(["results/a", "results/b", "results/c"])
# Writes into the output folder:
#   amplitude_scan_<obs>.csv                    t, φ/ε for every run, a1, a3 [, a5, a1_two_term, a3_two_term]
#   amplitude_scan_fig1_signal_over_eps.png     |φ|/ε of every run (log–log): the scaling with ε
#   amplitude_scan_fig2_linear_cubic_split.png  full signal, linear part a1 ε and cubic part a3 ε³ at --eps,
#                                               with the reference tails of the dimension
#   amplitude_scan_fig3_local_slopes.png        local slopes of a1 and a3 (100 M0 sliding windows)
# Visualization modules are included at top level to avoid world-age issues.
import MMIEF
include(joinpath(@__DIR__, "..", "viz", "Visualization.jl"))
import .MMIEFVisualization

function amplitude_scan_main(args::Vector{String}=ARGS)
    dirs = String[]; observer = nothing; eps_show = nothing; out = nothing
    i = 1
    while i <= length(args)
        a = args[i]
        if a in ("--observer", "--eps", "--out")
            i < length(args) || error("$a needs a value")
            v = args[i+1]
            a == "--observer" ? (observer = v) : a == "--eps" ? (eps_show = parse(Float64, v)) : (out = v)
            i += 2
        else
            push!(dirs, a); i += 1
        end
    end
    length(dirs) >= 2 || error("Usage: render_amplitude_scan.jl <run_dir> <run_dir> ... [--observer r30] [--eps 1e-4] [--out dir]")
    return MMIEFVisualization.make_amplitude_scan(dirs; observer=observer, eps_show=eps_show, out=out)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    amplitude_scan_main(ARGS)
end
