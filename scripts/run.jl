# Run the MMIEF Einstein–Klein–Gordon solver with the parameters of a text file:
#   julia --project=. scripts/run.jl params/example.toml
#   julia --project=. scripts/run.jl my_run.toml --plot     # also render tail_loglog.png
# REPL: include("scripts/run.jl"); run_file("params/example.toml")
# The file format is described in params/example.toml and SETTINGS.md.
# Output: results/<name>/ with the standard run files (config.toml,
# metadata.toml, diagnostics.csv, observers.csv, snapshots.csv,
# final_state.csv), one phi_J<J>.csv or phi_r<r>.csv with (t, phi) per
# observer, and
# parameters.toml, a copy of the parameter file.
using MMIEF
using Printf
include(joinpath(@__DIR__, "render_in_viz.jl"))

"""
    run_file(path; plot=nothing) -> RunData

Read the parameter file `path`, run the solver and save the results in
results/<name>/. `plot` overrides the file's `output.plot`. If the folder
exists, the run files are overwritten; other files in it are kept.
"""
function run_file(path::AbstractString; plot::Union{Nothing,Bool}=nothing)
    p, name, plot_file = read_parameters(path)
    plot = something(plot, plot_file)
    outdir = normpath(joinpath(@__DIR__, "..", "results", name))
    N = round(Int, (p.rmax - 2*p.M0)/p.dr) + 1
    @printf("Run %s from %s  (D = %d, i.e. %d+1)\n", name, path, p.dimension, p.dimension-1)
    @printf("  pulse: amplitude %g, r0 = %g, sigma = %g;  M0 = %g\n",
            p.pulse_amplitude, p.pulse_r0/p.M0, p.pulse_sigma/p.M0, p.M0)
    @printf("  grid: dr = %g, rmax = %g, N = %d;  tmax = %g, cfl = %g\n",
            p.dr/p.M0, p.rmax/p.M0, N, p.tmax/p.M0, p.cfl)
    @printf("  observers: J = [%s], r = [%s]\n",
            join([@sprintf("%g", J/p.M0) for J in p.observers], ", "),
            join([@sprintf("%g", x/p.M0) for x in p.observers_r], ", "))
    warn_outer_boundary(p)
    warn_cutoff(p)
    isdir(outdir) && println("  overwriting the run files in existing ", outdir)
    # MMIEF_STREAM=1: print each waveform sample to stdout while the run is
    # going (used by the GitHub workflow, so a timed-out job keeps its data).
    stream = get(ENV, "MMIEF_STREAM", "0") == "1" ? stdout : nothing
    if stream !== nothing
        println("SAMPLE columns: t,f,",
                join([@sprintf("phi_J%g", J/p.M0) for J in p.observers], ","),
                isempty(p.observers_r) ? "" : ",",
                join([@sprintf("phi_r%g", x/p.M0) for x in p.observers_r], ","))
    end
    # Long runs in pieces: MMIEF_WALL_LIMIT (seconds) + MMIEF_CHECKPOINT (path)
    # stop the run and write a checkpoint; MMIEF_RESUME (path) continues one.
    wall_limit = parse(Float64, get(ENV, "MMIEF_WALL_LIMIT", "Inf"))
    checkpoint = get(ENV, "MMIEF_CHECKPOINT", "")
    resume = get(ENV, "MMIEF_RESUME", "")
    isfile(checkpoint) && rm(checkpoint)
    data = run_evolution(p; stream=stream, wall_limit=wall_limit,
                         checkpoint=isempty(checkpoint) ? nothing : checkpoint,
                         resume=isempty(resume) ? nothing : resume)
    saved = save_run(data, outdir)
    cp(path, joinpath(saved, "parameters.toml"); force=true)
    println("Saved run: ", saved)
    for J in p.observers
        println("Saved (t, phi) at J = $(J/p.M0): ", joinpath(saved, waveform_filename(J)))
    end
    for x in p.observers_r
        println("Saved (t, phi) at r = $(x/p.M0): ", joinpath(saved, waveform_filename_r(x)))
    end
    plot && render_in_viz("render_tail.jl", saved)
    return data
end

function main(args::Vector{String}=ARGS)
    files = filter(a -> !startswith(a, "--"), args)
    flags = filter(a -> startswith(a, "--"), args)
    if isempty(files) || "--help" in flags || "-h" in args
        println("Usage: julia --project=. scripts/run.jl PARAMETERS.toml [--plot]\n",
                "Example parameter file with every key explained: params/example.toml")
        return nothing
    end
    all(in(("--plot",)), flags) || error("Unknown option in $(join(flags, " ")); see --help")
    length(files) == 1 || error("Give exactly one parameter file")
    return run_file(only(files); plot=("--plot" in flags ? true : nothing))
end

# Run only when executed as a script, not when include()d from the REPL.
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main(ARGS)
end
