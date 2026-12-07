# Run a plotting script of scripts/ in a separate Julia process with the viz/
# environment, so GLMakie is never loaded into the core environment.
"""
    render_in_viz(script_name, run_dir)

Run scripts/<script_name> on `run_dir` with `--project=viz`. A failure (e.g.
viz/ not instantiated, no OpenGL) is reported, not thrown: the data are
already saved.
"""
function render_in_viz(script_name::AbstractString, run_dir::AbstractString)
    root = normpath(joinpath(@__DIR__, ".."))
    script = joinpath(root, "scripts", script_name)
    cmd = `$(Base.julia_cmd()) --project=$(joinpath(root, "viz")) $script $run_dir`
    println("Rendering with $script_name in the viz environment (GLMakie start-up takes a while)...")
    try
        run(cmd)
    catch
        # The child process has already printed its own error above.
        println("Plot failed; the data are saved. If viz/ is not set up yet, see\n",
                "README section 2, then retry with:\n",
                "  julia --project=viz scripts/$script_name ", run_dir)
    end
    return nothing
end
