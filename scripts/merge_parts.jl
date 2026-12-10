# Join the pieces of a long run (.github/workflows/run_long.yml: results-part1,
# results-part2, ... artifacts, each holding the run folder for its own time
# span) into one run folder that every analysis and plotting script can read.
#   julia scripts/merge_parts.jl results/<name> part1/<name> part2/<name> [part3/<name> ...]
# The parts must be given in time order. Every time-series CSV (phi_J*.csv,
# phi_r*.csv, observers.csv, diagnostics.csv, snapshots.csv) is concatenated;
# rows of a later part at times not after the last time of the earlier parts
# (the sample at the checkpoint time, written by both) are dropped. config.toml,
# metadata.toml and parameters.toml are taken from the first part, and
# final_state.csv from the last. Uses only Base (no project needed).

const SERIES_FILES = r"^(phi_[Jr][-+.0-9eE]+|observers|diagnostics|snapshots)\.csv$"

first_time(line::AbstractString) = parse(Float64, first(split(line, ',', limit=2)))

"""
    merge_parts(out, parts) -> out

Write the joined run folder `out` from the part folders `parts` (time order).
"""
function merge_parts(out::AbstractString, parts::Vector{String})
    length(parts) >= 1 || error("Give at least one part folder")
    for d in parts
        isfile(joinpath(d, "config.toml")) || error("$d is not a run folder (no config.toml)")
    end
    abspath(out) in abspath.(parts) && error("The output folder must differ from the parts")
    mkpath(out)
    for name in ("config.toml", "metadata.toml", "parameters.toml")
        src = joinpath(parts[1], name)
        isfile(src) && cp(src, joinpath(out, name); force=true)
    end
    isfile(joinpath(parts[end], "final_state.csv")) &&
        cp(joinpath(parts[end], "final_state.csv"), joinpath(out, "final_state.csv"); force=true)
    names = sort(filter(n -> occursin(SERIES_FILES, n), readdir(parts[1])))
    for name in names
        header = nothing
        tlast = -Inf
        nrows = 0
        open(joinpath(out, name), "w") do io
            for (k, d) in enumerate(parts)
                path = joinpath(d, name)
                isfile(path) || error("$path is missing (part $k)")
                lines = readlines(path)
                isempty(lines) && continue
                if header === nothing
                    header = lines[1]
                    println(io, header)
                elseif lines[1] != header
                    error("$path: header differs from the first part")
                end
                tpart = tlast         # rows must come after the earlier parts
                for line in Iterators.drop(lines, 1)
                    isempty(strip(line)) && continue
                    t = first_time(line)
                    t > tpart || continue
                    println(io, line)
                    tlast = max(tlast, t)
                    nrows += 1
                end
            end
        end
        println("Merged ", name, ": ", nrows, " rows, t up to ", tlast)
    end
    println("Joined ", length(parts), " part(s) into ", abspath(out))
    return out
end

function merge_parts_main(args::Vector{String}=ARGS)
    length(args) >= 2 || error("Usage: julia scripts/merge_parts.jl OUT PART1 [PART2 ...]")
    return merge_parts(args[1], args[2:end])
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    merge_parts_main(ARGS)
end
