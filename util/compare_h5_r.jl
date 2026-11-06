#!/usr/bin/env julia
# Script: compare_h5_r.jl
# Description: Bit-exact comparison of POET simulation outputs between
#              HDF5 files (.h5) and R files (.qs2, .rds, .qs) using HDF5.jl
#              and RCall.jl.
#
# Usage:
#   julia util/compare_h5_r.jl <hdf5_path> <r_path> [options]
#
# Options:
#   -i, --iteration <N>   Compare only a specific iteration (default: all common)
#   -s, --state <C|T>     State dataframe in R file to compare against (default: C)
#   -v, --verbose         Print details for mismatched values
#   -q, --quiet           Quiet mode: only output summary and return exit code
#   -h, --help            Show this help message

using HDF5
using RCall
using Printf

"""
    init_r_environment()

Ensure R user package libraries (e.g. qs2, qs) are discoverable by RCall.
"""
function init_r_environment()
    R"""
    user_lib <- Sys.getenv("R_LIBS_USER")
    if (nzchar(user_lib) && dir.exists(user_lib)) {
        .libPaths(c(user_lib, .libPaths()))
    } else {
        # Check standard user library directories in home folder
        home_r <- Sys.glob(file.path(Sys.getenv("HOME"), "R", "*", "*"))
        home_r <- home_r[dir.exists(home_r)]
        if (length(home_r) > 0) {
            .libPaths(c(home_r, .libPaths()))
        }
    }
    """
end

"""
Structure containing comparison statistics for a single species field.
"""
struct SpeciesDiff
    name::String
    n_elements::Int
    bit_matches::Int
    max_ulp::Int128
    max_abs_diff::Float64
    max_rel_diff::Float64
    all_bit_identical::Bool
end

"""
Structure containing comparison results for an entire iteration.
"""
struct IterationDiff
    iteration::Int
    species_diffs::Vector{SpeciesDiff}
    all_bit_identical::Bool
end

"""
    read_r_file(filepath::String)

Read an R serialization file (.qs2, .rds, or .qs) using RCall.
"""
function read_r_file(filepath::String)
    norm_path = abspath(filepath)
    if !isfile(norm_path)
        error("R file not found: $norm_path")
    end

    R"""
    read_poet_r_file <- function(path) {
        ext <- tolower(tools::file_ext(path))
        if (ext == "qs2" || ext == "qs") {
            if (!requireNamespace("qs2", quietly = TRUE)) {
                stop("Package 'qs2' is required to read .qs/.qs2 files but is not installed/found.")
            }
            return(qs2::qs_read(path))
        } else if (ext == "rds") {
            return(readRDS(path))
        } else {
            stop(paste("Unsupported R file extension:", ext))
        }
    }
    r_obj <- read_poet_r_file($norm_path)
    """

    return rcopy(R"r_obj")
end

"""
    extract_state_df(r_data, state::Symbol)

Extract the target state (:C or :T) from the R data structure.
If r_data is already a dataframe / dictionary of columns, return it directly.
"""
function extract_state_df(r_data, state::Symbol)
    if r_data isa AbstractDict
        sym_key = state
        str_key = string(state)
        if haskey(r_data, sym_key)
            return r_data[sym_key]
        elseif haskey(r_data, str_key)
            return r_data[str_key]
        end
    end
    return r_data
end

"""
    get_column_names(r_state)

Get column / species names from an R dataframe or dictionary.
"""
function get_column_names(r_state)
    if r_state isa AbstractDict
        return string.(collect(keys(r_state)))
    else
        return string.(propertynames(r_state))
    end
end

"""
    get_column_data(r_state, col::String)

Extract column data for a given species from an R dataframe or dictionary.
"""
function get_column_data(r_state, col::String)
    sym = Symbol(col)
    if r_state isa AbstractDict
        if haskey(r_state, sym)
            return r_state[sym]
        elseif haskey(r_state, col)
            return r_state[col]
        else
            error("Column $col not found in R state")
        end
    else
        return getproperty(r_state, sym)
    end
end

"""
    compare_species_vectors(name::String, vec_h5::Vector{Float64}, vec_r::Vector{Float64}; verbose::Bool=false)

Perform a bit-exact IEEE-754 comparison between two Float64 vectors.
"""
function compare_species_vectors(name::String, vec_h5::Vector{Float64}, vec_r::Vector{Float64}; verbose::Bool=false)
    n = length(vec_h5)
    if length(vec_r) != n
        error("Dimension mismatch for species '$name': HDF5 has $n elements, R has $(length(vec_r)) elements.")
    end

    bit_matches = 0
    max_ulp = Int128(0)
    max_abs = 0.0
    max_rel = 0.0

    for i in 1:n
        vh = vec_h5[i]
        vr = vec_r[i]

        # NaN handling: if both are NaN, treat as matching
        if isnan(vh) && isnan(vr)
            bit_matches += 1
            continue
        end

        # Raw bit comparison
        bh = reinterpret(UInt64, vh)
        br = reinterpret(UInt64, vr)

        if bh == br
            bit_matches += 1
        else
            ulp = abs(Int128(bh) - Int128(br))
            max_ulp = max(max_ulp, ulp)

            abs_d = abs(vh - vr)
            max_abs = max(max_abs, abs_d)

            rel_d = abs_d / (abs(vr) + eps(Float64))
            max_rel = max(max_rel, rel_d)

            if verbose
                @printf("  [%s] Cell %d mismatch: HDF5=%.17e (0x%016x) | R=%.17e (0x%016x) | diff=%.3e | ULP=%d\n",
                        name, i, vh, bh, vr, br, abs_d, ulp)
            end
        end
    end

    all_identical = (bit_matches == n)
    return SpeciesDiff(name, n, bit_matches, max_ulp, max_abs, max_rel, all_identical)
end

"""
    discover_r_iterations(r_path::String)

Given a path (file or directory), return a Dict{Int, String} mapping iteration numbers to file paths.
"""
function discover_r_iterations(r_path::String)
    norm = abspath(r_path)
    iter_map = Dict{Int, String}()

    if isfile(norm)
        # Try to parse iteration from filename e.g. iter_100.qs2
        m = match(r"iter_([0-9]+)\.(qs2|rds|qs)$", basename(norm))
        if m !== nothing
            iter_num = parse(Int, m.captures[1])
            iter_map[iter_num] = norm
        else
            # Default to iteration 100 if unknown single file
            iter_map[-1] = norm
        end
        return iter_map
    elseif isdir(norm)
        for f in readdir(norm)
            m = match(r"^iter_([0-9]+)\.(qs2|rds|qs)$", f)
            if m !== nothing
                iter_num = parse(Int, m.captures[1])
                iter_map[iter_num] = joinpath(norm, f)
            end
        end
    else
        error("Path not found: $r_path")
    end

    return iter_map
end

"""
    discover_h5_iterations(h5_file::HDF5.File)

Discover all iterations present in the HDF5 file from /Meta/Iterations.
"""
function discover_h5_iterations(h5_file::HDF5.File)
    if haskey(h5_file, "Meta") && haskey(h5_file["Meta"], "Iterations")
        iters = Int.(read(h5_file["Meta/Iterations"]))
        return iters
    elseif haskey(h5_file, "Timings") && haskey(h5_file["Timings"], "Iterations")
        iters = Int.(read(h5_file["Timings/Iterations"]))
        return iters
    end
    error("No /Meta/Iterations or /Timings/Iterations found in HDF5 file.")
end

"""
    resolve_h5_filepath(h5_path::String)

Given a file or directory path, find the target HDF5 file.
"""
function resolve_h5_filepath(h5_path::String)
    norm = abspath(h5_path)
    if isfile(norm)
        return norm
    elseif isdir(norm)
        cand1 = joinpath(norm, "output.h5")
        if isfile(cand1)
            return cand1
        end
        for f in readdir(norm)
            if endswith(f, ".h5") || endswith(f, ".hdf5")
                return joinpath(norm, f)
            end
        end
    end
    error("Could not find any HDF5 file in: $h5_path")
end

"""
    compare_poet_outputs(h5_path::String, r_path::String;
                         target_iteration::Union{Int, Nothing}=nothing,
                         state::Symbol=:C,
                         verbose::Bool=false,
                         quiet::Bool=false)

Main comparison entry point.
"""
function compare_poet_outputs(h5_path::String, r_path::String;
                              target_iteration::Union{Int, Nothing}=nothing,
                              state::Symbol=:C,
                              skip_initial::Bool=false,
                              verbose::Bool=false,
                              quiet::Bool=false)
    init_r_environment()

    h5_file_path = resolve_h5_filepath(h5_path)
    r_map = discover_r_iterations(r_path)

    if isempty(r_map)
        error("No POET R iteration files (.qs2, .rds, .qs) found in: $r_path")
    end

    h5open(h5_file_path, "r") do h5
        h5_iters = discover_h5_iterations(h5)
        if isempty(h5_iters)
            error("No iterations found in HDF5 file: $h5_file_path")
        end

        # Determine which iterations to compare
        common_iters = Int[]
        if target_iteration !== nothing
            if target_iteration in h5_iters && (haskey(r_map, target_iteration) || haskey(r_map, -1))
                push!(common_iters, target_iteration)
            else
                error("Specified iteration $target_iteration not found in both outputs.")
            end
        else
            if haskey(r_map, -1) && length(h5_iters) == 1
                push!(common_iters, h5_iters[1])
            else
                for iter in h5_iters
                    if haskey(r_map, iter)
                        push!(common_iters, iter)
                    end
                end
            end
        end

        if skip_initial
            filter!(i -> i != 0, common_iters)
        end

        sort!(common_iters)

        if isempty(common_iters)
            error("No common iterations found to compare between HDF5 ($h5_iters) and R ($(keys(r_map))).")
        end

        if !quiet
            println("="^80)
            println("POET Output Bit-Exact Verification Tool")
            println("="^80)
            println("  HDF5 File : $h5_file_path")
            println("  R Source  : $r_path")
            println("  State     : \$$state")
            println("  Iterations: $common_iters")
            println("="^80)
        end

        overall_identical = true
        results = IterationDiff[]

        meta_iters = discover_h5_iterations(h5)

        for iter in common_iters
            r_file = haskey(r_map, iter) ? r_map[iter] : r_map[-1]
            if !quiet
                println("\n>>> Comparing Iteration $iter (R file: $(basename(r_file)))")
            end

            time_idx = findfirst(==(iter), meta_iters)
            if time_idx === nothing
                error("Iteration $iter not found in /Meta/Iterations")
            end

            h5_species = keys(h5["Species"])

            r_data = read_r_file(r_file)
            r_state = extract_state_df(r_data, state)

            r_col_names = get_column_names(r_state)

            # Find matching species
            common_species = intersect(h5_species, r_col_names)
            missing_in_r = setdiff(h5_species, r_col_names)
            missing_in_h5 = setdiff(r_col_names, h5_species)

            if !isempty(missing_in_r) && !quiet
                println("  [!] Species only in HDF5: ", join(missing_in_r, ", "))
            end
            if !isempty(missing_in_h5) && !quiet
                println("  [!] Species only in R   : ", join(missing_in_h5, ", "))
            end

            species_diffs = SpeciesDiff[]
            iter_identical = true

            if !quiet
                @printf("\n  %-15s | %-8s | %-12s | %-12s | %-12s | %s\n",
                        "Species", "Elements", "Max ULP", "Max Abs Diff", "Max Rel Diff", "Bit Match")
                println("  " * "-"^76)
            end

            for spec in common_species
                raw_dataset = h5["Species"][spec]
                nd = ndims(raw_dataset)
                colons = ntuple(_ -> Colon(), nd - 1)
                raw_slice = raw_dataset[colons..., time_idx]
                vec_h5 = vec(Float64.(raw_slice))

                raw_r = get_column_data(r_state, spec)
                vec_r = vec(Float64.(raw_r))

                diff = compare_species_vectors(spec, vec_h5, vec_r; verbose=verbose)
                push!(species_diffs, diff)

                if !diff.all_bit_identical
                    iter_identical = false
                    overall_identical = false
                end

                if !quiet
                    status_str = diff.all_bit_identical ? "EXACT" : @sprintf("%d/%d", diff.bit_matches, diff.n_elements)
                    @printf("  %-15s | %8d | %12d | %12.4e | %12.4e | %s\n",
                            diff.name, diff.n_elements, diff.max_ulp, diff.max_abs_diff, diff.max_rel_diff, status_str)
                end
            end

            push!(results, IterationDiff(iter, species_diffs, iter_identical))
        end

        if !quiet
            println("\n" * "="^80)
            if overall_identical
                println("RESULT: ALL COMPARISONS ARE BIT-EXACT IDENTICAL (ULP = 0, Diff = 0.0)!")
            else
                println("RESULT: DIFFERENCES DETECTED!")
            end
            println("="^80)
        end

        return (overall_identical, results)
    end
end

"""
    write_junit_report(filepath::String, r::IterationDiff)
    write_junit_report(filepath::String, results::Vector{IterationDiff})

Write comparison results in JUnit XML format compatible with GitLab CI test reports.
Only reports the last iteration to prevent flooding GitLab CI with test artifacts.
"""
function write_junit_report(filepath::String, r::IterationDiff)
    total_tests = length(r.species_diffs)
    total_failures = count(!s.all_bit_identical for s in r.species_diffs)

    open(filepath, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<testsuites name=\"POET Output Parity Verification\" tests=\"$total_tests\" failures=\"$total_failures\" errors=\"0\">")
        println(io, "  <testsuite name=\"Iteration_$(r.iteration)\" tests=\"$total_tests\" failures=\"$total_failures\" errors=\"0\">")
        for s in r.species_diffs
            if s.all_bit_identical
                println(io, "    <testcase classname=\"Iteration_$(r.iteration)\" name=\"$(s.name)\" time=\"0.0\"/>")
            else
                println(io, "    <testcase classname=\"Iteration_$(r.iteration)\" name=\"$(s.name)\" time=\"0.0\">")
                println(io, "      <failure message=\"Species $(s.name) bit mismatch: $(s.bit_matches)/$(s.n_elements) bit-identical, max ULP $(s.max_ulp), max abs diff $(s.max_abs_diff)\"/>")
                println(io, "    </testcase>")
            end
        end
        println(io, "  </testsuite>")
        println(io, "</testsuites>")
    end
end

function write_junit_report(filepath::String, results::Vector{IterationDiff})
    if isempty(results)
        return
    end
    write_junit_report(filepath, results[end])
end

"""
    print_help()

Print command-line usage instructions.
"""
function print_help()
    println("""
Usage:
  julia util/compare_h5_r.jl <hdf5_path> <r_path> [options]

Arguments:
  <hdf5_path>           Path to HDF5 file (output.h5) or directory containing it
  <r_path>              Path to R file (.qs2, .rds, .qs) or directory containing them

Options:
  -i, --iteration <N>   Compare only a specific iteration (default: all common)
  -s, --state <C|T>     State dataframe in R file to compare against (default: C)
  --skip-initial        Skip comparison of initial state (iteration 0)
  -v, --verbose         Print per-cell mismatch details when differences exist
  -q, --quiet           Quiet mode (suppress tables, return exit code 0 or 1)
  --junit <file.xml>    Write JUnit XML test report for GitLab CI (last iteration only)
  -h, --help            Show this help message

Examples:
  julia util/compare_h5_r.jl build/install/bin/hd5 build/install/bin/base
  julia util/compare_h5_r.jl build/install/bin/hd5/output.h5 build/install/bin/base/iter_100.qs2
  julia util/compare_h5_r.jl output.h5 base/ --iteration 100 --state C
  julia util/compare_h5_r.jl sim_h5 sim_qs --junit report.xml
""")
end

"""
    main(args)

Command-line entry point.
"""
function main(args=ARGS)
    args = copy(args)
    if isempty(args) || "-h" in args || "--help" in args
        print_help()
        return 0
    end

    target_iter = nothing
    target_state = :C
    skip_initial = false
    verbose = false
    quiet = false
    junit_path = nothing
    positional = String[]

    idx = 1
    while idx <= length(args)
        arg = args[idx]
        if arg in ("-i", "--iteration")
            idx += 1
            if idx > length(args)
                error("Missing value for $arg")
            end
            target_iter = parse(Int, args[idx])
        elseif arg in ("-s", "--state")
            idx += 1
            if idx > length(args)
                error("Missing value for $arg")
            end
            target_state = Symbol(uppercase(args[idx]))
        elseif arg == "--skip-initial"
            skip_initial = true
        elseif arg in ("-v", "--verbose")
            verbose = true
        elseif arg in ("-q", "--quiet")
            quiet = true
        elseif arg == "--junit"
            idx += 1
            if idx > length(args)
                error("Missing value for $arg")
            end
            junit_path = args[idx]
        elseif startswith(arg, "-")
            error("Unknown option: $arg")
        else
            push!(positional, arg)
        end
        idx += 1
    end

    if length(positional) < 2
        println(stderr, "Error: Missing required positional arguments <hdf5_path> and <r_path>.\n")
        print_help()
        return 1
    end

    h5_path = positional[1]
    r_path = positional[2]

    try
        identical, results = compare_poet_outputs(h5_path, r_path;
                                                  target_iteration=target_iter,
                                                  state=target_state,
                                                  skip_initial=skip_initial,
                                                  verbose=verbose,
                                                  quiet=quiet)

        if junit_path !== nothing
            write_junit_report(junit_path, results)
            if !quiet
                println("JUnit report written to: $junit_path")
            end
        end

        return identical ? 0 : 1
    catch e
        println(stderr, "Error: ", e)
        return 2
    end
end

# CLI Entrypoint when executed directly
if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
