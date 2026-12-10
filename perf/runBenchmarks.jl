# Benchmarking performance of Muscade, including problems of realistic size
# Store computational time for future reference, and generate flame graphs (when asked)

using BenchmarkTools
using Profile,ProfileSVG
using LinearAlgebra
using Dates
using Statistics

# Activate the following for a detailed profiling.
produceFlameGraphs = false;

function newEntryInBenchmarkHistory(modelID,runDuration)
    commit_hash         = readchomp(`git -C $(@__DIR__) rev-parse HEAD`)
    username            = get(ENV, "USER", get(ENV, "USERNAME", "unknown"))
    pc_id               = gethostname()
    machine             = Sys.MACHINE
    nBLASthreads        = BLAS.get_num_threads()
    benchmark_datetime  = Dates.now()
    julia_version       = VERSION
    summary             = "$modelID $commit_hash $julia_version $username $pc_id $machine $nBLASthreads $benchmark_datetime $runDuration"
    println(summary)
    open(joinpath(@__DIR__, "BenchmarkHistory.txt"), "a") do file; println(file, summary); end
end

function summarizeBenchmarkHistory(path = joinpath(@__DIR__, "BenchmarkHistory.txt"))
    entries = [split(line) for line in eachline(path) if !isempty(strip(line))]
    # Sort by first column (benchmark ID)
    sort!(entries, by = e -> (e[1], e))
    # Create a dictionary containing the running times for each benchmark
    groups = Dict{String,Vector{Float64}}()
    for e in entries
        push!(get!(groups, e[1], Float64[]), parse(Float64, e[end]))
    end
    # Display on screen
    println(rpad("benchmarkID", 25), lpad("n", 4), lpad("mean [s]", 12), lpad("std [s]", 12))
    for modelID in sort(collect(keys(groups)))
        durations = groups[modelID]
        println(rpad(modelID, 25), lpad(length(durations), 4),
                lpad(round(mean(durations), digits = 4), 12),
                lpad(round(std(durations), digits = 4), 12))
    end
    return groups
end
summarizeBenchmarkHistory();

println("Running benchmark tests, ensure that your computer is in performance mode.")

# Automatic differentiation of the 3D Euler beam
include("BenchmarkDifferentiatedEulerBeam.jl")
# Perform the dynamic analysis of a steel catenary riser (SCR), using both beam and bar elements, contact elements, and constraints for top motions.
include("BenchmarkSweepXBeamBar.jl")
# Perform the inverse analysis of a vibrating tuning fork.
include("BenchmarkSweepXADirectXUABeam.jl")

