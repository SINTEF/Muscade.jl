# Benchmarking performance of Muscade, including problems of realistic size
# Store computational time for future reference, and generate flame graphs (when asked)

using BenchmarkTools
using Profile,ProfileSVG
using LinearAlgebra
using Dates
using Statistics
using Printf

# Activate the following for a detailed profiling.
produceFlameGraphs = false;

function newEntryInBenchmarkHistory(benchmarkID,runDuration)
    commit_hash         = readchomp(`git -C $(@__DIR__) rev-parse HEAD`)
    username            = get(ENV, "USER", get(ENV, "USERNAME", "unknown"))
    pc_id               = gethostname()
    machine             = Sys.MACHINE
    nBLASthreads        = BLAS.get_num_threads()
    benchmark_datetime  = Dates.now()
    julia_version       = VERSION
    summary             = "$benchmarkID $commit_hash $julia_version $username $pc_id $machine $nBLASthreads $benchmark_datetime $runDuration"
    println(summary)
    open(joinpath(@__DIR__, "BenchmarkHistory.txt"), "a") do file; println(file, summary); end
end

function loadBenchmarkHistory(path = joinpath(@__DIR__, "BenchmarkHistory.txt"))
    entries = [split(line) for line in eachline(path) if !isempty(strip(line))]
    sort!(entries, by = e -> (e[1], e))
    groups = Dict{String,Vector{Float64}}()
    for e in entries
        push!(get!(groups, e[1], Float64[]), parse(Float64, e[end]))
    end
    return groups
end

function compareToPreviousRuns(benchmarkID, benchmark_seconds, previousRuns)
    if haskey(previousRuns,benchmarkID)
        durations = previousRuns[benchmarkID]
        if length(durations)>1
            μ = round(mean(durations),          digits=2)
            σ = round(std(durations),           digits=2)
            z = round((benchmark_seconds-μ)/σ,  digits=2)
            if abs(z)<1;    printstyled(" [    Normal performance    ] ", color=:cyan); 
            elseif z≤-1;    printstyled(" [Unusually good performance] ", color=:green) 
            elseif z≥-1;    printstyled(" [ Unusually bad performance] ", color=:yellow); 
            end
            @printf("(μ=%6.2f, σ=%6.2f, z=%+6.2f) ",μ,σ,z); 
        end
    end
    return nothing 
end

previousRuns = loadBenchmarkHistory();

# # Automatic differentiation of the 3D Euler beam
include("BenchmarkDifferentiatedEulerBeam.jl")
# # Perform the dynamic analysis of a steel catenary riser (SCR), using both beam and bar elements, contact elements, and constraints for top motions.
include("BenchmarkSweepXBeamBar.jl")
# # Perform the inverse analysis of a vibrating tuning fork.
include("BenchmarkSweepXADirectXUABeam.jl")

