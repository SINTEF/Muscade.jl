# Benchmarking performance of Muscade, including problems of realistic size
# Store computational time for future reference, and generate flame graphs (when asked)

using BenchmarkTools
using Profile,ProfileSVG
using LinearAlgebra
using Dates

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

println("Running benchmark tests, ensure that your computer is in performance mode.")

# Automatic differentiation of the 3D Euler beam
include("BenchmarkDifferentiatedEulerBeam.jl")
# Perform the dynamic analysis of a steel catenary riser (SCR), using both beam and bar elements, contact elements, and constraints for top motions.
include("BenchmarkSweepXBeamBar.jl")
# Perform the inverse analysis of a vibrating tuning fork.
include("BenchmarkSweepXADirectXUABeam.jl")
