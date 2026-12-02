# Benchmarking performance of Muscade, including problems of realistic size
# Store computational time for future reference, and generate flame graphs
using BenchmarkTools
using Profile,ProfileSVG
include("BenchmarkHistory.jl")

println("Running benchmark tests, ensure that your computer is in performance mode.")

# Automatic differentiation of the 3D Euler beam
include("DifferentiatedEulerBeam.jl")
# Perform the dynamic analysis of a steel catenary riser (SCR), using both beam and bar elements, contact elements, and constraints for top motions.
include("SweepXBeamBar.jl")
# Perform the inverse analysis of a vibrating tuning fork.
include("SweepXADirectXUABeam.jl")
