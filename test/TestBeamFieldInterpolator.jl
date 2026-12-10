module TestBeamFieldInterpolator

# Tests need to cover beams embedded in ElementCostAndConstraints, when this will be possible. 

using Test, Muscade, StaticArrays, LinearAlgebra
using Muscade.Toolbox

# Cantilever beam along x, clamped at s=0, sinusoidal transverse tip load in t2
L    = 10.0
nel  = 8
nnod = nel + 1
mat  = BeamCrossSection(EA=1e6, EI₂=5e3, EI₃=5e3, GJ=1e6, μ=1.0, ι₁=1.0, Cl₂=1.0)
model  = Model(:TestModel)
nodid  = addnode!(model, hcat(range(0, L, length=nnod), zeros(nnod, 2)))
mesh   = hcat(nodid[1:end-1], nodid[2:end])
eleid  = addelement!(model, EulerBeam3D, mesh; mat=mat, orient2=SVector(0., 1., 0.))
[addelement!(model, Hold, [nodid[1]]; field=f) for f in (:t1, :t2, :t3, :r1, :r2, :r3)]
@functor with(F₀= -100.0, ω=10π) tipload(t) = F₀ * sin(ω * t)
addelement!(model, DofLoad, [nodid[end]]; field=:t2, value=tipload)

# Run a short dynamic analysis 
time        = 0:0.02:0.1
initialstate = initialize!(model; time=-0.001)
states       = solve(SweepX{2}; initialstate, time, verbose=false)
k            = length(states)
t            = states[k].time

# Create the beamfield interpolator
field     = beamfield(states, model, nodid, eleid)
fieldfull = beamfield(states, model, nodid, eleid; full=true)

# Arc-length abscissae of the nodes
coord = [model.nod[n].coord for n ∈ nodid]
snod  = cumsum(vcat(0.0, [norm(coord[i+1] - coord[i]) for i in 1:nnod-1]))

# X[3*o+d] is the (nnod × nsteps) matrix of field (:t1,:t2,:t3)[d+1] at derivative order o
X = [getdof(states; class=:X, field=f, nodID=nodid, order=o) for o in 0:2 for f in (:t1, :t2, :t3)]

@testset "BeamFieldInterpolator output structure and consistency" begin
    out = field(3.7, 0.05)
    @test length(out) == 3 && all(o -> o isa SVector{3}, out)
    outfull = fieldfull(3.7, 0.05)
    @test length(outfull) == 6 && all(o -> o isa SVector{3}, outfull)
    @test all(out[i] ≈ outfull[j] for (i, j) in ((1, 1), (2, 3), (3, 4)))
end

@testset "BeamFieldInterpolator exact at nodes" begin
    i = nnod                                  # tip node, largest motion
    u, v, a, _, _, _ = fieldfull(snod[i], t)
    @test u ≈ SVector(X[1][i, k], X[2][i, k], X[3][i, k]) atol=1e-10
    @test v ≈ SVector(X[4][i, k], X[5][i, k], X[6][i, k]) atol=1e-10
    @test a ≈ SVector(X[7][i, k], X[8][i, k], X[9][i, k]) atol=1e-10
    i = 5                                     # interior node
    @test field(snod[i], t)[1] ≈ SVector(X[1][i, k], X[2][i, k], X[3][i, k]) atol=1e-10
    @test field(snod[1], t)[1] ≈ zeros(3) atol=1e-12   # clamped root
end

@testset "BeamFieldInterpolator initial state at rest" begin
    u, v, _ = fieldfull(4.2, time[1])
    @test u ≈ zeros(3) atol=1e-12
    @test v ≈ zeros(3) atol=1e-12
end

@testset "BeamFieldInterpolator exact at a Gauss point" begin
    req    = Muscade.@request gp(x, κgp)
    M      = getresult(states, req, eleid)
    j, igp = 3, 2
    e      = eleid[j]
    o      = model.eleobj[e.ieletyp][e.iele]
    i1     = findfirst(==(model.ele[e.ieletyp][e.iele].nodID[1]), nodid)
    ζ      = o.ζgp[igp]
    s      = snod[i1] + (ζ + 0.5) * o.L
    u, _, κ = field(s, t)
    @test u ≈ M[j, k].gp[igp].x[1] - (o.cₘ + o.tgₘ * ζ) atol=1e-10
    @test κ ≈ o.rₘ * M[j, k].gp[igp].κgp[1]             atol=1e-10
end

@testset "BeamFieldInterpolator linear in time between logged steps" begin
    s  = snod[3] + 0.37 * (snod[4] - snod[3])   
    tm = (states[k-1].time + states[k].time) / 2
    @test field(s, tm)[1] ≈ (field(s, states[k-1].time)[1] + field(s, states[k].time)[1]) / 2 atol=1e-12
end

@testset "BeamFieldInterpolator clamps s to [0, L]" begin
    @test field(-1.0, t) == field(0.0, t)
    @test field(L + 1.0, t) == field(L, t)
end

@testset "BeamFieldInterpolator independent of eleid order" begin
    fieldrev = beamfield(states, model, nodid, reverse(eleid))
    s = 5.55
    @test fieldrev(s, t)[1] ≈ field(s, t)[1] atol=1e-12
    @test fieldrev(s, t)[3] ≈ field(s, t)[3] atol=1e-12
end

@testset "BeamFieldInterpolator error cases" begin
    @test_throws ErrorException beamfield(similar(states, 0), model, nodid, eleid)
    @test_throws ErrorException beamfield(states, model, nodid[1:end-1], eleid)  # element node missing from nodid
end

end
