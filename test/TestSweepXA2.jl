module TestSweepXA2
using Test
using Muscade, Muscade.Toolbox


include("SomeElements.jl")

Δt = 0.1
tₛ = 20 
t = Δt:Δt:tₛ
t1 = t
t2 = t .+ tₛ
@functor with(tₛ) load(t) = t<=tₛ ? 1. : 0.

### Target model
K, C, M = 1., 0.4, 0.3

modeltarget = Model(:Target)
node = addnode!(modeltarget, 𝕣[])
osc = addelement!(modeltarget, AdjustableSdofOscillator, [node]; K, C, M)
externalLoad = addelement!(modeltarget, DofLoad, [node], field=:tx1, value=load)
initialstatetarget = initialize!(modeltarget; time=0.)

statetarget1 = solve(SweepX{2}; initialstate=initialstatetarget, time=t1, verbose=false, catcherror=true)
xtarget1 = getdof(statetarget1; field=:tx1, nodID=[node])[1, :]
statetarget2 = solve(SweepX{2}; initialstate=statetarget1[end], time=t2, verbose=false, catcherror=true)
xtarget2 = getdof(statetarget2; field=:tx1, nodID=[node])[1, :]

target = interpolator([t1; t2], [xtarget1; xtarget2])

### Model that will be optimized
K, C, M = 1., 0.6, 0.3

modeloptim = Model(:Optim)
node = addnode!(modeloptim, 𝕣[])
osc = addelement!(modeloptim, AdjustableSdofOscillator, [node]; K, C, M)
externalLoad = addelement!(modeloptim, DofLoad, [node], field=:tx1, value=load)
@functor with(σ=10.) acost(a) = (a / σ)^2
@functor with(σ=0.0001, target) xcost(x, t) = ((x-target(t))/σ)^2
cC = addelement!(modeloptim, SingleAcost, [node]; field=:ΞC, cost=acost)
cX = addelement!(modeloptim, SingleDofCost, [node]; class=:X, field=:tx1, cost=xcost)
initialstateoptim = initialize!(modeloptim; time=0.)

statewrong1 = solve(SweepX{2}; initialstate=initialstateoptim, time=t1, verbose=false, catcherror=true)
xwrong1 = getdof(statewrong1; field=:tx1, nodID=[node])[1, :]
statewrong2 = solve(SweepX{2}; initialstate=statewrong1[end], time=t2, verbose=false, catcherror=true)
xwrong2 = getdof(statewrong2; field=:tx1, nodID=[node])[1, :]

# Start testing

@testset "Match double dynamic simulations, no multithreading" begin
    sweep1 = Sweep{2}(time=t1, dependson=-1, maxXiter=5,    active=Muscade.evertrue)
    sweep2 = Sweep{2}(time=t2, dependson=1, maxXiter=5,     active=Muscade.evertrue)
    state = solve(SweepXA; initialstates=[initialstateoptim], sweeps=[sweep1, sweep2], verbose=false, catcherror=true, maxAiter=20, maxΔa=1e-10, multithread=false)
    A = getdof(state[1][1]; class=:A, field=:ΞC, nodID=[node])
    xfitted1 = getdof(state[1]; field=:tx1, nodID=[node])[1, :]
    xfitted2 = getdof(state[2]; field=:tx1, nodID=[node])[1, :]
    @test A ≈ [log10(0.4)-log10(0.6)] rtol = 1e-8
    @test xfitted1≈xtarget1 rtol = 1e-8
    @test xfitted2≈xtarget2 rtol = 1e-8
end

@testset "Match double dynamic simulations, with multithreading (if available)" begin
    sweep1 = Sweep{2}(time=t1, dependson=-1, maxXiter=5,    active=Muscade.evertrue)
    sweep2 = Sweep{2}(time=t2, dependson=1, maxXiter=5,     active=Muscade.evertrue)
    state = solve(SweepXA; initialstates=[initialstateoptim], sweeps=[sweep1, sweep2], verbose=false, catcherror=true, maxAiter=20, maxΔa=1e-10, multithread=Base.Threads.nthreads()>1)
    A = getdof(state[1][1]; class=:A, field=:ΞC, nodID=[node])
    xfitted1 = getdof(state[1]; field=:tx1, nodID=[node])[1, :]
    xfitted2 = getdof(state[2]; field=:tx1, nodID=[node])[1, :]
    @test A ≈ [log10(0.4)-log10(0.6)] rtol = 1e-8
    @test xfitted1≈xtarget1 rtol = 1e-8
    @test xfitted2≈xtarget2 rtol = 1e-8
end

@testset "Match single dynamic simulations" begin
    sweep1 = Sweep{2}(time=t1, dependson=-1, maxXiter=5,    active=Muscade.everfalse)
    sweep2 = Sweep{2}(time=t2, dependson=1, maxXiter=5,     active=Muscade.evertrue)
    state = solve(SweepXA; initialstates=[initialstateoptim], sweeps=[sweep1, sweep2], verbose=false, catcherror=true, maxAiter=20, maxΔa=1e-10, multithread=Base.Threads.nthreads()>1)
    A = getdof(state[1][1]; class=:A, field=:ΞC, nodID=[node])
    xfitted1 = getdof(state[1]; field=:tx1, nodID=[node])[1, :]
    xfitted2 = getdof(state[2]; field=:tx1, nodID=[node])[1, :]
    @test A ≈ [log10(0.4)-log10(0.6)] rtol = 1e-8
    @test xfitted2≈xtarget2 rtol = 1e-8
end

@testset "Match single dynamic simulation with static prior" begin
    sweep1 = Sweep{0}(time=t1, dependson=-1, maxXiter=5,    active=Muscade.everfalse)
    sweep2 = Sweep{2}(time=t2, dependson=1, maxXiter=5,     active=Muscade.evertrue)
    state = solve(SweepXA; initialstates=[initialstateoptim], sweeps=[sweep1, sweep2], verbose=false, catcherror=true, maxAiter=20, maxΔa=1e-10, multithread=Base.Threads.nthreads()>1)
    A = getdof(state[1][1]; class=:A, field=:ΞC, nodID=[node])
    xfitted1 = getdof(state[1]; field=:tx1, nodID=[node])[1, :]
    xfitted2 = getdof(state[2]; field=:tx1, nodID=[node])[1, :]
    @test A ≈ [log10(0.4)-log10(0.6)] rtol = 1e-6
    @test xfitted2≈xtarget2 rtol = 1e-5
end

    # #Mission: Adjust the damping in the green modeloptim to match the red measurements
    # using GLMakie
    # fig = Figure(size=(1000, 800))
    # axeX = Axis(fig[1, 1])
    # scatter!(axeX, t1, xtarget1, color=:red, label="target")
    # lines!(axeX, t1, xfitted1, color=:black, label="after fit")
    # lines!(axeX, t1, xwrong1, color=:lightgreen, label="before fit")
    # scatter!(axeX, t2, xtarget2, color=:red)
    # lines!(axeX, t2, xfitted2, color=:black)
    # lines!(axeX, t2, xwrong2, color=:lightgreen)
    # axislegend(axeX)
    # display(fig)

end