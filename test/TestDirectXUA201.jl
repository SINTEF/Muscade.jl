module TestDirectXUA201

using Test
using Muscade
include("SomeElements.jl")

Δt              = 0.1
t               = Δt:Δt:100*Δt
n               = length(t)

### Target

K,C,M           = 1.,.4,.3

model           = Model(:Target)
node            = addnode!(model,𝕣[])
osc             = addelement!(model,AdjustableSdofOscillator,[node]; K,C,M)

initialstate    = initialize!(model;time=0.)
x,x′,x″         = 0.,1.,0.   
@setdof!(initialstate,[x′];field=:tx1,nodID=[node],order=1)  # initial speed

state0          = solve(SweepX{2};  initialstate,time= t,verbose=false,catcherror=true)
xtarget         = getdof(state0;field=:tx1,nodID=[node])
target          = interpolator(t,xtarget[1,:])

### Optimize

K,C,M           = 1.,.6,.3

model           = Model(:Optim)
node            = addnode!(model,𝕣[])
osc             = addelement!(model,AdjustableSdofOscillator,[node]; K,C,M)

@functor with(σ=1e4        ) acost(a  )=( a           /σ)^2
@functor with(σ=1e-3       ) ucost(u,t  )=( u           /σ)^2
@functor with(σ=1e-4,target) xcost(x,t)=((x-target(t))/σ)^2

cX              = addelement!(model,SingleDofCost,[node];class=:X ,field=:tx1    ,cost=xcost)
cU              = addelement!(model,SingleDofCost,[node];class=:U ,field=:tu1    ,cost=ucost)
cC              = addelement!(model,SingleAcost  ,[node];field=:ΞC,               cost=acost)

initialstate    = initialize!(model;time=0.)
x,x′,x″         = 0.,1.,0.   
initialstate2   = copy(initialstate)
@setdof!(initialstate2,[x′];field=:tx1,nodID=[node],order=1)  # initial speed

statewrong      = solve(SweepX{2};  initialstate=initialstate2,time= t,verbose=false,catcherror=true)
state           = solve(DirectXUA{2,0,1};  primerstate=[initialstate],time= [t],verbose=false,catcherror=true,maxiter=50,maxΔa=1e-5,maxΔx=1e-5,maxΔu=1e-5,maxΔλ=Muscade.∞)

A              = getdof(state[1][1];class=:A,field=:ΞC,nodID=[node])
xfitted        = getdof(state[1];field=:tx1,nodID=[node])
xwrong         = getdof(statewrong;field=:tx1,nodID=[node])

# # Adjust the damping in the green model to match the red measurements
# using GLMakie
# fig       = Figure(size = (1000,800))
# axeX      = Axis(fig[1,1])
# lines!(  axeX,t,xfitted[1,:],color=:black)
# lines!(  axeX,t,xwrong[1,:],color=:lightgreen)
# scatter!(axeX,t[1:2:end],xtarget[1,1:2:end],color=:red)
# display(fig)

@testset "basic DirectXUA201 correctness" begin
    @test  A ≈ [log10(0.4)-log10(0.6)] rtol= 1e-2
    @test  xfitted≈xtarget rtol= 1e-3
end

### Primer trajectory obtained by a quasi-static preconditioning: for each timestep, a static DirectXUA is performed and the converged state is implemented in a primer trajectory that will feed a dynamic DirectXUA as an initial guess
traj_qs = Vector{Muscade.State}(undef,length(t))
intermediateState = nothing
let primer = initialstate
    for (it,ti) in enumerate(t)
        # Solve X
        itermax = 10
        local stateX = solve(DirectXUA{0,0,0};
            primerstate=[primer],
            time=[ti:eps():ti+eps()],
            verbose=false,
            maxiter=itermax,
            maxΔx=1e-5,
            maxΔu=1e-5,
            maxΔa=Inf,
            maxΔλ=Inf,
            saveiter=true,
        )
        
        local laststepX = findlastassigned(stateX)
        traj_qs[it] = stateX[laststepX][1][end]
        global intermediateState = stateX[laststepX][1][end]
        primer = intermediateState
    end
end

statetraj_qs = solve(DirectXUA{2,0,1};  primerstate=[traj_qs],time= [t],verbose=false,catcherror=true,setderiv=true,maxiter=20,maxΔa=1e-5,maxΔx=1e-5,maxΔu=1e-5,maxΔλ=Muscade.∞)
A_qs              = getdof(statetraj_qs[1][1];class=:A,field=:ΞC,nodID=[node])
xfittedtraj_qs        = getdof(statetraj_qs[1];field=:tx1,nodID=[node])
xtraj_qs        = getdof(traj_qs;field=:tx1,nodID=[node])


@testset "solving with initial quasi-static primer" begin
    @test  A_qs ≈ [log10(0.4)-log10(0.6)] rtol= 1e-2
    @test  xfittedtraj_qs≈xtarget rtol= 1e-3
    @test  xfittedtraj_qs≈xfitted rtol= 1e-10
    @test  statetraj_qs[1][1].A === statetraj_qs[1][2].A 
end

### Checking that solving with a primer trajectory with zero-valued derivatives can't converge so well
@testset "solve with no preset derivatives" begin
    maxiter = 20
    @test_throws Muscade.MuscadeException solve(DirectXUA{2,0,1};  primerstate=[traj_qs],time= [t],verbose=false,saveiter=true,catcherror=false,setderiv=false,maxiter=20,maxΔa=1e-5,maxΔx=1e-5,maxΔu=1e-5,maxΔλ=Muscade.∞)
end

### setprimerderivatives! in isolation, on a trajectory with known derivatives
@testset "setprimerderivatives! correctness" begin
    ω           = 2.
    trajsin     = Vector{Muscade.State}(undef,n)
    for (it,ti) ∈ enumerate(t)
        s           = Muscade.State{1,3,1}(model,initialstate.dis;time=ti)
        trajsin[it] = @setdof!(s,[sin(ω*ti)];field=:tx1,nodID=[node],order=0)
    end
    # plant garbage in the derivative slots: must be overwritten
    for (it,s) ∈ enumerate(trajsin)
        trajsin[it] = @setdof!(s,[99.];field=:tx1,nodID=[node],order=1)
        trajsin[it] = @setdof!(s,[99.];field=:tx1,nodID=[node],order=2)
    end

    Muscade.setprimerderivatives!([trajsin],[Δt],[n])   # wrap as Vector{Vector{State}}

    for it ∈ 1:n
        x′ᵢ = getdof(trajsin[it];field=:tx1,nodID=[node],order=1)[1]
        x″ᵢ = getdof(trajsin[it];field=:tx1,nodID=[node],order=2)[1]
        @test x′ᵢ != 99.
        @test x″ᵢ != 99.
        # same kernels and scaling as the assembler
        vFD = sum(fd.w * getdof(trajsin[it+fd.Δs];field=:tx1,nodID=[node],order=0)[1]
          for fd ∈ Muscade.finitediff(1,n,it)) / Δt
        aFD = sum(fd.w * getdof(trajsin[it+fd.Δs];field=:tx1,nodID=[node],order=0)[1]
                for fd ∈ Muscade.finitediff(2,n,it)) / Δt^2
        @test x′ᵢ ≈ vFD rtol=1e-12
        @test x″ᵢ ≈ aFD rtol=1e-12
        if 1 < it < n                       # analytic sanity check, interior steps
            @test x′ᵢ ≈ ω*cos(ω*t[it]) atol=0.02     # FD error O(Δt²)=2e-3 per unit ω... generous
            @test x″ᵢ ≈ -ω^2*sin(ω*t[it]) rtol=5e-2
        end
    end
end

### Error case: short trajectory (timesteps < 6) with OX>0
@testset "short trajectory errors" begin
    tshort       = Δt:Δt:5*Δt
    trajshort    = [Muscade.State{1,3,1}(model,initialstate2.dis;time=ti) for ti ∈ tshort]
    @test_throws Muscade.MuscadeException solve(
        DirectXUA{2,0,1};
        primerstate=[trajshort], time=[tshort],
        verbose=false, catcherror=false, maxiter=5
    )
end

end