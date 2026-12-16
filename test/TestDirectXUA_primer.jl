# module TestDirect_primer

using Test
using Muscade
include("SomeElements.jl")

Δt              = 0.1
t               = Δt:Δt:100*Δt
n               = length(t)

### Target (damping 0.4)

K,C,M           = 1.,.4,.3
model           = Model(:Target)
node            = addnode!(model,𝕣[])
osc             = addelement!(model,AdjustableSdofOscillator,[node]; K,C,M)
initialstate    = initialize!(model;time=0.)
initialstate    = setdof!(initialstate,[1.];field=:tx1,nodID=[node],order=1)
state0          = solve(SweepX{2};  initialstate,time= t,verbose=false,catcherror=true)
xtarget         = getdof(state0;field=:tx1,nodID=[node])
target          = interpolator(t,xtarget[1,:])

### Optimize (damping 0.6 unknown)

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
initialstate2   = setdof!(initialstate,[1.];field=:tx1,nodID=[node],order=1)

# reference solve: constant primer (unchanged code path, derivatives correctly zero)
state           = solve(DirectXUA{2,0,1};  primerstate=[initialstate2],time= [t],verbose=false,catcherror=true,
                                        maxiter=50,maxΔa=1e-5,maxΔx=1e-5,maxΔu=1e-5,maxΔλ=Muscade.∞)
xfitted         = getdof(state[1];field=:tx1,nodID=[node])

### Trajectory primer: values only, derivative slots left at zero (the bug)

traj            = Vector{Muscade.State}(undef,n)
for (it,ti) ∈ enumerate(t)
    s           = Muscade.State{1,3,1}(model,initialstate2.dis;time=ti)   # zeros everywhere
    traj[it]    = setdof!(s,[xtarget[1,it]];field=:tx1,nodID=[node],order=0)
end

@testset "Trajectory primer with zero derivative slots" begin
    statetraj   = solve(DirectXUA{2,0,1};  primerstate=[traj],time= [t],verbose=false,catcherror=true,
                                        maxiter=20,maxΔa=1e-5,maxΔx=1e-5,maxΔu=1e-5,maxΔλ=Muscade.∞)
    A           = getdof(statetraj[1][1];class=:A,field=:ΞC,nodID=[node])
    xfittedtraj = getdof(statetraj[1];field=:tx1,nodID=[node])

    @test  A            ≈ [log10(0.4)-log10(0.6)] rtol= 1e-2
    @test  xfittedtraj  ≈ xtarget rtol= 1e-3
    @test  statetraj[1][1].A === statetraj[1][2].A
end

### setprimerderivatives! in isolation, on a trajectory with known derivatives

@testset "setprimerderivatives! correctness" begin
    ω           = 2.
    trajsin     = Vector{Muscade.State}(undef,n)
    for (it,ti) ∈ enumerate(t)
        s           = Muscade.State{1,3,1}(model,initialstate2.dis;time=ti)
        trajsin[it] = setdof!(s,[sin(ω*ti)];field=:tx1,nodID=[node],order=0)
    end
    # plant garbage in the derivative slots: must be overwritten
    for (it,s) ∈ enumerate(trajsin)
        trajsin[it] = setdof!(s,[99.];field=:tx1,nodID=[node],order=1)
        trajsin[it] = setdof!(s,[99.];field=:tx1,nodID=[node],order=2)
    end

    Muscade.setprimerderivatives!([trajsin],[Δt],[n])   # wrap as Vector{Vector{State}}

    for it ∈ 1:n
        x′ᵢ = getdof(trajsin[it];field=:tx1,nodID=[node],order=1)[1]
        x″ᵢ = getdof(trajsin[it];field=:tx1,nodID=[node],order=2)[1]
        @test x′ᵢ ≉ 99.
        @test x″ᵢ ≉ 99.
        # same kernels and scaling as the assembler
        # vFD = sum(fd.w * getdof(trajsin[it+fd.Δs];field=:tx1,nodID=[node],order=0)[1]
        #           for fd ∈ Muscade.finitediff(0,n,it)) / Δt
        # aFD = sum(fd.w * getdof(trajsin[it+fd.Δs];field=:tx1,nodID=[node],order=0)[1]
        #           for fd ∈ Muscade.finitediff(1,n,it)) / Δt^2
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

### Error case: short trajectory with OX>0

@testset "short trajectory errors" begin
    tshort       = Δt:Δt:5*Δt
    trajshort    = [Muscade.State{1,3,1}(model,initialstate2.dis;time=ti) for ti ∈ tshort]
    @test_throws Muscade.MuscadeException solve(
        DirectXUA{2,0,1};
        primerstate=[trajshort], time=[tshort],
        verbose=false, catcherror=false, maxiter=5
    )
end

# end