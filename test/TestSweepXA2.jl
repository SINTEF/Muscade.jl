module TestSweepXA2
using Test
using Muscade, Muscade.Toolbox


include("SomeElements.jl")

# Δt              = 0.01
Δt              = .1
t               = Δt:Δt:10

### Target

K,C,M           = 1.,.4,.3

modeltarget           = Model(:Target)
node            = addnode!(modeltarget,𝕣[])
osc             = addelement!(modeltarget,AdjustableSdofOscillator,[node]; K,C,M)
initialstatetarget    = initialize!(modeltarget;time=0.)

t1              = t
x,x′,x″         = 0.,1.,0.   
initialstatetarget1   = copy(initialstatetarget)
@setdof!(initialstatetarget1,[x′];field=:tx1,nodID=[node],order=1)  # initial speed
statetarget1          = solve(SweepX{ 2};  initialstate=initialstatetarget1,time= t1,verbose=false,catcherror=true)

t2              = t.+12.
x,x′,x″         = 1.,0.,0.   
initialstatetarget2   = copy(initialstatetarget)
@setdof!(initialstatetarget2,[x];field=:tx1,nodID=[node],order=0)  # initial speed
statetarget2          = solve(SweepX{ 2};  initialstate=initialstatetarget2,time= t2,verbose=false,catcherror=true)

motion1         = getdof(statetarget1;field=:tx1,nodID=[node])[1,:]
motion2         = getdof(statetarget2;field=:tx1,nodID=[node])[1,:]
target          = interpolator([t1;t2],[motion1;motion2])


### Optimize

K,C,M           = 1.,.6,.3

modeloptim           = Model(:Optim)
node            = addnode!(modeloptim,𝕣[])
osc             = addelement!(modeloptim,AdjustableSdofOscillator,[node]; K,C,M)
@functor with(σ=10.        )  acost(a  )=( a           /σ)^2
@functor with(σ=.0001,target) xcost(x,t)=((x-target(t))/σ)^2
cC              = addelement!(modeloptim,SingleAcost  ,[node];field=:ΞC,               cost=acost)
cX              = addelement!(modeloptim,SingleDofCost,[node];class=:X ,field=:tx1    ,cost=xcost)


initialstateoptim    = initialize!(modeloptim;time=0.)

x,x′,x″         = 0.,1.,0.   
initialstateoptim1   = copy(initialstateoptim)
@setdof!(initialstateoptim1,[x′];field=:tx1,nodID=[node],order=1)  # initial speed
sweep1          = Sweep{2}(time=t1,dependson=-1,maxXiter=5)

x,x′,x″         = 1.,0.,0.   
initialstateoptim2   = copy(initialstateoptim)
@setdof!(initialstateoptim2,[x];field=:tx1,nodID=[node],order=0)  # initial position
sweep2          = Sweep{2}(time=t2,dependson=-2,maxXiter=5)

state           = solve(SweepXA; initialstates=[initialstateoptim1,initialstateoptim2],sweeps=[sweep1,sweep2],
                        verbose=false,catcherror=true,maxAiter=20,maxΔa=1e-10,multithread=true)
                        
statewrong1     = solve(SweepX{ 2};  initialstate=initialstateoptim1,time= t1,verbose=false,catcherror=true)
statewrong2     = solve(SweepX{ 2};  initialstate=initialstateoptim2,time= t2,verbose=false,catcherror=true)

A               = getdof(state[1][1];class=:A,field=:ΞC,nodID=[node])
xfitted1        = getdof(state[1];field=:tx1,nodID=[node])[1,:]
xfitted2        = getdof(state[2];field=:tx1,nodID=[node])[1,:]
xwrong1         = getdof(statewrong1;field=:tx1,nodID=[node])[1,:]
xwrong2         = getdof(statewrong2;field=:tx1,nodID=[node])[1,:]
xtarget1        = getdof(statetarget1;field=:tx1,nodID=[node])[1,:]
xtarget2        = getdof(statetarget2;field=:tx1,nodID=[node])[1,:]

# Mission: Adjust the damping in the green modeloptim to match the red measurements
# using GLMakie
# fig       = Figure(size = (1000,800))
# axeX      = Axis(fig[1,1])
# scatter!(axeX,t1,xtarget1,color=:red)
# lines!(  axeX,t1,xfitted1,color=:black)
# lines!(  axeX,t1,xwrong1,color=:lightgreen)
# scatter!(axeX,t2,xtarget2,color=:red)
# lines!(  axeX,t2,xfitted2,color=:black)
# lines!(  axeX,t2,xwrong2,color=:lightgreen)
# display(fig)

@testset "StaticX" begin
    @test  A ≈ [log10(0.4)-log10(0.6)] rtol= 1e-8
    @test  xfitted1≈xtarget1 rtol= 1e-8
    @test  xfitted2≈xtarget2 rtol= 1e-8
end


end