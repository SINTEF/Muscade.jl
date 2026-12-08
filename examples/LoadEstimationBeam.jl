using Muscade, StaticArrays, Printf, GLMakie
using Muscade.Toolbox
include("BeamFieldInterpolator.jl")

L   = 10.;          # Length of the beam [m]
EI = 5e3;          # Bending stiffness [Nm²]
μ   = 1.;           # Linear mass along main axis [kg/m]
Cl  = 5.0;
mat         = BeamCrossSection(EA=1e6,EI₂=EI,EI₃=EI,GJ=1e6,μ=μ,ι₁=1.,Cl₂=Cl);

# Direct model
timed    = 0:0.002:1.0   # Time vector
nnodd    = 100+1         # Number of nodes

# Impulse wave load
# starts/stops at the node located at 0.25/0.75 * length of the beam
# velocity of the wave, such that half of the beam is gone through in 0.2s. 
F           = -100.0      # Amplitude of the load [N]
t_impulse   = 0.05        # Duration of the impulse load at each location [s]
@functor with(F, t_impulse, nnodd,L) function NodalImpulse(t,n) 
    if n<nnodd÷4 || n>3*nnodd÷4
        return 0.
    else
        x = (n-nnodd÷4)/nnodd*L; 
        vel = (L/4)/(0.1)
        tₛ = x/vel  
        if t<tₛ || t>tₛ+t_impulse; return 0.; 
        else                      return F * (1 - cos(2*π*(t-tₛ)/t_impulse))/2
        end
    end
end

model   = Model(:DirectModel)
nodid   = addnode!(model, hcat((0:L/(nnodd-1):L),zeros(Float64,nnodd,2)));
mesh    = hcat(nodid[1:nnodd-1],nodid[2:nnodd])
eleid   = addelement!(model, EulerBeam3D, mesh; mat)
[addelement!(model,Hold,[nodid[1]]  ;field)         for field∈[:t1,:t2,:t3,:r1]];   # Support at one end
[addelement!(model,Hold,[nodid[nnodd]]  ;field)    for field∈[:t1, :t2,:t3,:r1]];  # Support at the other end
[addelement!(model,Hold,[nodid[i]] ;field=:t3)      for i in 2:nnodd-1]            # Planar motion constraint

# Loading 
[addelement!(model,DofLoad,[nodid[inod]];field=:t2,value=NodalImpulse,args=(inod,)) for inod ∈ 1:nnodd]

initialstate    = initialize!(model; time=-0.001);
println("Solving eigenvalue problem...")
eigsd = solve(EigX{ℝ}; linearisationstate=initialstate, nmod=15);
println("Solving direct problem in time-domain...")
state           = solve(SweepX{2};initialstate,time=timed,verbose=false);
maxNegativeDisp = abs(minimum(getdof(state,field=:t2)))
field           = beamfield(state, model, nodid, eleid)          

# Draw
println("Showing solution...")
figure  = Figure(size = (1000, 1000))
axDisp  = Axis(figure[1,1], ylabel="Displacement [m]")
axAcc   = Axis(figure[2,1], ylabel="Acceleration [g]")
axKappa = Axis(figure[3,1], ylabel="Curvature [1/m]", xlabel="x [m]")

# observables for the animated lines (fixed x, observable y)
sgrid   = range(0, L, length=200)
pos_obs = Observable([field(s, 0.0)[1][2] for s in sgrid])      
acc_obs = Observable([field(s, 0.0)[2][2] for s in sgrid]/9.81) 
κ_obs   = Observable([field(s, 0.0)[3][2] for s in sgrid])      
time_txt= Observable("t = 0.000 s")
load_pts= Observable(Point3f[])

# Initial plot
lines!(axDisp,  sgrid, pos_obs; color=:black)
lines!(axAcc,   sgrid, acc_obs; color=:black)
lines!(axKappa, sgrid, κ_obs;   color=:black)
scatter!(axDisp, load_pts; color=:red, markersize=8)
text!(axDisp, 0.98, 0.98; text=time_txt, space=:relative, align=(:right, :top), fontsize=20)

xlims!(axDisp, [0 L]);  ylims!(axDisp, [-1.0 1.0])
xlims!(axAcc, [0 L]);   ylims!(axAcc,[-20,20])
xlims!(axKappa, [0 L]); ylims!(axKappa,[-.1,.1])

record(figure, "DirectSimulation.mp4", 1:length(timed); framerate=30) do to_draw
    t = timed[to_draw]                                    
    time_txt[] = @sprintf("t = %4.3f",t)
    load_pts[] = [Point3f(model.nod[inod].coord[1], NodalImpulse(t, inod)/F, 0.0) for inod in 1:nnodd]
    pos_obs[] = [field(s, t)[1][2] for s in sgrid]      
    acc_obs[] = [field(s, t)[2][2]/9.81 for s in sgrid] 
    κ_obs[]   = [field(s, t)[3][2] for s in sgrid]      
end

## Inverse model
Δt      = 0.003          
p       = 7
time    = 0.:Δt:(2^p-1)*Δt
nel     = 60
nnod    = nel+1
σκ = 1e-4; elementsWithStrainGauges     = 5:3:nnod-1;         
σx = 1e-3; nodesWithPositionMeasurements= 2:20:nnod-1;        
σa = 1e-6; nodesWithAccelerometers      = [];                 

model_inv   = Model(:InverseModel)
nodid       = addnode!(model_inv, hcat((0:L/(nnod-1):L),zeros(Float64,nnod,2)))
mesh        = hcat(nodid[1:nnod-1],nodid[2:nnod])
[addelement!(model_inv,Hold,[nodid[1]];     field)          for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model_inv,Hold,[nodid[nnod]];  field)          for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model_inv,Hold,[nodid[i]];     field=:t3)      for i in 2:(nnod-1)] 

# Cost functions related to measurements
req = @request κ;
@functor with(σκ) costκ(eleres, t, κ_int)   = 1/2 * (κ_int(t) - eleres.κ[1][2])^2   /σκ^2
@functor with(σx) costPos(x, t, meas)       = 1/2 * (meas(t)-x)^2                   /σx^2
@functor with(σa) costAcc(x, t, meas)       = 1/2 * (meas(t)-x)^2                   /σa^2
for iel ∈ 1:nel
    if iel ∈ elementsWithStrainGauges
        s = L*((iel-1/2)/(nel))
        println("Adding a curvature measurement at element $iel, abscissa $s")
        κ_int_here = t->field(s,t)[3][2]
        addelement!(model_inv,ElementCostAndConstraint,mesh[iel,:]; TargetElement=EulerBeam3D, elementkwargs=(mat=mat,), req=req, cost=costκ, costargs=(κ_int_here,))
    else
        addelement!(model_inv, EulerBeam3D, mesh[iel,:];mat=mat)
    end
end
for inod ∈ 1:nnod
    s = (inod-1)/(nnod-1)*L
    if inod ∈ nodesWithPositionMeasurements
        println("Adding a position measurement at node $inod, abscissa $s")
        disp_int_here = t->field(s, t)[1][2]
        addelement!(model_inv,SingleDofCost, [nodid[inod]]; class=:X, field=:t2, cost= costPos, costargs=(meas = disp_int_here,), derivative=0)
    end
    if inod ∈ nodesWithAccelerometers
        println("Adding an accelerometer at node $inod, abscissa $s")
        acc_int_here = t->field(s, t)[2][2]
        addelement!(model_inv,SingleDofCost, [nodid[inod]]; class=:X, field=:t2, cost= costAcc, costargs=(meas = acc_int_here,), derivative=2)
    end
end

# Regularisation of external forces
@functor with() costU(u, t) = 1/2 * u^2/(.1*F)^2
[addelement!(model_inv,SingleUdof, [nodid[inod]]; Xfield=:t2, Ufield=:t2, cost=costU)  for inod in 2:nnod-1];


initialstate_inv    = initialize!(model_inv;time=0.)

# Sanity check: verification that eigenvalues are the same for the direct and inverse model.
eigs = solve(EigX{ℝ}; linearisationstate=initialstate_inv, nmod=15);
print("Maximum deviation of eigenfrequency (for the 15 first modes): ")
print(maximum(abs.((eigs.ω-eigsd.ω)./eigsd.ω*100)))
println("percent")
# eigs = solve(EigX{ℂ}; linearisationstate=initialstate_inv, nmod=15);
# eigs = solve(EigX{:fullℝ}; linearisationstate=initialstate_inv);

## EigXU
# xn         = 1e-2
# λn         = 1e6
# un         = 1.
# σₓᵤ     = (X=(t1 =.1,t2 =1.,t3 =.1,r1 =.1,r2 =.1,r3 =.1,
#              λt1=λn,λt2=λn,λt3=λn,λr1=λn,λr2=λn,λr3=λn),
#           U=(t1 =un,t2 =un,t3 =un,r1 =un,r2 =un,r3 =un))
# eigincXU          = solve(EigXU{2,0};Δω=0.01, p=8, nmod=10,linearisationstate=initialstate_inv,verbose=true,tol=1e-20,σₓᵤ)
# Muscade.GUI(initialstate_inv,eigincXU)

## DirectXUA analysis
stateXUA         = solve(DirectXUA{2,0,0};primerstate=[initialstate_inv], time=[time],verbose=true,maxΔx=1e-1,maxΔu=1e0,maxΔλ=Inf, maxiter=20);
# stateXUA         = solve(FreqXU{2,0};linearisationstate=initialstate_inv,Δt,p,t₀=0.);

## Compare direct vs inverse solutions at a few time snapshots
# When it will be possible to extract results from ElementCostAndConstraint, use field(⋅,⋅) for both direct and inverse solution. 
sgrid   = range(0, L, length=200)     
s_inv   = range(0, L, length=nnod)    
snapshots = 1:length(time)÷15:length(time)
U_t_inv = getdof(stateXUA[1],field=:t2,class=:U)*nnod/nnodd

fig = Figure(size = (1600, 400))
for (axId, idx) in enumerate(snapshots)
    t = time[idx]
    ax = Axis(fig[1, axId]; title = @sprintf("t = %.3f s", t))
    y_inv = getdof(stateXUA[1][idx]; field=:t2, nodID=nodid)/maxNegativeDisp
    
    # Reference line
    lines!(ax,[0,0],[0,L],color=:grey)
    # Show displacements from direct and inverse analyses in black 
    lines!(ax, [field(s, t)[1][2] for s in sgrid]/maxNegativeDisp, sgrid;   color=(:black,0.5))
    lines!(ax, y_inv, range(0, L, length=nnod);                             color=:black)
    # Show forces, actual and estimated inverse analyses in red
    lines!(ax, NodalImpulse.(t, 2:nnodd-1)/abs(F), (2:nnodd-1)*L/nnodd;     color=(:red,0.5))
    lines!(ax,  U_t_inv[:,idx]/abs(F), (2:nnod-1)*L/nnod;                   color=:red)
    # Decoration
    ylims!(ax, [0 L])
    xlims!(ax, [-1,1])
    hidedecorations!(ax; label=false); 
    hidespines!(ax);     
    ax.xreversed[] = true
    ax.yreversed[] = true
end
display(fig)