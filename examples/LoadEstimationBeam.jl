# # Estimation of impact load on a beam
#

using Muscade, StaticArrays, Printf, GLMakie
using Muscade.Toolbox

L   = 10.;  # Length of the beam [m]
EI = 5e3;   # Bending stiffness [Nm²]
μ   = 1.;   # Mass per unit length [kg/m]
Cl  = 5.0;  # Transverse damping coefficient [N/m/(m/s)]
mat         = BeamCrossSection(EA=1e6,EI₂=EI,EI₃=EI,GJ=1e6,μ=μ,ι₁=1.,Cl₂=Cl);

# Direct model
timed    = 0:0.002:1.0  
nnodd    = 100+1;

# Impulse wave load: starts/stops at the node located at one and three quarters of the beam, respectively. 
# The velocity of the wave is set such that the wave propagates over half of the beam in 0.2s. 
F           = -100.0      # Amplitude of the load [N]
t_impulse   = 0.05        # Duration of the impulse load at each location [s]
@functor with(F, t_impulse, nnodd,L) function NodalImpulse(t,n) 
    if n<nnodd÷4 || n>3*nnodd÷4
        return 0.
    else
        x = (n-nnodd÷4)/nnodd*L; 
        vel = (L/2)/0.2
        tₛ = x/vel  
        if t<tₛ || t>tₛ+t_impulse; return 0.; 
        else                      return F * (1 - cos(2*π*(t-tₛ)/t_impulse))/2
        end
    end
end

model   = Model(:DirectModel)
nodid   = addnode!(model, hcat((0:L/(nnodd-1):L),zeros(Float64,nnodd,2)));
mesh    = hcat(nodid[1:nnodd-1],nodid[2:nnodd])
eleid   = addelement!(model, EulerBeam3D, mesh; mat);

# Enforce boundary conditions and planar motions
[addelement!(model,Hold,[nodid[1]]      ;field)     for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model,Hold,[nodid[nnodd]]  ;field)     for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model,Hold,[nodid[i]] ;field=:t3)      for i in 2:nnodd-1];

# Loading of the beam
[addelement!(model,DofLoad,[nodid[inod]];field=:t2,value=NodalImpulse,args=(inod,)) for inod ∈ 1:nnodd]

initialstate    = initialize!(model; time=-0.001);

#src # Solve eigenvalue problem
#src eigsd = solve(EigX{ℝ}; linearisationstate=initialstate, nmod=15);

# Solving direct problem in time-domain
state           = solve(SweepX{2};initialstate,time=timed,verbose=false);
maxNegativeDisp = abs(minimum(getdof(state,field=:t2)))
field           = beamfield(state, model, nodid, eleid)          

#src # Draw solution
#src figure  = Figure(size = (1000, 1000))
#src axDisp  = Axis(figure[1,1], ylabel="Displacement [m]")
#src axAcc   = Axis(figure[2,1], ylabel="Acceleration [g]")
#src axKappa = Axis(figure[3,1], ylabel="Curvature [1/m]", xlabel="x [m]")
#src 
#src # observables for the animated lines (fixed x, observable y)
#src sgrid   = range(0, L, length=200)
#src pos_obs = Observable([field(s, 0.0)[1][2] for s in sgrid])      
#src acc_obs = Observable([field(s, 0.0)[2][2] for s in sgrid]/9.81) 
#src κ_obs   = Observable([field(s, 0.0)[3][2] for s in sgrid])      
#src time_txt= Observable("t = 0.000 s")
#src load_pts= Observable(Point3f[])
#src 
#src # Initial plot
#src lines!(axDisp,  sgrid, pos_obs; color=:black)
#src lines!(axAcc,   sgrid, acc_obs; color=:black)
#src lines!(axKappa, sgrid, κ_obs;   color=:black)
#src scatter!(axDisp, load_pts; color=:red, markersize=8)
#src text!(axDisp, 0.98, 0.98; text=time_txt, space=:relative, align=(:right, :top), fontsize=20)
#src 
#src xlims!(axDisp, [0 L]);  ylims!(axDisp, [-1.0 1.0])
#src xlims!(axAcc, [0 L]);   ylims!(axAcc,[-20,20])
#src xlims!(axKappa, [0 L]); ylims!(axKappa,[-.1,.1])
#src 
#src record(figure, "DirectSimulation.mp4", 1:length(timed); framerate=30) do to_draw
#src     t = timed[to_draw]                                    
#src     time_txt[] = @sprintf("t = %4.3f",t)
#src     load_pts[] = [Point3f(model.nod[inod].coord[1], NodalImpulse(t, inod)/F, 0.0) for inod in 1:nnodd]
#src     pos_obs[] = [field(s, t)[1][2] for s in sgrid]      
#src     acc_obs[] = [field(s, t)[2][2]/9.81 for s in sgrid] 
#src     κ_obs[]   = [field(s, t)[3][2] for s in sgrid]      
#src end

## Prepare inverse model
Δt      = 0.003          
p       = 7
timei    = 0.:Δt:(2^p-1)*Δt
nel     = 60
nnod    = nel+1

# The following works with both FreqXU and DirectXU
σκ = 1e-4; elementsWithStrainGauges     = []
σx = 1e-4; nodesWithPositionMeasurements= 2:1:nnod-1;
σa = 1e-6; nodesWithAccelerometers      = [];                 

# The following works with DirectXU only
# σκ = 1e-4; elementsWithStrainGauges     = 5:3:nnod-1;         
# σx = 1e-3; nodesWithPositionMeasurements= 2:20:nnod-1;        
# σa = 1e-6; nodesWithAccelerometers      = [];                 


model_inv   = Model(:InverseModel)
nodid       = addnode!(model_inv, hcat((0:L/(nnod-1):L),zeros(Float64,nnod,2)))
mesh        = hcat(nodid[1:nnod-1],nodid[2:nnod])
[addelement!(model_inv,Hold,[nodid[1]];     field)          for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model_inv,Hold,[nodid[nnod]];  field)          for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model_inv,Hold,[nodid[i]];     field=:t3)      for i in 2:(nnod-1)];

# Add cost functions related to measurements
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

# Regularise external forces
@functor with(F) costU(u, t) = 1/2 * u^2/(.1*F)^2
[addelement!(model_inv,SingleUdof, [nodid[inod]]; Xfield=:t2, Ufield=:t2, cost=costU)  for inod in 2:nnod-1];

initialstate_inv    = initialize!(model_inv;time=0.);

#src # Sanity check: verification that eigenvalues are the same for the direct and inverse model.
#src eigs = solve(EigX{ℝ}; linearisationstate=initialstate_inv, nmod=15);
#src print("Maximum deviation of eigenfrequency (for the 15 first modes): ")
#src print(maximum(abs.((eigs.ω-eigsd.ω)./eigsd.ω*100)))
#src println(" %")
#src eigs = solve(EigX{ℂ}; linearisationstate=initialstate_inv, nmod=15);
#src eigs = solve(EigX{:fullℝ}; linearisationstate=initialstate_inv);

#src # Solve EigXU?
#src  xn         = 1e-2
#src  λn         = 1e6
#src  un         = 1.
#src  σₓᵤ     = (X=(t1 =.1,t2 =1.,t3 =.1,r1 =.1,r2 =.1,r3 =.1,
#src               λt1=λn,λt2=λn,λt3=λn,λr1=λn,λr2=λn,λr3=λn),
#src            U=(t1 =un,t2 =un,t3 =un,r1 =un,r2 =un,r3 =un))
#src  eigincXU          = solve(EigXU{2,0};Δω=0.01, p=8, nmod=10,linearisationstate=initialstate_inv,verbose=true,tol=1e-20,σₓᵤ)
#src  Muscade.GUI(initialstate_inv,eigincXU)

# DirectXU and FreqXU analyses
stateDirectXU         = solve(DirectXUA{2,0,0};primerstate=[initialstate_inv], time=[timei],verbose=true,maxΔx=1e-1,maxΔu=1e0,maxΔλ=Inf, maxiter=20)[1];
stateFreqXU         = solve(FreqXU{2,0};linearisationstate=initialstate_inv,Δt,p,t₀=0.);

# Gather results
U_t_inv_FreqXU      = getdof(stateFreqXU,   field=:t2, class=:U)*nnod/nnodd;
U_t_inv_DirectXU    = getdof(stateDirectXU, field=:t2, class=:U)*nnod/nnodd;
y_inv_FreqXU        = getdof(stateFreqXU;   field=:t2, nodID=nodid)/maxNegativeDisp; 
y_inv_DirectXU      = getdof(stateDirectXU; field=:t2, nodID=nodid)/maxNegativeDisp;

# Compare direct vs inverse solutions at a few time snapshots
# Note: when it will be possible to extract results from ElementCostAndConstraint, use field(⋅,⋅) for both direct and inverse solution. 
sgrid   = range(0, L, length=200)     
s_inv   = range(0, L, length=nnod)    
snapshots = 1:length(timei)÷10:length(timei)

# Show actual and estimated displacements (black) and forces (red).
# The ligher curve corresponds to the actual quantities, while the darker ones correspond to the estimated quantities.
fig = Figure(size = (1600, 400))
for (axId, idx) in enumerate(snapshots)
    t = timei[idx]
    ax = Axis(fig[1, axId]; title = @sprintf("t = %.3f s", t))
    lines!(ax,  [0,0],[0,L],color=:grey)
    # Displacements
    lines!(ax,  [field(s, t)[1][2] for s in sgrid]/maxNegativeDisp, sgrid;  color=(:black,0.5))
    lines!(ax,  y_inv_DirectXU[:,idx], range(0, L, length=nnod);            color=:black)
    lines!(ax,  y_inv_FreqXU[:,idx], range(0, L, length=nnod);              color=:black,linestyle=:dash)
    # Forces
    lines!(ax,  NodalImpulse.(t, 2:nnodd-1)/abs(F), (2:nnodd-1)*L/nnodd;    color=(:red,0.5))
    lines!(ax,  U_t_inv_FreqXU[:,idx]/abs(F), (2:nnod-1)*L/nnod;            color=:red,linestyle=:dash)
    lines!(ax,  U_t_inv_DirectXU[:,idx]/abs(F), (2:nnod-1)*L/nnod;          color=:red)
    # Decoration   
    ylims!(ax,  [0 L])
    xlims!(ax,  [-1,1])
    hidedecorations!(ax; label=false); 
    hidespines!(ax);     
    ax.xreversed[] = true
    ax.yreversed[] = true
end

currentDir = @__DIR__
if occursin("build", currentDir)
    save(normpath(joinpath(currentDir,"..","src","assets","loadOnBeam.png")),fig)
elseif occursin("examples", currentDir)
    save(normpath(joinpath(currentDir,"loadOnBeam.png")),fig)
end
# ![Result](assets/loadOnBeam.png)