# # Estimation of impact load on a beam
#

using Muscade, StaticArrays, Printf, GLMakie
using Muscade.Toolbox

L   = 10.;  # Length of the beam [m]
EI = 5e3;   # Bending stiffness [Nm²]
μ   = 1.;   # Mass per unit length [kg/m]
Cl  = 10.0;  # Transverse damping coefficient [N/m/(m/s)]
mat         = BeamCrossSection(EA=1e6,EI₂=EI,EI₃=EI,GJ=1e6,μ=μ,ι₁=1.,Cl₂=Cl);

# Direct model (fine mesh and small time step)
timed    = 0:2e-3:2.0  
nnodd    = 100+1;

# Impulse wave load: starts/stops at the node located at one and three quarters of the beam, respectively. 
# The velocity of the wave is set such that the wave propagates over half of the beam in 0.2s. 
F           = -100.0        # Amplitude of the load [N]
t₀          = 0.1           # Start of the impulse [s]
dᵢ          = 0.05          # Duration of the impulse load at each location [s]
vel         = (L/2)/0.2     # Propagation velocity of the impulse wave [m/s]
nodₛ        = nnodd÷4       # Node at which the impulse wave starts
nodₑ        = 3*nnodd÷4     # Node at which the impulse wave ends
@functor with(F, t₀, vel, dᵢ, nnodd,L) function NodalImpulse(t,n) 
    if n<nodₛ || n>nodₑ; return 0.
    else
        x   = (n-nodₛ)/nnodd*L; 
        tₛ  =  t₀ + x/vel   
        if t<tₛ || t>tₛ+dᵢ;  return 0.; 
        else                return F * 0.5*(1 - cos(2π*(t-tₛ)/dᵢ))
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

# Define loading of the beam
[addelement!(model,DofLoad,[nodid[inod]];field=:t2,value=NodalImpulse,args=(inod,)) for inod ∈ 1:nnodd];

# Initialize model
initialstate    = initialize!(model; time=-0.001);

# Solve eigenvalue problem (for reference)
nmod=15;
eigsd = solve(EigX{ℝ}; linearisationstate=initialstate, nmod);

# Solving direct problem in time-domain
state           = solve(SweepX{2};initialstate,time=timed,verbose=false);
maxNegativeDisp = abs(minimum(getdof(state,field=:t2)))
field           = beamfield(state, model, nodid, eleid);

#src # Draw solution
#src figure  = Figure(size = (1000, 1000))
#src axDisp  = Axis(figure[1,1], ylabel="Displacement [m]")
#src axAcc   = Axis(figure[2,1], ylabel="Acceleration [g]")
#src axKappa = Axis(figure[3,1], ylabel="Curvature [1/m]", xlabel="x [m]")
#src 
#src # observables for the animated lines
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

## Prepare inverse model (coarser mesh, larger time step)
Δt      = 3e-3          
p       = 9             # FreqXU time window will be [0, (2^p-1)*Δt]
timei    = 0.:Δt:.4     # Only relevant for DirectXU
nel     = 60
nnod    = nel+1;

# Specify available measurements
σκ = 1e-4; elementsWithStrainGauges     = 6:6:54;         
σx = 1e-3; nodesWithPositionMeasurements= [20, 40];        
σa = 1e-3; nodesWithAccelerometers      = 10:5:50;                 

# Prepare inverse model
model_inv   = Model(:InverseModel)
nodid       = addnode!(model_inv, hcat((0:L/(nnod-1):L),zeros(Float64,nnod,2)))
mesh        = hcat(nodid[1:nnod-1],nodid[2:nnod])
[addelement!(model_inv,Hold,[nodid[1]];     field)          for field∈[:t1,:t2,:t3,:r1]];
[addelement!(model_inv,Hold,[nodid[nnod]];  field)          for field∈[:t1,:t2,:t3,:r1]];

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
        addelement!(model_inv,SingleDofCost, [nodid[inod]]; class=:X, field=:t2, cost= costPos, costargs=(meas = disp_int_here,) , derivative=0)
    end
    if inod ∈ nodesWithAccelerometers
        println("Adding an accelerometer at node $inod, abscissa $s")
        acc_int_here = t->field(s, t)[2][2]
        addelement!(model_inv,SingleDofCost, [nodid[inod]]; class=:X, field=:t2, cost= costAcc, costargs=(meas = acc_int_here,), derivative=2)
    end
end

# Regularise external forces
@functor with(F) costU(u, t) = 1/2 * u^2/(.05*F)^2
[addelement!(model_inv,SingleUdof, [nodid[inod]]; Xfield=:t2, Ufield=:t2, cost=costU)  for inod in 2:nnod-1];

# Initialize inverse model
initialstate_inv    = initialize!(model_inv;time=0.);

# Sanity check: verification that eigenvalues are the same for the direct and inverse model.
eigs = solve(EigX{ℝ}; linearisationstate=initialstate_inv, nmod);
diffEig = round(maximum(abs.((eigs.ω[1:nmod]-eigsd.ω[1:nmod])./eigsd.ω[1:nmod]*100)), digits=2);
println("Maximum deviation of eigenfrequency between the two models, and considering the $nmod first modes: $diffEig %")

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
stateDirectXU       = solve(DirectXUA{2,0,0};primerstate=[initialstate_inv], time=[timei],verbose=true,maxΔx=1e0,maxΔu=1e0,maxΔλ=Inf, maxiter=20)[1];
stateFreqXU         = solve(FreqXU{2,0};linearisationstate=initialstate_inv,Δt,p,t₀=0.,droptol=0.);

# Gather results
U_t_inv_FreqXU      = getdof(stateFreqXU,   field=:t2, class=:U)*nnod/nnodd;
U_t_inv_DirectXU    = getdof(stateDirectXU, field=:t2, class=:U)*nnod/nnodd;
y_inv_FreqXU        = getdof(stateFreqXU;   field=:t2, nodID=nodid)/maxNegativeDisp; 
y_inv_DirectXU      = getdof(stateDirectXU; field=:t2, nodID=nodid)/maxNegativeDisp;

# Compare direct vs inverse solutions at a few time snapshots
# Note: when it will be possible to extract results from ElementCostAndConstraint, use field(⋅,⋅) for both direct and inverse solution. 
sgrid   = range(0, L, length=200)     
s_inv   = range(0, L, length=nnod)    
snapshots = Int(floor(.1/Δt)):10:Int(floor(.4/Δt));

# Show actual and estimated displacements (black) and forces (red).
# The ligher curve corresponds to the actual quantities, while the darker ones correspond to the estimated quantities.
#src # lines!(ax,  [0,0],[0,L],color=:grey)     
fig = Figure(size = (1600, 400))
for (axId, idx) in enumerate(snapshots)
    t = timei[idx]
    local ax = Axis(fig[1, axId]; 
    title = @sprintf("t = %.3f s", t))
    lines!(ax,  [field(s, t)[1][2] for s in sgrid]/maxNegativeDisp, sgrid;  color=(:black,0.5))
    lines!(ax,  y_inv_DirectXU[:,idx], range(0, L, length=nnod);            color=:black)
    lines!(ax,  y_inv_FreqXU[:,idx], range(0, L, length=nnod);              color=:black,linestyle=:dash)
    lines!(ax,  NodalImpulse.(t, 2:nnodd-1)/abs(F), (2:nnodd-1)*L/nnodd;    color=(:red,0.5))     
    lines!(ax,  U_t_inv_FreqXU[:,idx]/abs(F), (2:nnod-1)*L/nnod;            color=:red,linestyle=:dash)
    lines!(ax,  U_t_inv_DirectXU[:,idx]/abs(F), (2:nnod-1)*L/nnod;          color=:red)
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

# Results: displacements (actual and estimated) in black and forces in red. Light red: true forces. Full red line: solution from DirectXU, dashed red line: solution from FreqXU. 
# ![Result](assets/loadOnBeam.png)

# FreqXU does not capture the increase of stiffness due to finite lateral deformations (geometric stiffness), and therefore, estimates generally lower forces than DirectXU. 