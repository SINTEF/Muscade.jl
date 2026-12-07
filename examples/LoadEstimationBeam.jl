using Muscade, StaticArrays, Printf, GLMakie
using Muscade.Toolbox
include("BeamFieldInterpolator.jl")

L   = 10.;          # Length of the beam [m]
EI₃ = 5e3;          # Bending stiffness [Nm²]
μ   = 1.;           # Linear mass along main axis [kg/m]
Cl  = 5.0;
mat         = BeamCrossSection(EA=1e6,EI₂=1e6,EI₃=EI₃,GJ=1e6,μ=μ,ι₁=1.,Cl₂=Cl);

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
println("Solving direct problem...")
state           = solve(SweepX{2};initialstate,time=timed,verbose=false);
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
    time_txt[] = @sprintf "t = %4.3f" t
    load_pts[] = [Point3f(model.nod[inod].coord[1], NodalImpulse(t, inod)/F, 0.0) for inod in 1:nnodd]
    pos_obs[] = [field(s, t)[1][2] for s in sgrid]      
    acc_obs[] = [field(s, t)[2][2]/9.81 for s in sgrid] 
    κ_obs[]   = [field(s, t)[3][2] for s in sgrid]      
end

## Inverse model
Δt      = 0.002          
p       = 7
time    = 0.:Δt:(2^p-1)*Δt
nel     = 40
nnod    = nel+1
σκ = 1e-6; elementsWithStrainGauges     = [];         
σx = 1e-4; nodesWithPositionMeasurements= 2:nnod-1;        
σa = 1e-6; nodesWithAccelerometers      = [];                 

model_inv   = Model(:InverseModel)
nodid       = addnode!(model_inv, hcat((0:L/(nnod-1):L),zeros(Float64,nnod,2)))
mesh        = hcat(nodid[1:nnod-1],nodid[2:nnod])
[addelement!(model_inv,Hold,[nodid[1]];     field)          for field∈[:t1,:t2,:t3,:r1]];   # Support at one end
[addelement!(model_inv,Hold,[nodid[nnod]];  field)          for field∈[:t1, :t2,:t3,:r1]];  # Support at the other end
[addelement!(model_inv,Hold,[nodid[i]];     field=:t3)      for i in 2:(nnod-1)]      # Planar motions

# Cost functions related to measurements
req = @request κ;
@functor with(σκ) costκ(eleres, t, κ_int)   = 1/2 * (κ_int(t) - eleres.κ[1][2])^2   /σκ^2
@functor with(σx) costPos(x, t, meas)       = 1/2 * (meas(t)-x)^2                   /σx^2
@functor with(σa) costAcc(x, t, meas)       = 1/2 * (meas(t)-x)^2                   /σa^2
for iel ∈ 1:nel
    if iel ∈ elementsWithStrainGauges
        println("Adding a strain gauge at element $iel")
        κ_int_here = t->field(L*((iel-1/2)/(nel)),t)[3][2]
        addelement!(model_inv,ElementCostAndConstraint,mesh[iel,:]; TargetElement=EulerBeam3D, elementkwargs=(mat=mat,), req=req, cost=costκ, costargs=(κ_int_here,))
    else
        addelement!(model_inv, EulerBeam3D, mesh[iel,:];mat=mat)
    end
end
for inod ∈ 1:nnod
    if inod ∈ nodesWithPositionMeasurements
        println("Adding a position measurement at node $inod")
        disp_int_here = t->field((inod-1)/(nnod-1)*L, t)[1][2]
        addelement!(model_inv,SingleDofCost,   [nodid[inod]]; class=:X,    field=:t2,    cost= costPos, costargs= (meas = disp_int_here,), derivative=0)
    end
    if inod ∈ nodesWithAccelerometers
        println("Adding an accelerometer at node $inod")
        acc_int_here = t->field((inod-1)/(nnod-1)*L, t)[2][2]
        addelement!(model_inv,SingleDofCost,   [nodid[inod]]; class=:X,    field=:t2,    cost= costAcc, costargs= (meas = acc_int_here,), derivative=2)
    end
end

# Regularisation of external forces
@functor with() costU(u, t)             = 1/2 * (u)^2/(F)^2
[addelement!(model_inv,SingleUdof,      [nodid[inod]]; Xfield=:t2,  Ufield=:t2,   cost=costU )  for inod in 1:nnod];

initialstate_inv    = initialize!(model_inv;time=0.)
stateXUA         = solve(DirectXUA{2,0,0};primerstate=[initialstate_inv], time=[time],verbose=true,maxΔx=1e-1,maxΔu=1e0,maxΔλ=Inf);
# stateXUA         = solve(FreqXU{2,0};linearisationstate=initialstate_inv,Δt,p,t₀=0.);

##

# # Compare direct vs inverse solutions at a few time snapshots:
# sgrid   = range(0, L, length=200)     # sampling for the direct solution, via field()
# s_inv   = range(0, L, length=nnod)    # node positions of the inverse mesh
# snapshots = [1, 20, 40, 60, 80, length(time)]

# fig = Figure(size = (1500, 500))
# for (axId, idx) in enumerate(snapshots)
#     t = time[idx]

#     # --- displacement: direct (field, smooth) vs inverse (nodal getdof) ---
#     axU = Axis(fig[1, axId]; title = @sprintf("t = %.3f s", t), ylabel = axId==1 ? "u₂ [m]" : "")
#     lines!(axU, sgrid, [field(s, t)[1][2] for s in sgrid]; color=:black, label="direct")
#     y_inv = getdof(stateXUA[1][idx]; field=:t2, nodID=nodid)     # (nnod,) vector at the inverse nodes
#     lines!(axU, s_inv, y_inv; color=:red, linestyle=:dash, label="inverse")
#     xlims!(axU, [0 L])

#     # --- load: estimated (U-dofs of inverse) vs applied (NodalImpulse) ---
#     axF = Axis(fig[2, axId]; xlabel = axId==1 ? "node" : "", ylabel = axId==1 ? "F [N]" : "")
#     lines!(axF, 1:nnod, U_t_inv[idx];               color=:red,  label="estimated")
#     lines!(axF, 1:nnod, NodalImpulse.(t, 1:nnodd);   color=:black, linestyle=:dash, label="applied")
#     xlims!(axF, [1 nnod]); ylims!(axF, [F, 0])

#     hidedecorations!(axU; label=false); hidespines!(axU)
#     hidedecorations!(axF; label=false); hidespines!(axF)
#     axId == 1 && axislegend(axU; position=:lt)
#     axId == 1 && axislegend(axF; position=:lb)
# end
# display(fig)


# # y_inv =  [getdof(stateXUA[1][idxLoad];field=:t2,nodID=nodid[1:nnod]) for idxLoad ∈ 1:nLoadSteps_inv]
# U_t_inv = [getdof(stateXUA[1][idxLoad];class = :U, field=:t2,nodID=nodid[1:nnod]) for idxLoad ∈ 1:length(time)]

# figure     = Figure(size = (1000,1000))
# ax      = Axis3(figure[1,1],xlabel="x [m]", ylabel="y [m]", zlabel="z [m]",aspect=:equal)
# for to_draw ∈ 1:length(time)
#     draw!(ax,stateXUA[1][to_draw]; EulerBeam3D=(;Uscale=100.))#EulerBeam3D=(;nseg=20,  line_color= RGBf(1.0, to_draw/nLoadSteps, 0.))
#     # draw!(ax,state[to_draw];EulerBeam3D=(;nseg=20,  line_color= RGBf(0.0, 0.0, 1.0 )))
# end
# display(figure)

# fig = Figure()
# axId=1;
# for idx=1:5:length(time)
#     local ax = Axis(fig[1,axId])
#     lines!(ax,U_t_inv[idx],1:nnod; color=:red)
#     lines!(ax,NodalImpulse.(time[idx],1:nnod),1:nnod; color=:black, linestyle=:dash)
#     global axId+=1
#     hidedecorations!(ax)
#     hidespines!(ax)
#     xlims!(ax,F,0.)
# end
# display(fig)
