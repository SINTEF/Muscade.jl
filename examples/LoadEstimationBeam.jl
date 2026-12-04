using Muscade, StaticArrays, GLMakie, CSV, DataFrames
using Muscade.Toolbox
EI₂ = 1e6;          # Bending stiffness [Nm²]
EI₃ = 5e4;          # Bending stiffness [Nm²]
EA  = 1e6;          # Axial stiffness [N]
GJ  = 1e6;          # Torsional stiffness [Nm²]
L   = 10.;          # Length of the beam [m]
μ   = 1.;           # Linear mass along main axis [kg/m]
ι₁  = 1.;           # Mass moment of inertia around main axis [kg·m³]
mat         = BeamCrossSection(EA=EA,EI₂=EI₂,EI₃=EI₃,GJ=GJ,μ=μ,ι₁=ι₁,Cl₂=2.0);

# Analysis length 2^p
Δt               = 0.002          
Δtᵢₙᵥ             = 0.01       
p = 7
tₑ = (2^p+1) * Δtᵢₙᵥ

# Mesh Definition Direct
nel         = 50    # Number of elements
nnodes      = nel+1 # Number of nodes
nodeCoord   = hcat((0:L/nel:L),zeros(Float64,nnodes,2)); # Node coordinates

# Mesh Definition Inverse
nel_inv         = 50    # Number of elements
nnodes_inv      = nel_inv+1 # Number of nodes
nodeCoord_inv   = hcat((0:L/nel_inv:L),zeros(Float64,nnodes_inv,2)); # Node coordinates

# Direct Dynamic analysis properties
time = 0:Δt:tₑ
nLoadSteps = length(time)

# Load properties
F           = -100.0      # Amplitude of the load [N]
t_impulse   = 0.05        # Duration of the impulse load [s]

# Impulse wave
@functor with(F, t_impulse, nnodes,L,tₑ) function NodalImpulse(t,n) 
    # start at the node located at the first quarter
    if n<nnodes÷4
        return 0.
    else
        x = (n-nnodes÷4)/nnodes*L; 
        vel = (L/2)/(tₑ/3)
        tₛ = x/vel  
        if t<tₛ || t>tₛ+t_impulse
            return 0.
        else    
            return F * (1 - cos(2*π*(t-tₛ)/t_impulse))/2
        end
    end
end

# Inverse analysis properties
time_inv = range(start=0.,step=Δtᵢₙᵥ,length=2^p)
time_inv = 0.:Δtᵢₙᵥ:2^p*Δtᵢₙᵥ
nLoadSteps_inv = length(time_inv)

# Direct model
name        = :BeamDynSinusoidalLoad
model       = Model(name)
nodid       = addnode!(model, nodeCoord)
mesh        = hcat(nodid[1:nnodes-1],nodid[2:nnodes])
eleid       = addelement!(model, EulerBeam3D, mesh;mat=mat, orient2=SVector(0.,1.,0.))

# Boundary conditions
[addelement!(model,Hold,[nodid[1]]  ;field) for field∈[:t1,:t2,:t3,:r1]];           # Support at one end
[addelement!(model,Hold,[nodid[nnodes]]  ;field) for field∈[:t1, :t2,:t3,:r1]];     # Support at the other end

# Planar motions
[[addelement!(model,Hold,[nodid[i]] ;field) for field∈[:t3]] for i in 2:nnodes-1] # Planar motion constraint for eigenvalue analysis


fig = Figure()
ax = Axis(fig[1,1])
for inod ∈ 1:nnodes
    addelement!(model,DofLoad,[nodid[inod]];field=:t2,value=NodalImpulse,args=(inod,))
    lines!(ax,time,NodalImpulse.(time,inod))
end
display(fig)

initialstate                = initialize!(model; time=-Δt);

# if bEigenAnalysis
#     state_stat   = solve(SweepX{0};initialstate);
#     # Solve eigenvalue problem
#     nmod            = 10
#     res             = solve(EigX{ℝ}; linearisationstate=state_stat[1],nmod);
# end

# Solving in direct mode
state                       = solve(SweepX{2};initialstate,time,verbose=true);

y_dir = [getdof(state[idxLoad];field=:t2,nodID=nodid[1:nnodes]) for idxLoad ∈ 1:nLoadSteps]

# Draw
figure     = Figure(size = (1000,1000))
ax      = Axis3(figure[1,1],xlabel="x [m]", ylabel="y [m]", zlabel="z [m]",aspect=:equal)
ax.azimuth[]   = -π/2   
ax.elevation[] =  π/2   
ax.perspectiveness[] = 0;
graphic =draw!(ax,state[1])
xlims!(ax,[0 L])
ylims!(ax,[-0.2 0.2])
record(figure,"DirectSimulation.mp4",1:nLoadSteps;framerate=30) do to_draw
    draw!(graphic,state[to_draw])
end

# Inverse model
#------------------------------------------

# Need to interpolate displacements at nodes_inv which could be different from node_direct
nnodes = nnodes_inv
nodeCoord = nodeCoord_inv

name        = :BeamDynSinusoidalLoads
inv_model       = Model(name)
nodid       = addnode!(inv_model, nodeCoord)
mesh        = hcat(nodid[1:nnodes-1],nodid[2:nnodes])
eleid       = addelement!(inv_model, EulerBeam3D, mesh;mat=mat, orient2=SVector(0.,1.,0.))


[addelement!(inv_model,Hold,[nodid[1]]  ;field) for field∈[:t1,:t2,:t3,:r1]];           # Support at one end
[addelement!(inv_model,Hold,[nodid[nnodes]]  ;field) for field∈[:t1, :t2,:t3,:r1]];     # Support at the other end
[[addelement!(inv_model,Hold,[nodid[i]] ;field) for field∈[:t3]] for i in 2:nnodes-1] # Planar motion constraint for eigenvalue analysis

y_int = [interpolator(time, stack(y_dir)[node,:]) for node in 1:nnodes]
@functor with() costX(x, t, meas)       = 1/2 * (meas(t)-x)^2/(1e-5)^2
@functor with() costU(u, t)             = 1/2 * (u)^2/(F)^2
[addelement!(inv_model,SingleDofCost,   [nodid[node]]; class=:X,    field=:t2,    cost= costX, costargs= (meas = y_int[node],) ) for node in 1:nnodes]    
[addelement!(inv_model,SingleUdof,      [nodid[node]]; Xfield=:t2,  Ufield=:t2,   cost=costU )  for node in 1:nnodes];

initialstate_inv    = initialize!(inv_model;time=0.)
stateXUA         = solve(DirectXUA{2,0,0};primerstate=[initialstate_inv], time=[time_inv],verbose=true,maxΔx=1e-0,maxΔu=1e-0,maxΔλ=Inf);
# stateXUA         = solve(FreqXU{2,0};linearisationstate=initialstate,Δt=Δtᵢₙᵥ,p=6,t₀=0.);

# y_inv =  [getdof(stateXUA[1][idxLoad];field=:t2,nodID=nodid[1:nnodes]) for idxLoad ∈ 1:nLoadSteps_inv]
U_t_inv = [getdof(stateXUA[1][idxLoad];class = :U, field=:t2,nodID=nodid[1:nnodes]) for idxLoad ∈ 1:nLoadSteps_inv]

figure     = Figure(size = (1000,1000))
ax      = Axis3(figure[1,1],xlabel="x [m]", ylabel="y [m]", zlabel="z [m]",aspect=:equal)
for to_draw ∈ 1:length(time_inv)
    draw!(ax,stateXUA[1][to_draw]; EulerBeam3D=(;Uscale=100.))#EulerBeam3D=(;nseg=20,  line_color= RGBf(1.0, to_draw/nLoadSteps, 0.))
    # draw!(ax,state[to_draw];EulerBeam3D=(;nseg=20,  line_color= RGBf(0.0, 0.0, 1.0 )))
end
display(figure)

fig2= Figure()
ax2=Axis(fig2[1,1])
for timeIdx ∈ 1:length(U_t_inv)
lines!(ax2,1:nnodes_inv,U_t_inv[timeIdx])
end
display(fig2)

