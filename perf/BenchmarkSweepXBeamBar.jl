using Muscade, StaticArrays, Muscade.Toolbox, Interpolations, CSV, DataFrames

# Read RIFLEX motions, tensions, bending moment and curvatures time series (verification data)
file_path = normpath(joinpath("..","examples","SCR.csv")) 
df = CSV.read(file_path, DataFrame; delim=' ')
dynMotionX = vcat(0,df[:,"Displacement in x - direction"].-df[1,"Displacement in x - direction"],df[end,"Displacement in x - direction"]-df[1,"Displacement in x - direction"])
dynMotionZ = vcat(0,df[:,"Displacement in z - direction"].-df[1,"Displacement in z - direction"],df[end,"Displacement in z - direction"]-df[1,"Displacement in z - direction"])
dynMotionT = vcat(-10.,df[:,"x"],df[end,"x"]+100)
xMotion = linear_interpolation(dynMotionT,-dynMotionX)
zMotion = linear_interpolation(dynMotionT,dynMotionZ);
@functor with(xMotion) horizMove(x,t)= SVector( x[1]-(1.0 - clutch(t,-10.,0,0.,1.,3)*181.0 + xMotion(t)) )
@functor with(zMotion) vertMove(x,t) = SVector( x[1]-(      clutch(t,-10.,0,0.,1.,3)*303.1 + zMotion(t)) )

# Some physical constants 
const g=9.81
const ρ=1025.;

# Normalized gravity field, ramping up during static analysis
@functor with() ramping_gravityField(t)= clutch(t,-9.,-5.,0.,1.,1) * SVector(0.,0.,-1.);

# Define parameters for cross-section 1
x1_D    = 0.429                     # Outer diameter [m]
x1_t    = 0.022                     # Thickness [m]
x1_steelArea = (x1_D-x1_t)*π*x1_t   # Pipe wall area [m^2]
x1_innerArea = (x1_D-2*x1_t)^2*π/4  # Inner area [m^2]
x1_ρₛ   = 7850.                     # Steel denstiy [kg/m^3]
x1_ρᵢ   = 200.                      # Internal fluid density [kg/m^3]
x1_EA   = 5.823e9                   # Axial stiffness [N]
x1_EI₂  = 1.209e8                   # Bending stiffness [Nm/(1/m)]
x1_EI₃  = 1.209e8                   # Bending stiffness [Nm/(1/m)]
x1_GJ   = 9.347e7                   # Torsional stiffness [Nm/(rad/m)]
x1_μ    = x1_steelArea*x1_ρₛ + x1_innerArea*x1_ρᵢ   # Mass per unit length [m]
x1_ι₁   = 0.2053^2*x1_steelArea*x1_ρₛ # Moment of inertia about x-axis per unit length [kgm²/m]
x1_w    = x1_μ*g - π*x1_D^2/4*ρ*g   # Weight per unit length [N/m]
x1_Dh    = 0.459                    # Hydrodynamic outer diameter [m]
x1_Ca₂  = 1.0 *         ρ * π*x1_Dh^2/4 # Transverse added mass coefficients [N/m/(m/s^2)]
x1_Ca₃  = 1.0 *         ρ * π*x1_Dh^2/4
x1_Cq₂  = 1.0 *   0.5 * ρ * x1_Dh   # Transverse drag coefficients [N/m/(m/s)^2]
x1_Cq₃  = 1.0 *   0.5 * ρ * x1_Dh


# Define parameters for cross-section 2
x2_D    = 0.441                     # Outer diameter [m]
x2_t    = 0.028                     # Thickness [m]
x2_steelArea = (x2_D-x2_t)*π*x2_t   # Pipe wall area [m^2]
x2_innerArea = (x2_D-2*x2_t)^2*π/4  # Inner area [m^2]
x2_ρₛ   = 7850.                     # Steel denstiy [kg/m^3]
x2_ρᵢ   = 200.                      # Internal fluid density [kg/m^3]
x2_EA   = 7.520e9                   # Axial stiffness [N]
x2_EI₂  = 1.611e8                   # Bending stiffness [Nm/(1/m)]
x2_EI₃  = 1.611e8                   # Bending stiffness [Nm/(1/m)]
x2_GJ   = 1.245e8                   # Torsional stiffness [Nm/(rad/m)]
x2_μ    = x2_steelArea*x2_ρₛ + x2_innerArea*x2_ρᵢ    # Mass per unit length [m]
x2_ι₁   = 0.2084^2*x2_steelArea*x2_ρₛ # Moment of inertia about x-axis per unit length [kgm²/m]
x2_w    = x2_μ*g - π*x2_D^2/4*ρ*g   # Weight per unit length [N/m]
x2_Dh    = 0.471                    # Hydrodynamic outer diameter [m]
x2_Ca₂  = 1.0 *         ρ * π*x2_Dh^2/4 # Transverse added mass coefficients [N/m/(m/s^2)]
x2_Ca₃  = 1.0 *         ρ * π*x2_Dh^2/4
x2_Cq₂  = 1.0 *   0.5 * ρ * x2_Dh   # Transverse drag coefficients [N/m/(m/s)^2]
x2_Cq₃  = 1.0 *   0.5 * ρ * x2_Dh

# Model SCR, starting from the extremity located on seabed
nel         = [120,      60,     20] # Number of elements per segment
segLength   = [300.,    300.,   80.] # Segment lengths

# Create Muscade beam element model
BeamModel   = Model(:Beam);
topNode     = addnode!(BeamModel,[0,0,0])
x1_mat      = BeamCrossSection(EA=x1_EA, EI₂=x1_EI₂, EI₃=x1_EI₃, GJ=x1_GJ, μ=x1_μ, ι₁=x1_ι₁, w=x1_w, g̃=ramping_gravityField, Ca₂=x1_Ca₂, Cq₂=x1_Cq₂, Ca₃=x1_Ca₃, Cq₃=x1_Cq₃)
x2_mat      = BeamCrossSection(EA=x2_EA, EI₂=x2_EI₂, EI₃=x2_EI₃, GJ=x2_GJ, μ=x2_μ, ι₁=x2_ι₁, w=x2_w, g̃=ramping_gravityField, Ca₂=x2_Ca₂, Cq₂=x2_Cq₂, Ca₃=x2_Ca₃, Cq₃=x2_Cq₃)
xSection    = [x1_mat,  x2_mat, x1_mat]; 
nodeList, elementList, nodeCoord = MeshLine!(BeamModel, topNode, π, EulerBeam3D, xSection, segLength, nel; orient2=SVector(0.,1,0));
[addelement!(BeamModel,Hold,[nodeList[1][1]]  ;field)  for field∈[:t1,:t2,:t3,:r1]]; 
addelement!(BeamModel,DofConstraint,[nodeList[3][end]]; λclass=:X, xinod=(1,),xfield=(:t1,), λinod=(1,),λfield=(:λt1,), gap=horizMove, mode=Muscade.equal)
addelement!(BeamModel,DofConstraint,[nodeList[3][end]]; λclass=:X, xinod=(1,),xfield=(:t3,), λinod=(1,),λfield=(:λt3,), gap=vertMove , mode=Muscade.equal);
[addelement!(BeamModel,SoilContact,[nodeList[1][idxNod]],z₀=0.,Kh=1.0e3,Kv=1.0e4,Ch=0.,Cv=0.) for idxNod = 1:length(nodeList[1])];


# Create Muscade bar element model
BarModel    = Model(:Bar);
topNode     = addnode!(BarModel,[0,0,0])
x1_mat      = AxisymmetricBarCrossSection(EA=x1_EA, μ=x1_μ, w=x1_w, g̃=ramping_gravityField, Caₙ=x1_Ca₂, Cqₙ=x1_Cq₂)
x2_mat      = AxisymmetricBarCrossSection(EA=x2_EA, μ=x2_μ, w=x2_w, g̃=ramping_gravityField, Caₙ=x2_Ca₂, Cqₙ=x2_Cq₂)
xSection    = [x1_mat,  x2_mat, x1_mat]; 
nodeList, elementList, nodeCoord = MeshLine!(BarModel, topNode, π, Bar3D, xSection, segLength, nel);
[addelement!(BarModel,Hold,[nodeList[1][1]]  ;field)  for field∈[:t1,:t2,:t3]]; 
addelement!(BarModel,DofConstraint,[nodeList[3][end]]; λclass=:X, xinod=(1,),xfield=(:t1,), λinod=(1,),λfield=(:λt1,), gap=horizMove, mode=Muscade.equal)
addelement!(BarModel,DofConstraint,[nodeList[3][end]]; λclass=:X, xinod=(1,),xfield=(:t3,), λinod=(1,),λfield=(:λt3,), gap=vertMove , mode=Muscade.equal);
[addelement!(BarModel,SoilContact,[nodeList[1][idxNod]],z₀=0.,Kh=1.0e3,Kv=1.0e4,Ch=0.,Cv=0.) for idxNod = 1:length(nodeList[1])];


staticLoadSteps = (-10:.2:0)*1.;    
nStaticLoadSteps= length(staticLoadSteps)
dynamicLoadSteps= (0.1:0.3:100)*1.0

for model ∈ [BarModel BeamModel]
local initialstate = initialize!(model);

local benchmarkID = "SweepX"*string(model.ID)*"Catenary"
println(benchmarkID)
println("   Static analysis")
local staticStates        = solve(SweepX{0};initialstate,time=staticLoadSteps,verbose=false);

println("   First run of the dynamic analysis to trigger compilation")
solve(SweepX{2}; initialstate=staticStates[nStaticLoadSteps], time=dynamicLoadSteps, verbose=false);

println("   Second run to assess computational time")
local benchmark_seconds   = @belapsed solve(SweepX{2}; initialstate=$staticStates[nStaticLoadSteps], time=$dynamicLoadSteps, verbose=false);
newEntryInBenchmarkHistory(benchmarkID,benchmark_seconds)

println("   Third run for detailed profiling")
Profile.clear()
@profile solve(SweepX{2}; initialstate=staticStates[nStaticLoadSteps], time=dynamicLoadSteps, verbose=false);
ProfileSVG.save("Profile_$(benchmarkID).svg",width=1800, maxdepth=100, maxframes=100000)
end