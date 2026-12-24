module TestEigX
using Muscade, StaticArrays,Test,Random

include("SomeElements.jl")
# Create the model 
nel         = 10
nnod        = nel+1  
L           = 10 
EA          = 1
M           = 10/nnod
C           = 3/nnod
nodeCoord   = reshape(range(0,L,length=nnod),(nnod,1))
model       = Model()
xnod        = addnode!(model,nodeCoord)
anod        = addnode!(model,𝕣[])
mesh_spring = hcat(xnod[1:nnod-1],xnod[2:nnod],[anod for i=1:nel])
mesh_mass   = reshape(xnod,(nnod,1))
spring      = addelement!(model,Spring{1},mesh_spring;EA)
mass        = addelement!(model,SdofOscillator,mesh_mass;M₁=M,C₁=C)
hold        = addelement!(model,SdofOscillator,[xnod[1]];K₁=1.)
#hold        = addelement!(model,Hold,[xnod[1]];field=:tx1)

# Solve the problem 
initialstate    = initialize!(model);
nmod            = 5
Random.seed!(1234) # eigensolvers use a random start.  Freeze it for reproducible tests

eiginc          = solve(EigX{ℝ};linearisationstate=initialstate,nmod,verbose=false)
imod            = [1,    2]
A               = [1,4+5im] 
state           = increment(initialstate,eiginc,imod,A)

@testset "EigXR" begin
    @test eiginc.ω[1:nmod]    ≈ [ 0.143146493914704,    0.42677293340604844,    0.7024494006334382,    0.9650405646123343,    1.209654848799371]
    @test state.X[1][1:2:end] ≈ [1.7338129265935287, 4.177182755457795, 4.192402275285353, 1.9005876862087123, -1.1387295193620908, -2.9254875682906434]
    @test state.X[2][1:2:end] ≈ [-0.8521204984886861, -2.015355547777684, -1.8990540291889357, -0.5770550457522317, 1.1113125586121952, 2.0941148057104684]
    @test state.X[3][1:2:end] ≈ [-0.2937262712953869, -0.6962620392508903, -0.6613336756803813, -0.2137967604399907, 0.36006958839215825, 0.694478296097603]
end

eiginc          = solve(EigX{:fullℝ};linearisationstate=initialstate,verbose=false)
imod            = [1,    2]
A               = [1,4+5im] 
state           = increment(initialstate,eiginc,imod,A)

@testset "EigXfullR" begin
    @test eiginc.ω[1:nmod]    ≈ [ 0.143146493914704,    0.42677293340604844,    0.7024494006334382,    0.9650405646123343,    1.209654848799371]
    @test state.X[1][1:2:end] ≈ [1.7338129265935287, 4.177182755457795, 4.192402275285353, 1.9005876862087123, -1.1387295193620908, -2.9254875682906434]
    @test state.X[2][1:2:end] ≈ [-0.8521204984886861, -2.015355547777684, -1.8990540291889357, -0.5770550457522317, 1.1113125586121952, 2.0941148057104684]
    @test state.X[3][1:2:end] ≈ [-0.2937262712953869, -0.6962620392508903, -0.6613336756803813, -0.2137967604399907, 0.36006958839215825, 0.694478296097603]
end



eiginc          = solve(EigX{ℂ};linearisationstate=initialstate,nmod,verbose=false)
imod            = [1,    2]
A               = [1,4+5im] 
state           = increment(initialstate,eiginc,imod,A)

@testset "EigXC" begin
    @test abs.(eiginc.p[1:nmod])    ≈ abs.([0.10517722364770647 - 4.762644452370236e-17im, 0.1948227763522931 + 9.598886497048079e-17im, 0.14999999999999958 - 0.3995436605528897im, 0.1499999999999998 + 0.39954366055289037im, 0.14999999999999933 + 0.6862471569706331im])
    @test state.X[1][1:2:end] ≈  [0.6824241336467091, 1.9966601248302318, 3.162812968667382, 4.094394443525039, 4.722313413114684, 5.0] atol=1e-6
    @test state.X[2][1:2:end] ≈  [0.12071650663891864, 0.35319652886061903, 0.5594815803033334, 0.7242724423928726, 0.8353473307560867, 0.8844683290568793] atol=1e-6
    @test state.X[3][1:2:end] ≈  [0.02223145453650511, 0.06504555832867998, 0.10303553062324605, 0.13338382896767445, 0.15383965890798573, 0.1628859051167022] atol=1e-6
end

eiginc          = solve(EigX{:fullℂ};linearisationstate=initialstate,verbose=false)
imod            = [1,    2] # modes not in same order as in EigX{ℂ}
A               = [1,4+5im] 
state           = increment(initialstate,eiginc,imod,A)

@testset "EigXfullC" begin
    @test abs.(eiginc.p[1:nmod])    ≈ [0.10517722364770998, 2.078080371921441, 2.0780803719214407, 1.627145730632568, 1.627145730632568]
    @test state.X[1][1:2:end] ≈  [-0.5204803125167823, -1.380280640445008, -1.7515434548282411, -1.475561386659547, -0.5922598565042344, 0.6684291616961805] atol=1e-6
    @test state.X[2][1:2:end] ≈  [0.36685998329180775, 0.9968795551054147, 1.3457604481290728, 1.3172451101745886, 0.9238884000674046, 0.2830867264304562] atol=1e-6
    @test state.X[3][1:2:end] ≈  [2.944311399320866, 7.9759926110463315, 10.686332896448118, 10.28674621116262, 6.894023935357853, 1.4962965862803947] atol=1e-6
end


using Muscade.Toolbox

L = 1.;  # Beam length [m]
EI₂ = 1.;  # Bending stiffness [Nm²]
EI₃ = 1.;  # Bending stiffness [Nm²]
EA = 1e6;  # Axial stiffness [N]
GJ = 1e6;  # Torsional stiffness [Nm²]
μ = 1.;
ι₁= 1.;

# Create model
nel         = 20
Nnod        = nel+1   
nodeCoord   = hcat((0:L/nel:L),zeros(Float64,Nnod,2))
mat         = BeamCrossSection(EA=EA,EI₂=EI₂,EI₃=EI₃,GJ=GJ,μ=μ,ι₁=ι₁)
model       = Model(:TestModel)
nodid       = addnode!(model,nodeCoord)
mesh        = hcat(nodid[1:Nnod-1],nodid[2:Nnod])
eleid       = addelement!(model,EulerBeam3D,mesh;mat=mat,orient2=SVector(0.,1.,0.)); 

# Set boundary conditions and constraints 
[addelement!(model,Hold,[nodid[1]]  ;field) for field∈[:t1,:t2,:t3,:r1]]                                # Simply supported end 1
[addelement!(model,Hold,[nodid[end]];field) for field∈[:t1,:t2,:t3,:r1]]                                # Simply supported end 2
[addelement!(model,Hold,[nodid[nodeidx]];field=:t3) for nodeidx∈2:Nnod-1]                               # Enforce beam motions in one dimension to obtain planar modeshapes

# Static analysis
initialstate    = initialize!(model);
# Solve eigenvalue problem
nmod            = 15
res             = solve(EigX{ℝ};linearisationstate=initialstate,nmod,verbose=false);

imod    = 1
eigres  = increment(initialstate,res,[imod],[1]);
t2_eig1 = getdof(eigres;field=:t2,nodID=nodid[1:Nnod])

imod    = 2
eigres  = increment(initialstate,res,[imod],[1]);
t2_eig2  = getdof(eigres;field=:t2,nodID=nodid[1:Nnod])

@testset "EigX beam" begin
    @test t2_eig1    ≈ [1.1162619681226734e-17, -0.005045251541297813, -0.009966272245418946, -0.014641890250696487, -0.018956976324354002, -0.022805278726308362, -0.026092039479639926, -0.028736327626468116, -0.030673032016729, -0.03185446456078098, -0.03225153446843957, -0.031854464560779054, -0.030673032016725436, -0.028736327626463214, -0.026092039479634094, -0.022805278726302156, -0.01895697632434832, -0.014641890250691842, -0.009966272245415622, -0.00504525154129612, 3.078490122423335e-17]
    @test t2_eig2    ≈  [-7.225972705939226e-17, 0.001245784116585154, 0.002369622203950694, 0.0032615051598648267, 0.003834129266488741, 0.004031442086559339, 0.0038341292664888474, 0.003261505159865027, 0.0023696222039509924, 0.0012457841165855737, 4.645733816075587e-16, -0.0012457841165846562, -0.0023696222039500865, -0.003261505159864146, -0.003834129266488003, -0.004031442086558579, -0.0038341292664881583, -0.003261505159864441, -0.0023696222039505006, -0.0012457841165851697, -1.3197911121070974e-16]
end


end