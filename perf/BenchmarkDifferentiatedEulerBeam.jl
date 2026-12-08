using Muscade, StaticArrays, Muscade.Toolbox

model   = Model(:TestModel)
node1   = addnode!(model,𝕣[0,0,0])
node2   = addnode!(model,𝕣[4,3,0])
elnod   = [model.nod[n.inod] for n∈[node1,node2]]
mat     = BeamCrossSection(EA=10.,EI₂=3.,EI₃=3.,GJ=4.,μ=1.0,ι₁=1.)
beam    = EulerBeam3D(elnod;mat,orient2=SVector(0.,1.,0.))

P = SMatrix{3,5}(0.,.5,0.,  0.,0,.5,   0.,-.5,0.,  0.,0,-.5,  0.,.5,0.   )
D = SMatrix{3,5}(1.,0.,0.,  1.,0.,0.,  1.,0.,0.,   1.,0.,0.,  1/√2,0,1/√2)
@functor with(σ=15e-6) function straincost(eleres,t) 
    ε  = eleres.ε
    εₘ = SVector(cos(t),0.,-cos(t),0.,cos(t)/2)*0.001  
    Δε = ε-εₘ
    cost = (Δε⋅Δε)/(2σ^2)
    return cost
end
beamWithStrainGaugeMeasurement =  ElementCostAndConstraint(elnod; req = @request(ε), cost=straincost, 
        TargetElement=EulerBeam3DwithStrainGauge, elementkwargs = (P,D,elementkwargs=(mat=mat,orient2=SVector(0.,1.,0.)))
)


function benchmarkDiffEulerBeam3D(beam,beamWithStrainGaugeMeasurement)
U       = (SVector{0,𝕣}(),)
A       = SVector{0,𝕣}()
t       = 0.
SP      = (;)
dbg     = (status=:testing,)

x       = SVector(1.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.)
X       = (Muscade.variate_{1,12}(x),)
Muscade.residual(beam,X,U,A,t,SP,dbg);  
Muscade.diffed_residual(beam;X,U,A,t,SP);

Λ   =  SVector(0,0,0, 0,.1,0, 0,0,0, 0,-.1,0)
displacement =  SVector(0,0,0, 0,.1,0, 0,0,0, 0,-.1,0); 
# velocity     =  SVector(0.,0.,0.,0.,0.,0.,  0.,0.,0.,0.,0.,0.); 
# acceleration =  SVector(0.,0.,0.,0.,0.,0.,  0.,0.,0.,0.,0.,0.); 
X = (displacement,)

Muscade.diffed_lagrangian{1}(beamWithStrainGaugeMeasurement;Λ,X,U,A,t);
Muscade.diffed_lagrangian{2}(beamWithStrainGaugeMeasurement;Λ,X,U,A,t);
end

benchmarkID = "CompileAutoDiffBeam"
tic = time()
    benchmarkDiffEulerBeam3D(beam,beamWithStrainGaugeMeasurement)
compileDuration = time()-tic
compareToPreviousRuns(benchmarkID,compileDuration,previousRuns)
newEntryInBenchmarkHistory(benchmarkID,compileDuration)
