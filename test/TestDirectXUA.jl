module TestDirectXUA

using Test
using Muscade
using StaticArrays,SparseArrays

###

using StaticArrays
struct El1 <: AbstractElement
    K :: 𝕣
    C :: 𝕣
    M :: 𝕣
end
El1(nod::Vector{Node};K::𝕣,C::𝕣,M::𝕣) = El1(K,C,M)
@espy function Muscade.residual(o::El1, X,U,A, t,SP,dbg) 
    x,x′,x″,u,ΞC,ΞM = ∂0(X)[1], ∂1(X)[1], ∂2(X)[1], ∂0(U)[1], A[1], A[2]
    r         = -u + o.K*x + o.C*exp10(ΞC)*x′ + o.M*exp10(ΞM)*x″
    return SVector(r),noFB
end
Muscade.doflist( ::Type{El1})  = (inod =(1 ,1 ,1 ,1), class=(:X,:U,:A,:A), field=(:tx1,:u,:ΞC,:ΞM))

include("SomeElements.jl")

model           = Model(:TrueModel)
n1              = addnode!(model,𝕣[0])  
n2              = addnode!(model,𝕣[1])  
n3              = addnode!(model,𝕣[ ]) # anode for spring
e1              = addelement!(model,El1,[n1], K=1.,C=0.05,M=1.)
e2              = addelement!(model,El1,[n2], K=0.,C=0.0 ,M=1.)
e3              = addelement!(model,Spring{1},[n1,n2,n3], EA=1.1)
@functor with() fa(a)     = a^2*1e-14 # tiny
@functor with() fu(u,t)   = u^2
@functor with() l1(tx1,t) = (tx1-0.1*sin(t))^2
@functor with() l2(tx1,t) = (tx1-0.1*cos(t))^2
e4              = addelement!(model,SingleAcost  ,[n3];field=:ΞL₀,     cost=fa)
e5              = addelement!(model,SingleAcost  ,[n3];field=:ΞEI,     cost=fa)
e6              = addelement!(model,SingleAcost  ,[n1];field=:ΞC ,     cost=fa)
e7              = addelement!(model,SingleAcost  ,[n1];field=:ΞM ,     cost=fa)
e8              = addelement!(model,SingleAcost  ,[n2];field=:ΞC ,     cost=fa)
e9              = addelement!(model,SingleAcost  ,[n2];field=:ΞM ,     cost=fa)
e10             = addelement!(model,SingleUdof   ,[n1];Xfield=:tx1,Ufield=:utx1,cost=fu)
e11             = addelement!(model,SingleUdof   ,[n2];Xfield=:tx1,Ufield=:utx1,cost=fu)
e12             = addelement!(model,SingleDofCost,[n1];class=:X,field=:tx1,     cost=l1)
e13             = addelement!(model,SingleDofCost,[n2];class=:X,field=:tx1,     cost=l2)

state0          = initialize!(model)   

nstep            = 6
OX               = 2
OU               = 0
IA               = 1
FAST             = true

Δt = 1.

dis             = state0.dis
wanted          = Muscade.Wanted{1,OX+1,OU+1,IA}(:all,:all)

out,asm,dofgr = Muscade.prepare(Muscade.AssemblyDirect,model,dis,wanted)#;Uwhite=true,Xwhite=true,XUindep=true,UAindep=true,XAindep=true)
Muscade.zero!(out)
state           = [Muscade.State{1,OX+1,OU+1}(copy(state0,SP=(γ=0.,iter=1))) for i = 1:nstep]
for i=1:nstep
    state[i].time = Δt*i
end

Muscade.assembleA!{:matrices}(out,asm,dis,model,state[1],(;))

@testset "prepareA_out" begin
    @test typeof(out) ==  Muscade.AssemblyDirect{1, OX+1,OU+1,IA}
    @test all(all(v.==0) for  v∈out.L1[1])
    @test all(all(v.==0) for  v∈out.L1[2])
    @test all(all(v.==0) for  v∈out.L1[3])
    @test all(all(v.==0) for  v∈out.L1[4])
    @test all(out.L2[1,2][1,1].==0.)
    @test all(out.L2[2,2][1,1].==0.)
    @test all(out.L2[3,3][1,1].==0.)
    @test out.L2[4,4][1,1] ≈ sparse([1, 2, 1, 2, 3, 4, 3, 4, 5, 6, 5, 6], [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6], [2.0e-14, 0.0, 0.0, 2.0e-14, 2.0e-14, 0.0, 0.0, 2.0e-14, 2.0e-14, 0.0, 0.0, 2.0e-14], 6, 6)
end
#Muscade.assemble!(out,asm,dis,model,state[1],(;))
pattern    = Muscade.makepattern(IA,[nstep],out)
# using Spy,GLMakie
# fig = spypattern(pattern)
# save("C:\\Users\\philippem\\.julia\\dev\\Muscade\\spypattern.jpg",fig)

Lvv,Lv,Lvvasm,Lvasm,Lvdis  = Muscade.preparebig(IA,nstep,out)

Muscade.assemblebig!{:matrices}(Lvv,Lv,Lvvasm,Lvasm,asm,model,dis,out,[state],[nstep],Δt,(γ=0.,iter=1),(caller=:TestDirectXUA,))

# using GLMakie
# fig = Muscade.spy(Lvv,title="bigsparse Lvv sparsity",size=500)
# save("C:\\Users\\philippem\\.julia\\dev\\Muscade\\spy.jpg",fig)

#stateXUA         = solve(DirectXUA{OX,OU,IA};primerstate=[state0,state0],time=[0:1.:5, 6:1.:12],maxiter=100,verbose=false)

@testset "prepare_out" begin
    @test out.L1[1] ≈ [[0.0, 0.0]]
    @test out.L1[2] ≈ [[0.055883099639785175, -0.1920340573300732], [0.0, 0.0], [0.0, 0.0]]
    @test out.L1[3] ≈ [[0.0, 0.0, 0.0, 0.0]]
    @test out.L1[4] ≈ [[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]
    @test size(out.L2[1,1]) == (1,1)
    @test out.L2[2,2][1,1] ≈ sparse([1, 2, 1, 2], [1, 1, 2, 2], [2.0, 0.0, 0.0, 2.0], 2, 2)  
    @test out.L2[2,2][1,2] ≈ sparse([1, 2, 1, 2], [1, 1, 2, 2], [0.0, 0.0, 0.0, 0.0], 2, 2)  
    @test out.L2[2,2][1,3] ≈ sparse([1, 2, 1, 2], [1, 1, 2, 2], [0.0, 0.0, 0.0, 0.0], 2, 2)
    @test out.L2[2,1][1,1] ≈ sparse([1, 2, 1, 2], [1, 1, 2, 2], [2.1,-1.1,-1.1, 1.1], 2, 2)
    @test out.L2[2,1][2,1] ≈ sparse([1, 2, 1, 2], [1, 1, 2, 2], [.05, 0.0, 0.0, 0.0], 2, 2)
    @test out.L2[2,1][3,1] ≈ sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0, 0.0, 0.0, 1.0], 2, 2)
    @test out.L2[3,3][1,1] ≈ sparse([1, 2, 3, 4], [1, 2, 3, 4], [0.0, 0.0, 2.0, 2.0], 4, 4)
    @test out.L2[3,4][1,1] ≈ sparse([1, 1, 2, 2], [1, 2, 3, 4], [0.0, 0.0, 0.0, 0.0], 4, 6)
    @test out.L2[4,4][1,1] ≈ sparse([1, 2, 1, 2, 3, 4, 3, 4, 5, 6, 5, 6], [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 6, 6)
end
@testset "prepare_asm" begin
    @test asm[1,1]  ≈ [1 2]      # asm[iarray,ieletyp][ieledof,iele] -> idof|inz
    @test asm[1,2]  ≈ [1; 2;;]
    @test asm[2,1]  ≈ [1 2] 
    @test asm[2,2]  ≈ [1; 2;;]
    @test asm[3,1]  ≈ [1 2] 
    @test asm[3,2]  ≈ Matrix{Int64}(undef, 0, 1)
    @test asm[4,1]  ≈ [1 3; 2 4]
    @test asm[4,2]  ≈ [5; 6;;]
    @test asm[5,1]  ≈ [1 4]                   
    @test asm[20,1] ≈ [1 5; 2 6; 3 7; 4 8]    
end

@testset "preparebig Lvv" begin
    @test size(Lv)         == (54,)
    @test size(Lvv)        == (54,54)
    @test Lvv.colptr[1:50] == [1,13,25,43,61,68,75,80,85,97,109,133,157,164,171,176,181,193,205,235,265,272,279,284,289,301,313,343,373,380,387,392,397,409,421,445,469,476,483,488,493,505,517,535,553,560,567,572,577,597 ]
    @test Lvv.rowval[1:60] ==  [3,4,5,7,11,12,19,20,49,50,53,54,3,4,6,8,11,12,19,20,51,52,53,54,1,2,3,4,5,7,9,10,11,12,13,15,19,20,49,50,53,54,1,2,3,4,6,8,9,10,11,12,14,16,19,20,51,52,53,54]
end

@testset "preparebig ,Lvvasm" begin
    @test Lvasm      == [1, 3, 5, 9, 11, 13, 17, 19, 21, 25, 27, 29, 33, 35, 37, 41, 43, 45, 49, 55]
    @test Lvdis      == [1, 3, 5, 9, 11, 13, 17, 19, 21, 25, 27, 29, 33, 35, 37, 41, 43, 45, 49, 55]
    @test Lvvasm.colptr' == [1  6  14  20  25  36  42  47  61  67  72  86  92  97  108  114  119  127  133  152]
    @test Lvvasm.nzval[1]' == [1 2 13 14]
    @test Lvvasm.nzval[4]' == [7 8 19 20]
    @test Lvvasm.nzval[151]' == [595  596  615  616  635  636  655  656  681  682  707  708]
end

Lvv2,Lva,Laa,Lvdis,Ladis = Muscade.assemblebigblocks([state],wanted,(;phase=:assemblebigblocks))

Lvv3 = vcat(hcat(Lvv2,Lva),hcat(Lva',Laa))

@testset "assemblebigblocks" begin
    @test Lvv3 ≈ Lvv
end

end 