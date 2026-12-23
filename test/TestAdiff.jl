module TestAdiff
using Muscade
using Test,StaticArrays

const ∂𝕣11= ∂ℝ{1,1,𝕣}
const ∂𝕣12= ∂ℝ{1,2,𝕣}
const ∂𝕣22= ∂ℝ{2,2,𝕣}

## Constructors and promotion
dx1= ∂ℝ{1,2}(3.,SVector(.1,.2))
dx2= ∂ℝ{1,2}(2.,SVector(.3,.4))
dx3= ∂ℝ{1,2}(4.,SVector(.5,.6))
x  = ∂ℝ{2,2}(dx1,SVector(dx2,dx3))
a  = ∂ℝ{2,2}(dx1,SVector(1,2))
b  = ∂ℝ{2,4}(dx1)
c  = ∂ℝ{2,4}(dx1,3)
t1 = promote_rule(typeof(dx1),typeof(3))
t2 = promote_rule(typeof(dx1),typeof(x))
(d,e)=promote(dx1,7)
(g,h)=promote(dx1,x)
R1   =        ∂ℝ{1,2,Float64}
R2   = ∂ℝ{2,3,∂ℝ{1,2,Float64}}
Rx   = ∂ℝ{2,3,∂ℝ{1,3,Float64}}


## Extraction
dscaled=Muscade.δ_{1,3,𝕣}(SVector(1.,2.,3.))
vscaled=Muscade.variate_{1,3}(SVector(4.,4.,4.),SVector(1.,2.,3.))
Δ   = Muscade.δ_{1,2,𝕣}()
C1  = Muscade.variate_{Muscade.precedence(Δ),2}(SVector(3.,4.))
C   = Muscade.variate_{Muscade.precedence(C1)+1,2}(C1)
PC  = Muscade.precedence(C)
PC1 = Muscade.precedence(C1)
vC  = value{PC}(C)
∂C  = ∂{PC,2}(  C)
vvC = value{PC1}(vC)
v∂C = value{PC1}(∂C)
∂vC = ∂{PC1,2}(    vC)
#∂∂C = ∂{PC1,2}(    ∂C)
dX1 = Muscade.toggle(false,dx1,3.)

## Operations
oa = Muscade.variate_{1}(1.)
ob = Muscade.variate_{Muscade.precedence(oa   )+1}(oa)
oc = Muscade.variate_{Muscade.precedence(oa,ob)+1}(ob)
od = oa+oc
oe = od+ob
oj = od^2
og = 2^od
oh = oa^oc
ok = oc*oa/oc
ox = SVector(1.,2.,3.)
oX = Muscade.variate_{1,3}(ox)


## norm
using LinearAlgebra
nrm = norm(oX)

## atan(s,c)

x3 = Muscade.variate_{1}(1.6455)
s3,c3=sin(x3),cos(x3)
y3 = atan(s3,c3)

##
@testset "Adiff" begin
    @testset "Adiff construct and promote" begin
        @test dscaled[2] === ∂ℝ{1, 3, Float64}(0.0, SVector(0.0, 2.0, 0.0))
        @test vscaled[2] === ∂ℝ{1, 3, Float64}(4.0, SVector(0.0, 2.0, 0.0))
        @test dx1        === ∂𝕣12(3.0, SVector(0.1, 0.2))
        @test x          === ∂ℝ{2,2,∂𝕣12}(∂𝕣12(3.0, SVector(0.1, 0.2)), SVector(∂𝕣12(2.0, SVector(0.3, 0.4)), ∂𝕣12(4.0, SVector(0.5, 0.6))))
        @test a          === ∂ℝ{2,2,∂𝕣12}(∂𝕣12(3.0, SVector(0.1, 0.2)), SVector(∂𝕣12(1.0, SVector(0.0, 0.0)), ∂𝕣12(2.0, SVector(0.0, 0.0))))
        @test b          === ∂ℝ{2,4,∂𝕣12}(∂𝕣12(3.0, SVector(0.1, 0.2)), SVector(∂𝕣12(0.0, SVector(0.0, 0.0)), ∂𝕣12(0.0, SVector(0.0, 0.0)), ∂𝕣12(0.0, SVector(0.0, 0.0)), ∂𝕣12(0.0, SVector(0.0, 0.0))))
        @test c          === ∂ℝ{2,4,∂𝕣12}(∂𝕣12(3.0, SVector(0.1, 0.2)), SVector(∂𝕣12(0.0, SVector(0.0, 0.0)), ∂𝕣12(0.0, SVector(0.0, 0.0)), ∂𝕣12(1.0, SVector(0.0, 0.0)), ∂𝕣12(0.0, SVector(0.0, 0.0))))
        @test t1         == ∂𝕣12
        @test t2         ==∂ℝ{2,2,∂𝕣12}
        @test d          === dx1
        @test e          === ∂𝕣12(7.0, SVector(0.0, 0.0))
        @test typeof(g) == ∂ℝ{2,2,∂𝕣12}
        @test g         === ∂ℝ{2,2,∂𝕣12}(∂𝕣12(3.0, SVector(0.0, 0.0)), SVector(∂𝕣12(0.1, SVector(0.0, 0.0)), ∂𝕣12(0.2, SVector(0.0, 0.0))))
        @test h          === x
        @test promote_type(R2,R1) == R2
        @test_throws Exception promote_type(R2,Rx) 
    end

    @testset "Adiff extraction" begin
        @test Δ            === SVector(∂𝕣12(0.0, SVector(1.0, 0.0)),∂𝕣12(0.0, SVector(0.0, 1.0)))
        @test Muscade.precedence(Δ) == 1
        @test typeof(C)    == SVector{2, ∂ℝ{2, 2, ∂ℝ{1, 2, Float64}}}#Array{∂ℝ{3,2,∂𝕣22},1}
        @test C[1]         === ∂ℝ{2, 2, ∂ℝ{1, 2, Float64}}(∂ℝ{1, 2, Float64}(3.0, [1.0, 0.0]), ∂ℝ{1, 2, Float64}[∂ℝ{1, 2, Float64}(1.0, [0.0, 0.0]), ∂ℝ{1, 2, Float64}(0.0, [0.0, 0.0])])
        @test vC[1]        === ∂ℝ{1, 2, Float64}(3.0, [1.0, 0.0])
        @test ∂C[1]        === ∂ℝ{1, 2, Float64}(1.0, [0.0, 0.0])
        @test vvC          === SVector(3.0,4.0)
        @test v∂C          === SMatrix{2,2}(1.0,0.0,0.0,1.0)
        @test ∂vC          === ∂vC
#        @test ∂∂C          === zeros(2,2,2)   broken=true # extract partial derivatives of an SMatrix or higher order
        @test typeof(dX1)  == ∂𝕣12
    end

    @testset "Adiff operations" begin
        @test oa === ∂𝕣11(1.0, SVector(1.0))
        @test ob === ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(1.0, [1.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(1.0, [0.0])])
        @test oc === ∂ℝ{3, 1, ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}}(∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(1.0, [1.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(1.0, [0.0])]), ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}[∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(1.0, [0.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(0.0, [0.0])])])
        @test od === ∂ℝ{3, 1, ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}}(∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(2.0, [2.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(1.0, [0.0])]), ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}[∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(1.0, [0.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(0.0, [0.0])])])
        @test oe === ∂ℝ{3, 1, ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}}(∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(3.0, [3.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(2.0, [0.0])]), ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}[∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(1.0, [0.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(0.0, [0.0])])])        
        @test og === ∂ℝ{3, 1, ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}}(∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(4.0, [5.545177444479562]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(2.772588722239781, [3.843624111345611])]), ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}[∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(2.772588722239781, [3.843624111345611]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(1.9218120556728056, [2.6641972159114355])])])        
        @test oj === od*od
        @test ok === ∂ℝ{3, 1, ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}}(∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(1.0, [1.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(0.0, [0.0])]), ∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}[∂ℝ{2, 1, ∂ℝ{1, 1, Float64}}(∂ℝ{1, 1, Float64}(0.0, [0.0]), ∂ℝ{1, 1, Float64}[∂ℝ{1, 1, Float64}(0.0, [0.0])])])
        @test value{1}(2*oX)==2*ox
        @test Muscade.variate_{1}(1.)^0 === ∂ℝ{1,1,𝕣}(1. , SVector(0.)) 
        @test Muscade.variate_{1}(0.)^0 === ∂ℝ{1,1,𝕣}(1. , SVector(0.)) # this can of course be discussed...
    end


    @testset " norm" begin
        @test nrm === sqrt(sum(oX.^2))
    end

    @testset "atan" begin
        y3 === ∂ℝ{1, 1, 𝕣}(1.6455, [1.0])
    end

    θ = [0,1e-8,1e-6,1e-2,.1,1,π]
    @testset "sinc1" begin
        @test Muscade.sinc1.( θ,sin.(θ),cos.(θ),inv.(θ),θ.*θ)≈[1.0,1.0,0.9999999999998334,0.9999833334166666,0.9983341664682817,0.8414709848078965,0.0]
        @test Muscade.sinc1′.(θ,sin.(θ),cos.(θ),inv.(θ),θ.*θ)≈[ 0.0,-3.3333333333333334e-9,-3.3333333333329995e-7,-0.003333300000107897,-0.03330001190255594,-0.30116867893975674,-0.3183098861837907]
        @test Muscade.sinc1″.(θ,sin.(θ),cos.(θ),inv.(θ),θ.*θ)≈[-0.3333333333333333, -0.3333333333333333, -0.33333333333323334, -0.33332333339285697, -0.33233392841710757, -0.23913362692838303, 0.20264236728467552]
        @test Muscade.sinc1‴.(θ,sin.(θ),cos.(θ),inv.(θ),θ.*θ)≈[0.0, 2.0e-9, 1.999999999999762e-7, 0.001999976190568783, 0.019976199733646196, 0.1770985749170091, 0.12480067958459377]
        @test Muscade.sinc1⁗.(θ,sin.(θ),cos.(θ),inv.(θ),θ.*θ)≈[0.2,0.2,0.1999999999999286,0.19999285718915333,0.19928617712243368,0.13307670326700266,-0.14309499132952147]
    end

    @testset "@stab type stability" begin
        # Functions to test — barrier prevents constant folding
        @noinline _stab_barrier() = nothing
        function f_stab(x)
            _stab_barrier()
            @stab if x > 0
                y = x
            else
                y = 0.0
            end
            return y
        end
        function f_unstab(x)
            _stab_barrier()
            if x > 0
                y = x
            else
                y = 0.0
            end
            return y
        end
        function f_elseif(x, w)
            _stab_barrier()
            @stab if x > 1
                y = x
            elseif w > 0
                y = w
            else
                y = 0.0
            end
            return y
        end
        function f_multi(x)
            _stab_barrier()
            z = x + x
            @stab if x > 0
                y = z
            else
                y = 0.0
            end
            return y
        end
        function f_noelse(x)
            _stab_barrier()
            @stab if x > 0
                y = x
            end
            return y
        end
        function f_bothfloat(x)
            _stab_barrier()
            @stab if x > 0
                y = 1.0
            else
                y = 0.0
            end
            return y
        end
        function f_mixedprec(x, z)
            _stab_barrier()
            @stab if x > 0
                y = x
            else
                y = z
            end
            return y
        end
        function f_int(x)
            _stab_barrier()
            @stab if x > 0
                y = x
            else
                y = 0
            end
            return y
        end
        function f_chain(x)
            _stab_barrier()
            @stab if x > 0
                y = x
            else
                y = 0.0
            end
            return y^2 + y
        end
        function f_elseif_mid(x, w)
            _stab_barrier()
            @stab if x > 1
                y = x
            elseif w > 0
                y = 0.0
            else
                y = w
            end
            return y
        end

        xp = ∂𝕣12( 2.0, SVector(0.1, 0.2))   # positive
        xn = ∂𝕣12(-1.0, SVector(0.1, 0.2))   # negative
        wp = ∂𝕣12( 0.5, SVector(0.3, 0.4))

        # 1. Unstable baseline returns a Union
        @test Base.return_types(f_unstab, (∂𝕣12,))[1] isa Union

        # 2. @stab returns a concrete type (not Union)
        rt = Base.return_types(f_stab, (∂𝕣12,))[1]
        @test isconcretetype(rt)
        @test rt == ∂𝕣12

        # 3. then-branch: value preserved
        @test f_stab(xp) === xp

        # 4. else-branch: 0.0 converted to ∂ℝ with zero derivatives
        re = f_stab(xn)
        @test typeof(re) == ∂𝕣12
        @test value{1}(re) == 0.0
        @test ∂{1,2}(re) == SVector(0.0, 0.0)

        # 5. elseif chain: all branches same concrete type
        rt2 = Base.return_types(f_elseif, (∂𝕣12, ∂𝕣12))[1]
        @test isconcretetype(rt2)
        @test typeof(f_elseif(xp, wp)) == ∂𝕣12
        @test typeof(f_elseif(xn, wp)) == ∂𝕣12
        @test typeof(f_elseif(xn, -1.0)) == ∂𝕣12

        # 6. elseif values correct
        @test f_elseif(xp, wp) === xp
        @test f_elseif(xn, wp) === wp

        # 7. multi-statement branch type-stable
        rt3 = Base.return_types(f_multi, (∂𝕣12,))[1]
        @test isconcretetype(rt3)
        @test f_multi(xp) == xp + xp
        @test typeof(f_multi(xn)) == ∂𝕣12

        # 8. no-else passthrough: compiles and runs
        @test f_noelse(xp) === xp

        # 9. macro expansion contains convert
        ex = @macroexpand(@stab if x > 0
            y = x
        else
            y = 0.0
        end)
        @test occursin("convert", string(ex))
        @test occursin("promote_type", string(ex))

        # 10. both branches Float64: no-op, stays Float64
        @test Base.return_types(f_bothfloat, (𝕣,))[1] == 𝕣
        @test f_bothfloat( 1.0) === 1.0
        @test f_bothfloat(-1.0) === 0.0

        # 11. mixed precedences: ∂𝕣12 vs ∂ℝ{2,2,…} → higher precedence wins
        @test Base.return_types(f_mixedprec, (∂𝕣12, typeof(x)))[1] == typeof(x)
        @test typeof(f_mixedprec(xp, x)) == typeof(x)
        @test typeof(f_mixedprec(xn, x)) == typeof(x)

        # 12. Int literal 0 in else-branch converts to ∂ℝ
        ri = f_int(xn)
        @test typeof(ri) == ∂𝕣12
        @test value{1}(ri) == 0.0
        @test f_int(xp) === xp

        # 13. downstream: result of @stab feeds into further AD — still concrete
        rt4 = Base.return_types(f_chain, (∂𝕣12,))[1]
        @test isconcretetype(rt4)
        @test rt4 == ∂𝕣12

        # 14. elseif with plain Float64 in the middle branch
        rt5 = Base.return_types(f_elseif_mid, (∂𝕣12, ∂𝕣12))[1]
        @test isconcretetype(rt5)
        @test typeof(f_elseif_mid(xp, wp)) == ∂𝕣12
        @test typeof(f_elseif_mid(xn, wp)) == ∂𝕣12
        @test typeof(f_elseif_mid(xn, -1.0)) == ∂𝕣12

        # 15. error on non-if input
        @test_throws ErrorException macroexpand(@__MODULE__, :(@stab 1 + 1))
    end



end # testset Adiff

end
