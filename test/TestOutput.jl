module TestOutput
using Test
using Muscade, Muscade.Toolbox

@testset "@setdof! expansion" begin
    @test (@macroexpand @setdof!(a, b, c=1, d=2)) == :(a = Muscade.setdof!(a, b; $(Expr(:(=), :c, 1)), $(Expr(:(=), :d, 2))))
    @test (@macroexpand @setdof!(a, b; c=1, d=2)) == :(a = Muscade.setdof!(a, b; c = 1, d = 2))
    @test (@macroexpand @setdof!(a, b; c  , d  )) == :(a = Muscade.setdof!(a, b; c    , d))
    @test (@macroexpand @setdof!(a, b          )) == :(a = Muscade.setdof!(a, b))
end

end