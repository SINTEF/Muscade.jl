"""
    Muscade.stackstring()

Produces a concise `Vector{String}` representation of the stacktrace, with
inner functions before outer functions
"""
function stackstring(cut)
    stk = stacktrace()
    str = Vector{String}(undef,0)
    for i∈cut+1:length(stk)
        if stk[i].file == Symbol(".\\boot.jl") || stk[i].func == Symbol("top-level scope")
            break
        end
        strᵢ = @sprintf("%s",stk[i].func)
        if !(length(strᵢ)≥3 && strᵢ[1:3]=="#_#") # @inline macros add a slice to the stack
            push!(str,strᵢ)
            if str[end]=="macro expansion"
                str[end]="macro"
            end
        end
    end
    str
end
"""
    Muscade.@dbg var1,...

Similar to @show, but in addition prints code location, call stack and the variable `dbg` (if in scope).    

"""
macro dbg(ex...)
    fullname = String(__source__.file)
    _,file   = splitdir(fullname)
    line     = __source__.line
    stk      = gensym(:stk)
    stkᵢ     = gensym(:stkᵢ)
    code = quote
        printstyled(@sprintf("● %s:%i\n",$file,$line);color=:light_green,bold=true) # \mdlgblkcircle
        $stk = Muscade.stackstring(2)
        printstyled(@sprintf("  %25s = ","call stack");color=:light_green,italic=true)
        for $stkᵢ ∈ reverse($stk)  
            print("▸ ",$stkᵢ," ")
        end
        println()
        if @isdefined(dbg)
            printstyled(@sprintf("  %25s = ","dbg");color=:light_green,italic=true)
            length((string(dbg)))>80 && println()
            @printf("%s\n",dbg)
       end    

    end
    for exᵢ ∈ ex    
        code = quote 
            $(code)
            printstyled(@sprintf("  %25s = ",$(string(exᵢ)));color=:green)
            length($(string(exᵢ)))>80 && println()
            @printf("%s\n",$(exᵢ))
        end                     
    end
    code = quote 
        $(code)
        println()
    end                     
    return esc(code)
end

macro dbg1(ex)
    path,file = splitdir(String(__source__.file))
    line = __source__.line
    stk     = gensym(:stk)
    stklen  = gensym(:stklen)
    stkᵢ    = gensym(:stkᵢ)
    sho     = gensym(:sho)
    esc(quote
        printstyled("● ";color=:light_green) # \mdlgblkcircle
        printstyled(@sprintf("%-30s ",@sprintf("%s:%i",$file,$line));color=:light_black)
        $stk = Muscade.stackstring(1)
        $stklen = sum(length.($stk).+1)
        for $stkᵢ ∈ reverse($stk)  
            printstyled("▸";color=:yellow) # \smallblacktriangleleft
            printstyled($stkᵢ;color=:light_black)
        end
        $sho = @sprintf("%-25s = %s",$(Meta.quot(ex)),$(ex))
        if $stklen<50 && length($sho)<100  # oneliner
            print(" "^(50-$stklen))
#            println($sho)
            @printf("%-25s ",$(Meta.quot(ex)))
            printstyled(" = ";color=:yellow,bold=true)
            println($(ex))
        else       # multiline                             
            println()
            println("  ",$(Meta.quot(ex))," = ",$(ex))
        end
    end)
end



"""
    Muscade.scoop(A,[B...])

Gather variables into a `Scoop` exception, and throw the exception.  This provides a 
mechanism to "scoop up" arbitrary variables from inside a code - at the cost of interrupting it.

The scooped variables can be accessed in the REPL as
`A,B = Muscade.scoop(err)`

or by catching the `error`:

try
    fishy()
catch ex
    @show ex.scooped
end
"""
struct Scoop<: Exception scooped end
Base.showerror(io::IO, ex::Scoop) = print(io,"Scoop, data = Muscade.scoop(err) to retrieve scooped data") 
scoop(args...) = throw(Scoop(args))
scoop(err::Base.ExceptionStack) = err.stack[1].exception.error.scooped


function state_memory(s)
    for i∈eachindex(s.Λ)
        println("   state.Λ[order=$(i-1)] @ $(Int64(pointer(s.Λ[i])))")
    end    
    for i∈eachindex(s.X)
        println("   state.X[order=$(i-1)] @ $(Int64(pointer(s.X[i])))")
    end    
    for i∈eachindex(s.U)
        println("   state.U[order=$(i-1)] @ $(Int64(pointer(s.U[i])))")
    end    
    println("   state.A          @ $(Int64(pointer(s.A)))")
end
"""
    haskeyandvalue(nt,key,val) 

Given a `NamedTuple` `nt` and a `Symbol` `key`, check that `nt[key]` exists and has value `val`

"""
haskeyandvalue(nt::NamedTuple,key::Symbol,val) = haskey(nt,key) ? nt[key] == val : false

