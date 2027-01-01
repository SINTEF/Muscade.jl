
struct   DirectXUAsensitivity_lagrangian_addition!{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA} end
function DirectXUAsensitivity_lagrangian_addition!{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA}(out,asm,L,iele,Δt,class=λxua) where{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA}
    if     mission==:matrices     P=2
    elseif mission==:vectors      P=1
    end
    ndof         = (Nx, Nx, Nu, Na)
    nder         = (NDΛ,NDX,NDU,NDA)
    Np           = npartial(L)
    @assert Np   == Nx*NDΛ + Nx*NDX + Nu*NDU + Na*NDA # number of partials
    ∇L           = ∂{P,Np}(L)
    pα           = 0   # points into the partials, 1 entry before the start of relevant partial derivative in α,ider-loop
    for α∈class, αder=1:nder[α]   # we must loop over all time derivatives to correctly point into the adiff-partials...
        iα       = pα.+(1:ndof[α])
        pα      += ndof[α]
        Lα       = out.L1[α]
        isassigned(Lα,αder) && add_value!(Lα[αder] ,asm[arrnum(α)],iele,∇L,iα;Δt)
        if mission==:matrices
            pβ       = 0
            for β∈class, βder=1:nder[β]
                iβ   = pβ.+(1:ndof[β])
                pβ  += ndof[β]
                Lαβ  = out.L2[α,β]
                isassigned(Lαβ,αder,βder) && add_∂!{1}(Lαβ[αder,βder],asm[arrnum(α,β)],iele,∇L,iα,iβ;Δt)
            end
        end
    end
end    

## Assembly of bigsparse for all time steps at once
function makesensitivitypattern(nstep,out) 
    # Looking at all steps, class, order of fdiff and Δstep, for rows and columns: which blocks are actualy nz?
    # return a sparse matrix of sparse matrices
    ℓλxu = length(λxu) # 3
    maxblock = 1 + sum(nstep)*90  
    αblk     = 𝕫1(undef,maxblock)
    βblk     = 𝕫1(undef,maxblock)
    nz       = Vector{Sparse𝕣2}(undef,maxblock)

    nblock   = 0
    cumstep   = 0
    for iexp = 1:length(nstep)
        for istep = 1:nstep[iexp]
            for     α∈λxu 
                for β∈λxu
                    Lαβ = out.L2[α,β]
                    for     αder = 1:size(Lαβ,1)
                        for βder = 1:size(Lαβ,2)
                            if isassigned(Lαβ,αder,βder)
                                for     iα ∈ finitediff(αder-1,nstep[iexp],istep)
                                    for iβ ∈ finitediff(βder-1,nstep[iexp],istep)
                                        nblock += 1   
                                        αblk[nblock]=ℓλxu*(cumstep+istep+iα.Δs-1)+α
                                        βblk[nblock]=ℓλxu*(cumstep+istep+iβ.Δs-1)+β
                                        nz[  nblock]=Lαβ[1,1] 
        end end end end end end end end                                    
        cumstep += nstep[iexp]
    end   
    u           = unique(i->(αblk[i],βblk[i]),1:nblock)
    Lvv_pattern = sparse(αblk[u],βblk[u],nz[u]) 


    nblock = 0
    cumstep = 0
    for iexp = 1:length(nstep)
        for istep = 1:nstep[iexp]
            for α∈λxu 
                # loop over derivatives and finitediff is optimized out, as time derivatives will only 
                # be added into superbloc already reached by non-derivatives. No, it's not a bug...
                Lαa = out.L2[α],ind.A
                if size(Lαa,1)>0 && isassigned(Lαa,1)
                    nblock += 1
                    αblk[nblock] = ℓλxu*(cumstep+istep-1)+α            
                    βblk[nblock] = 1                  
                    nz[  nblock] = out.L2[α,ind.A][1,1]  
                end
            end
        end
        cumstep += nstep[iexp]
    end
    u    = unique(i->(αblk[i],βblk[i]),1:nblock)
    Lva_pattern = sparse(αblk[u],βblk[u],nz[u])

    return Lvv_pattern,Lva_pattern   
end
function preparesensitivitybig(nstep,out) 
    Lvv_pattern,Lva_pattern = makesensitivitypattern(nstep,out)
    Lvv,Lvvasm,_,Lvdis      = prepare(Lvv_pattern)
    Lva,Lvaasm,_,Ladis      = prepare(Lva_pattern) 
    Laa                     = copy(out.L2[ind.A,ind.A][1,1])
    return Lvv,Lva,Laa,Lvvasm,Lvaasm,Lvdis,Ladis,        Lvv_pattern,Lva_pattern
end
function assemblesensitivitybig!(Lvv,Lva,Laa,Lvvasm,Lvaasm,asm,model,dis,out::AssemblyDirect{NDΛ,NDX,NDU,1},state,nstep,Δt,SP,dbg) where{mission,NDΛ,NDX,NDU}
    ℓλxu = length(λxu) # 3
    zero!(Lvv)
    zero!(Lva)   
    zero!(Laa)   
    cumstep = 0
    assembleA!{:matrices}(out,asm,dis,model,state[1][1],(;dbg...,asm=:assemblebig!)) 
    Laa .= out.L2[ind.A,ind.A][1,1]

    for iexp ∈ eachindex(nstep)
        for istep = 1:nstep[iexp]
#            state[iexp][istep].SP   = SP
            assemble!{:matrices}(out,asm,dis,model,state[iexp][istep],idmult,(;dbg...,asm=:assemblebig!,step=istep))
            Laa .+= out.L2[ind.A,ind.A][1,1]*Δt[iexp]
            for α∈λxu
                Lαa = out.L2[α,ind.A]
                for αder = 1:size(Lαa,1)
                    if isassigned(Lαa,αder,1)
                        s    = Δt[iexp]^(1-αder)
                        for iα ∈ finitediff(αder-1,nstep[iexp],istep)  
                            αblk = ℓλxu*(cumstep+istep+iα.Δs-1)+α
                            addin!(Lvaasm,Lva ,Lαa[αder,1],αblk,1,iα.w*s) 
                        end
                    end
                end
            end
            for α∈λxu, β∈λxu
                Lαβ = out.L2[α,β]
                for αder=1:size(Lαβ,1), βder=1:size(Lαβ,2)
                    if isassigned(Lαβ,αder,βder)
                        s    = Δt[iexp]^(2-αder-βder)
                        for iα∈finitediff(αder-1,nstep[iexp],istep), iβ∈finitediff(βder-1,nstep[iexp],istep) # No transposition here, that's thoroughly checked against decay.
                            αblk =  ℓλxu*(cumstep+istep+iα.Δs-1)+α
                            βblk =  ℓλxu*(cumstep+istep+iβ.Δs-1)+β
                            addin!(Lvvasm,Lvv,Lαβ[αder,βder],αblk,βblk,iα.w*iβ.w*s) 
                        end
                    end
                end
            end
        end 
        cumstep += nstep[iexp] 
    end 
end

function assemblebigblocks(state,wanted,dbg)
    model = state[1][1].model
    dis   = state[1][1].dis
    nexp  = length(state)
    nstep = length.(state)
    Δt    = [stateᵢ[2].time-stateᵢ[1].time for stateᵢ∈state]
    SP    = (;)

    out,asm,dofgr         = prepare(AssemblyDirect,model,dis,wanted)          # mem and assembler for system at any given step
    assemble!{:matrices}(out,asm,dis,model,state[1][1],idmult,dbg)    # create a sample "out" for preparebig
    Lvv,Lva,Laa,Lvvasm,Lvaasm,Lvdis,Ladis,    Lvv_pattern,Lva_pattern = preparesensitivitybig(nstep,out)
    assemblesensitivitybig!(Lvv,Lva,Laa,Lvvasm,Lvaasm,asm,model,dis,out,state,nstep,Δt,SP,dbg)
    return Lvv,Lva,Laa,Lvdis,Ladis    
end

#=
    what is the effect of scaling?

    LU = ...Lvv

    for ia    = 1:nAdof
        make Lvaᵢ full
        Va    = LU\Lvaᵢ
        Laaᵢ -= Lva'∘Va 
    end   
    for ia    = 1:neig 
        find eigenvectors Δaᵢ corresponding to i-lowest eigenvalue eᵢ of Laa
        σᵢ    = 1/√eᵢ
        Δvᵢ   = LU\(Lva∘Δaᵢ)
        printed report of (Δaᵢ,σᵢ) 
        dissassemble the exps and steps, package into increments
    end    

 =#

struct DirectXUAsensitivity{OX,OU} <: AbstractSolver end 
function solve(::Type{DirectXUAsensitivity{OX,OU}},pout,verbose::𝕓,dbg;
    linearisationstate,wanted::Wanted=Wanted{1,OX+1,OU+1,1}(:all,:all),
    droptol::ℝ=1e-20) where{OX,OU}
    #nder  = (1,OX+1,OU+1,1)
    Lvv,Lav,Laa,Lvdis,Ladis = assemblebigblocks(linearisationstate,wanted,(;dbg...,solver=:DirectXUAsensitivity))

    sparser!(Lvv,droptol)
    sparser!(Lva,droptol)
    sparser!(Laa,droptol)

    try 
        LU = lu(cLvv) 
    catch 
        verbose && @printf("\n")
        muscadeerror("Lvv matrix factorization failed");
    end


    return
end