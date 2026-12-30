# dis.dis[ieletyp].index[iele].X|U|A[ieledof]       - disassembling model state into element dofs
# dis.dis[ieletyp].scale.Λ|X|U|A[ieledof]           - scaling each element type 
# dis.scaleΛ|X|U|A[imoddof]                         - scaling the model state
# dis.field  X|U|A[imoddof]                         - field of dofs in model state
# asm[iarray,ieletyp][ieledof|ientry,iele] -> idof|inz
# out.L1[α  ][αder     ][idof] -> gradient     α∈λxua
# out.L2[α,β][αder,βder][inz ] -> Hessian      α∈λxua, β∈λxua
const λxua   = 1:4
const λxu    = 1:3
const xua    = 2:4
const xu     = 2:3
const ind    = (Λ=1,X=2,U=3,A=4)
const nclass = length(ind) 

## Assembly of sparse for a single time step
arrnum(α  )  =          α
arrnum(α,β)  = nclass + β + nclass*(α-1) 


mutable struct Wanted{NDΛ,NDX,NDU,NDA}  
    L1 :: Vector{Vector{𝕓}}    # L1[α  ][αder     ]  α∈ λ,x,u,a
    L2 :: Matrix{Matrix{𝕓}}    # L2[α,β][αder,βder]
end  
function wantL1(vectors::Symbol,nder)
    vectors==:all || muscadeerror("Invalid vector spec in Wanted")
    return [ [true           for i=1:nder[α]] for α∈λxua]
end
function wantL1(vectors::Tuple,nder)
    L1   = [ [false          for i=1:nder[α]] for α∈λxua]
    for s ∈ vectors
        L1[s[1]][s[2]] = true
    end
    return L1
end
function wantL2(matrices::Symbol,nder)
    matrices==:all || muscadeerror("Invalid matrix spec Wanted")
    return [ [~(α==β==ind.Λ) for i=1:nder[α],j=1:nder[β]] for α∈λxua, β∈λxua]
end
function wantL2(matrices::Tuple,nder)
    L2   = [ [false          for i=1:nder[α],j=1:nder[β]] for α∈λxua, β∈λxua]
    for s ∈ matrices
        L2[s[1],s[2]][s[3],s[4]] = true
    end
    return L2
end
function Wanted{NDΛ,NDX,NDU,NDA}(vectors::Union{Symbol,Tuple},matrices::Union{Symbol,Tuple}) where{NDΛ,NDX,NDU,NDA} 
    nder = (NDΛ,NDX,NDU,NDA)
    return Wanted{NDΛ,NDX,NDU,NDA}(wantL1(vectors,nder),wantL2(matrices,nder))
end
mutable struct AssemblyDirect{NDΛ,NDX,OU,NDA}  <:Assembly
    L1 :: Vector{Vector{𝕣1      }}    # L1[α  ][αder     ]  α∈ λ,x,u,a
    L2 :: Matrix{Matrix{Sparse𝕣2}}    # L2[α,β][αder,βder]
end  
function prepare(::Type{AssemblyDirect},model,dis,wanted::Wanted{NDΛ,NDX,NDU,NDA}) where{NDΛ,NDX,NDU,NDA}
    dofgr    = (allΛdofs(model,dis),allXdofs(model,dis),allUdofs(model,dis),allAdofs(model,dis))
    ndof     = getndof.(dofgr)
    neletyp  = getneletyp(model)
    asm      = Matrix{𝕫2}(undef,nclass+nclass^2,neletyp) 
    nder     = (NDΛ,NDX,NDU,NDA)
    L1       = Vector{Vector{𝕣1}}(undef,4)
    for α∈λxua
        nα   = nder[α]
        av   = asmvec!(view(asm,arrnum(α),:),dofgr[α],dis)
        L1[α] = Vector{𝕣1}(undef,nα)
        for αder = 1:nα 
            if wanted.L1[α][αder] 
                L1[α][αder] = copy(av)
            end
        end
    end
    L2    = Matrix{Matrix{Sparse𝕣2}}(undef,4,4)
    for α∈λxua, β∈λxua
        am    = asmmat!(view(asm,arrnum(α,β),:),view(asm,arrnum(α),:),view(asm,arrnum(β),:),ndof[α],ndof[β])
        nα,nβ = nder[α], nder[β]
        L2[α,β] = Matrix{Sparse𝕣2}(undef,nα,nβ)
        for αder=1:nα,βder=1:nβ
            if wanted.L2[α,β][αder,βder] 
                L2[α,β][αder,βder] = copy(am)
            end
        end
    end
    out      = AssemblyDirect{NDΛ,NDX,NDU,NDA}(L1,L2)
    return out,asm,dofgr
end
function zero!(out::AssemblyDirect) 
    for L1∈out.L1 
        for i ∈ eachindex(L1)
            isassigned(L1,i) && zero!(L1[i])
        end
    end
    for L2∈out.L2 
        for i ∈ eachindex(L2)
            isassigned(L2,i) && zero!(L2[i])
        end
    end
end

function addin!{mission}(out::AssemblyDirect,asm,iele,scale,eleobj::Acost,A::SVector{Na},dbg) where{Na,mission} # addin Atarget element
    if     mission==:matrices     P=2
    elseif mission==:vectors      P=1
    end
    _,_,∂A  = variate{P}(A,scale=scale.A)   ####
    C,_     = getlagrangian(eleobj,∂A,nothing,dbg)
    ∇ₐC     = ∂{P,Na}(C)
    isassigned(out.L1[ind.A],1) && add_value!(out.L1[ind.A][1],asm[arrnum(ind.A)],iele,∇ₐC)
    if mission==:matrices
        isassigned(out.L2[ind.A,ind.A],1,1) && add_∂!{1}(out.L2[ind.A,ind.A][1,1],asm[arrnum(ind.A,ind.A)],iele,∇ₐC)
    end
end
function addin!{mission}(out::AssemblyDirect,asm,iele,scale,eleobj::Eleobj                ,Λ,X,U,A,t,Δt,SP,dbg) where{Eleobj,mission} 
         addin!{mission}(out::AssemblyDirect,asm,iele,scale,eleobj,no_second_order(Eleobj),Λ,X,U,A,t,Δt,SP,dbg)
end
function addin!{mission}(out::AssemblyDirect{NDΛ,NDX,NDU,NDA},asm,iele,scale,eleobj::Eleobj,no_second_order::Val{true}, 
                                Λ::NTuple{1   ,SVector{Nx}},
                                X::NTuple{NDX_,SVector{Nx}},
                                U::NTuple{NDU_,SVector{Nu}},
                                A::            SVector{Na} ,t,Δt,SP,dbg) where{mission,NDΛ,NDX,NDU,NDA,NDX_,NDU_,Nx,Nu,Na,Eleobj} 
    @assert NDX_≥NDX
    @assert NDU_≥NDU
    mat                = mission==:matrices

    if NDA == 1
        P,N,(∂X,∂U,∂A) = variate{1}((X,U,A),scale=(AllElements(scale.X),AllElements(scale.U),scale.A)) 
        R,FB           = getresidual(eleobj, ∂X,∂U,∂A,t,SP,dbg) 
    else
        P,N,(∂X,∂U)    = variate{1}((X,U ),scale=(AllElements(scale.X),AllElements(scale.U)))
        R,FB           = getresidual(eleobj, ∂X,∂U,  A,t,SP,dbg)
    end    
    R                  = R .* scale.X   #### 
    ∇L                 = ∂{P,N}(Λ[1]∘₁R)
    iλ                 = 1:Nx
    Lλ                 = out.L1[ind.Λ]
    isassigned(Lλ,1) && add_value!(Lλ[1] ,asm[arrnum(ind.Λ)],iele,R,iλ;Δt)   

    ndof               = (Nx, Nx, Nu, Na )
    nder               = (NDΛ,NDX,NDU,NDA)
    pβ                 = 0
    for β∈xua, βder=1:nder[β]
        iβ             = pβ.+(1:ndof[β])
        pβ            += ndof[β]
                Lβ     = out.L1[β      ]
        mat && (Lλβ    = out.L2[ind.Λ,β])
        mat && (Lβλ    = out.L2[β,ind.Λ])
        ##     isassigned(Lβ, βder  ) && add_value!(                Lβ[ βder  ],asm[arrnum(β      )],iele,∇L,   iβ;Δt) ####  Toggling this off allows convergence
        mat && isassigned(Lβλ,βder,1) && add_∂!{1,:plus,:transpose}(Lβλ[βder,1],asm[arrnum(β,ind.Λ)],iele, R,iλ,iβ;Δt)
        mat && isassigned(Lλβ,1,βder) && add_∂!{1                 }(Lλβ[1,βder],asm[arrnum(ind.Λ,β)],iele, R,iλ,iβ;Δt)
    end
end
struct   DirectXUA_lagrangian_addition!{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA} end
function DirectXUA_lagrangian_addition!{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA}(out,asm,L,iele,Δt,class=λxua) where{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA}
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
function addin!{mission}(out::AssemblyDirect{NDΛ,NDX,NDU,NDA},asm,iele,scale,eleobj::Eleobj,no_second_order::Val{false}, 
                           Λ::NTuple{1   ,SVector{Nx}},
                           X::NTuple{NDX_,SVector{Nx}},
                           U::NTuple{NDU_,SVector{Nu}},
                           A::            SVector{Na} ,t,Δt,SP,dbg) where{mission,NDΛ,NDX,NDU,NDA,NDX_,NDU_,Nx,Nu,Na,Eleobj} 
    @assert NDX_≥NDX
    @assert NDU_≥NDU
    if     mission==:matrices     P=2
    elseif mission==:vectors      P=1
    end
    if NDA == 1   
        _,_,(∂Λ,∂X,∂U,∂A) = variate{P}((Λ[1],X,U,A),scale=(scale.Λ,AllElements(scale.X),AllElements(scale.U),scale.A))
        L,FB              = getlagrangian(eleobj, ∂Λ,∂X,∂U,∂A,t,SP,dbg)
    else
        _,_,(∂Λ,∂X,∂U)  = variate{P}((Λ[1],X,U),scale=(scale.Λ,AllElements(scale.X),AllElements(scale.U)))
        L,FB            = getlagrangian(eleobj, ∂Λ,∂X,∂U,A  ,t,SP,dbg)
    end
    DirectXUA_lagrangian_addition!{mission,Nx,Nu,Na,NDΛ,NDX,NDU,NDA}(out,asm,L,iele,Δt)
end



function addin!{mission}(out::AssemblyDirect{NDΛ,NDX,NDU,NDA},asm,iele,scale,o::ElementCostAndConstraint{NSO,TargetElement,λxinod,λuinod},no_second_order::Val{true}, 
                           Λ::NTuple{1   ,SVector{Nx}},
                           X::NTuple{NDX_,SVector{Nx}},
                           U::NTuple{NDU_,SVector{Nu}},
                           A::            SVector{Na} ,t,Δt,SP,dbg) where{mission,NDΛ,NDX,NDU,NDA,NSO,TargetElement,λxinod,λuinod,NDX_,NDU_,Nx,Nu,Na} 
    @assert NDX_≥NDX   # NDX_ what the State has. NDX what the solver requires
    @assert NDU_≥NDU

    iλX,ieX,iλU,ieU,_,_  = dofpartition(typeof(o)) # Lag mults for X-constraints, Xdofs of target element, Lag mults for U-constraints, Udofs of target element
    Nλx                  = length(iλX)
    N∂                   = Nx*NDX_+Nu*NDU_+Na*NDA # differentiation of L wrt Λ done the har way, since we compute R
    ndof                 = (Nx,Nx, Nu, Na )    ####
    nder                 = (0, NDX_,NDU_,NDA)
    mat                  = mission == :matrices
    P                    = mat ? 2 : 1
    R                    = mat ? MVector{Nx,∂ℝ{1,N∂,𝕣}}(undef) : MVector{Nx,𝕣}(undef)

    
    if     NDA == 1      # traverse target element to get R[ieX] and eleres
        class            = xua
        _,_,(∂X,∂U,∂A)   = variate{1}((X,U,A),scale=(AllElements(scale.X),AllElements(scale.U),scale.A))
        ∂eX              = getsomedofs(∂X,ieX) 
        ∂eU              = getsomedofs(∂U,ieU) 
        R[ieX],FB,eleres = getresidual(o.eleobj, ∂eX,∂eU,∂A,t,SP,(;dbg...,via=:ElementDofAndCoonstraintAccelerator),o.req.eleres)  
    elseif NDA == 0
        class            = xu
        _,_,(∂X,∂U)      = variate{1}((X,U  ),scale=(AllElements(scale.X),AllElements(scale.U)        ))
        ∂eX              = getsomedofs(∂X,ieX) 
        ∂eU              = getsomedofs(∂U,ieU) 
        R[ieX],FB,eleres = getresidual(o.eleobj, ∂eX,∂eU, A,t,SP,(;dbg...,via=:ElementDofAndConstraintAccelerator),o.req.eleres)  
    end
    eleres_e             = revariate{P}(eleres)                     # eleres is adiffed to order 1
    eleres_P             = to_order{P,N∂}(eleres)                   # set up shop for chainrule

    if o.gap ≠ nothing     # if we have any X- or U-constraints, compute `gap` from eleres, adiffed to 1st order in X,U,A
        mode             = o.mode(t)
        γ                = default{:γ}(SP,0.)
        gap_e            = o.gap(eleres_e,t,o.gapargs...)
        gap              = chainrule(gap_e,eleres_P)   # compute gap to order P because of U-constraints - unnecessary for X-constraints
    else
        mode,gap         = nothing,nothing
    end
    for iλXᵢ ∈ iλX       # handle X-constraints to get R[iλX]
        mᵢ               = mode[iλXᵢ]
        gapᵢ             = to_order{P-1,N∂}(gap[iλXᵢ])
        gapᵢ∂x           = ∂{P,N∂}(gap[iλXᵢ])[ieX]
        λXᵢ              = to_order{P-1,N∂}(∂0(∂X)[iλXᵢ])
        if       mᵢ==:equal;    R[iλXᵢ] = -         gapᵢ   ;   R[ieX] .-= λXᵢ .* gapᵢ∂x     
        elseif   mᵢ==:positive; R[iλXᵢ] = -∂KKT(λXᵢ,gapᵢ,γ);   R[ieX] .-= λXᵢ .* gapᵢ∂x 
        elseif   mᵢ==:off;      R[iλXᵢ] = -     λXᵢ                                
        end
    end

    R                  .*= scale.X  # scale R 
    ∇L                   = ∂{P,N∂}(Λ[1]∘₁R)

    Lλ                   = out.L1[ind.Λ] # add in Lλ (aka R), Lβλ, Lλβ.  All other Lα and Lαβ added by DirectXUA_lagrangian_addition! with NDΛ=0
    isassigned(Lλ,1) && add_value!(Lλ[1] ,asm[arrnum(ind.Λ)],iele,R;Δt) 
    iλ                   = 1:Nx
    pβ                   = 0
    for β∈class, βder=1:nder[β]
        iβ               = pβ.+(1:ndof[β])
        pβ              += ndof[β]
               Lβ        = out.L1[β      ]
        mat && (Lλβ      = out.L2[ind.Λ,β])
        mat && (Lβλ      = out.L2[β,ind.Λ])
        ##     isassigned(Lβ, βder  ) && add_value!(                Lβ[ βder  ],asm[arrnum(β      )],iele,∇L,   iβ;Δt) ####  Toggling this off allows convergence
        mat && isassigned(Lβλ,βder,1) && add_∂!{1,:plus,:transpose}(Lβλ[βder,1],asm[arrnum(β,ind.Λ)],iele, R,iλ,iβ;Δt)
        mat && isassigned(Lλβ,1,βder) && add_∂!{1                 }(Lλβ[1,βder],asm[arrnum(ind.Λ,β)],iele, R,iλ,iβ;Δt)
    end

    L                    = ∂0(Λ)∘₁R # where Λ is not addiffed, terms lost due to this have been handled above

    if typeof(o.cost)    ≠ Nothing  # costs on element results
        cost_e           = o.cost(eleres_e,t,o.costargs...)         #             with Pth order derivative of cost wrt eleres_e
        cost             = chainrule(cost_e,eleres_P)               # approximate with Pth order derivative of cost wrt X,U,A
        L               += cost
    else
        cost             = nothing
    end

    for iλUᵢ ∈ iλU   # U-constraints
        mᵢ               = mode[Nλx+iλUᵢ] 
        λUᵢ              = to_order{P,N∂}(∂0(∂U)[iλUᵢ])   # λUᵢ,  adiffed wrt X,U,A, to order P
        gapᵢ             = gap[Nλx+iλUᵢ]                  # gap is already to order 1→P
        L -=if   mᵢ==:equal;        λUᵢ*gapᵢ     
        elseif   mᵢ==:positive; KKT(λUᵢ,gapᵢ,γ) 
        elseif   mᵢ==:off;      .5*(λUᵢ*λUᵢ    ) 
        end
    end

    local ☼eleres,☼cost,☼mode,☼gap
    DirectXUA_lagrangian_addition!{mission,Nx,Nu,Na,0,NDX,NDU,NDA}(out,asm,L,iele,Δt)
end



## Assembly of bigsparse for all time steps at once
function makepattern(NDA,nstep,out) 
    # Looking at all steps, class, order of fdiff and Δstep, for rows and columns: which blocks are actualy nz?
    # return a sparse matrix of sparse matrices
    maxblock = 1 + sum(nstep)*90  
    αblk     = 𝕫1(undef,maxblock)
    βblk     = 𝕫1(undef,maxblock)
    nz       = Vector{Sparse𝕣2}(undef,maxblock)
    nblock   = 0
    cumblk   = 0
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
                                        αblk[nblock]=cumblk+3*(istep+iα.Δs-1)+α
                                        βblk[nblock]=cumblk+3*(istep+iβ.Δs-1)+β
                                        nz[  nblock]=Lαβ[1,1]  
                                    end
                                end
                            end
                        end 
                    end
                end
            end
        end
        cumblk += 3*nstep[iexp]
    end   

    if NDA==1
        Ablk = 3*sum(nstep)+1
        nblock +=1
        αblk[nblock] = Ablk                      
        βblk[nblock] = Ablk                    
        nz[  nblock] = out.L2[ind.A,ind.A][1,1]
        cumblk = 0
        for iexp     = 1:length(nstep)
            for istep = 1:nstep[iexp]
                for α∈λxu 
                    # loop over derivatives and finitediff is optimized out, as time derivatives will only 
                    # be added into superbloc already reached by non-derivatives. No, it's not a bug...
                    Laα = out.L2[ind.A,α]
                    if size(Laα,1)>0 && isassigned(Laα,1)
                        nblock += 1
                        αblk[nblock] = Ablk                
                        βblk[nblock] = cumblk+3*(istep-1)+α          
                        nz[  nblock] = out.L2[ind.A,α][1,1]
                        nblock += 1
                        αblk[nblock] = cumblk+3*(istep-1)+α            
                        βblk[nblock] = Ablk                  
                        nz[  nblock] = out.L2[α,ind.A][1,1]  
                    end
                end
            end
            cumblk += 3*nstep[iexp]
        end
    end
    u    = unique(i->(αblk[i],βblk[i]),1:nblock)

    return sparse(αblk[u],βblk[u],nz[u])   
end
function preparebig(NDA,nstep,out) 
    # create an assembler and allocate for the big linear system
    pattern                  = makepattern(NDA,nstep,out)
    # Muscade.spypattern(pattern)
    Lvv,Lvvasm,Lvasm,Lvdis   = prepare(pattern)
    Lv                       = 𝕣1(undef,size(Lvv,1))
    return Lvv,Lv,Lvvasm,Lvasm,Lvdis
end
struct assemblebig!{mission} end
function assemblebig!{mission}(Lvv,Lv,Lvvasm,Lvasm,asm,model,dis,out::AssemblyDirect{NDΛ,NDX,NDU,NDA},state,nstep,Δt,SP,dbg) where{mission,NDΛ,NDX,NDU,NDA}
    zero!(Lvv)
    zero!(Lv )
    cumblk = 0
    if NDA==1
        Ablk = 3sum(nstep)+1  
        assembleA!{mission}(out,asm,dis,model,state[1][1],(;dbg...,asm=:assemblebig!)) 
        La, Laa = out.L1[ind.A], out.L2[ind.A,ind.A]
        isassigned(La ,1  ) && addin!(Lvasm ,Lv ,out.L1[ind.A      ][1  ],Ablk     )  
        isassigned(Laa,1,1) && addin!(Lvvasm,Lvv,out.L2[ind.A,ind.A][1,1],Ablk,Ablk)
    end    
    class = NDA==1 ? λxua : λxu
    for iexp = 1:length(nstep)
        for istep = 1:nstep[iexp]
            state[iexp][istep].SP   = SP
            assemble!{mission}(out,asm,dis,model,state[iexp][istep],idmult,(;dbg...,asm=:assemblebig!,step=istep))
            for β∈class
                Lβ = out.L1[β]
                for βder = 1:size(Lβ,1)
                    if isassigned(Lβ,βder)
                        s    = Δt[iexp]^(1-βder)
                        for iβ ∈ finitediff(βder-1,nstep[iexp],istep)  # TODO transpose or not? Potential BUG to be revealed when cost on time derivative of X or U
                            βblk = β==ind.A ? Ablk : cumblk+3*(istep+iβ.Δs-1)+β
                            addin!(Lvasm,Lv ,Lβ[βder],βblk,iβ.w*s) 
                        end
                    end
                end
            end
            for α∈class, β∈class
                Lαβ = out.L2[α,β]
                for αder=1:size(Lαβ,1), βder=1:size(Lαβ,2)
                    if isassigned(Lαβ,αder,βder)
                        s    = Δt[iexp]^(2-αder-βder)
                        for iα∈finitediff(αder-1,nstep[iexp],istep), iβ∈finitediff(βder-1,nstep[iexp],istep) # No transposition here, that's thoroughly checked against decay.
                            αblk = α==ind.A ? Ablk : cumblk+3*(istep+iα.Δs-1)+α
                            βblk = β==ind.A ? Ablk : cumblk+3*(istep+iβ.Δs-1)+β
                            addin!(Lvvasm,Lvv,Lαβ[αder,βder],αblk,βblk,iα.w*iβ.w*s) 
                        end
                    end
                end
            end
        end 
        cumblk += 3*nstep[iexp] 
    end 
end
function decrementbig!(state,nΔ,Lvasm,dofgr,Δv,nder,Δt,nstep) 
    nΔ                      .= 0.
    cumblk                   = 0
    for iexp                 = 1:length(nstep)
        for istep            = 1:nstep[iexp]    
            for β            ∈ λxu
                for βder     = 1:nder[β]
                    s        = Δt[iexp]^(1-βder)
                    for iβ   ∈ finitediff(βder-1,nstep[iexp],istep)
                        βblk = cumblk+3*(istep+iβ.Δs-1)+β   
                        Δβ   = disblock(Lvasm,Δv,βblk)
                        decrement!(state[iexp][istep],βder,Δβ.*iβ.w*s,dofgr[β])
                        if βder==1 
                            nΔ[β] = max(nΔ[β],norm(Δβ,∞)) 
                        end
                    end
                end
            end
        end
        cumblk += 3*nstep[iexp]
    end    
    if nder[4]==1 # NDA==1
        Δa                = disblock(Lvasm,Δv,3*sum(nstep)+1)
        nΔ[ind.A]         = norm(Δa,∞)
        decrement!(state[1][1],1,Δa,dofgr[ind.A]) # all states share same A, so decrement only once
    end
end

"""
    setprimerderivatives!(state,Δt,nstep)

For a primer provided as a trajectory (`Vector{Vector{State}}`), compute the time
derivatives stored in `state[iexp][istep].X[2:end]` and `.U[2:end]` by finite
differencing the values `X[1]` and `U[1]` along each experiment's time range,
using the same one-sided/central kernels as the assembly (`finitediff`), scaled
by `Δt^-(ider-1)`.

For a constant primer (`Vector{State}` replicated over steps) the derivatives
are correctly zero and must not be touched: the caller only invokes this for
trajectory primers.

Requires `nstep[iexp] ≥ 6` whenever any derivative is needed (order ≥ 1), as
per the contract of `finitediff`.
"""
function setprimerderivatives!(state,Δt,nstep)
    for iexp = 1:length(nstep)
        n           = nstep[iexp]
        primerᵢ     = state[iexp][1]
        nXder,nUder = length(primerᵢ.X), length(primerᵢ.U)
        (nXder≤1 && nUder≤1) && continue
        n  <  6 && muscadeerror(@sprintf("primerstate trajectory for experiment %3d has only %3d steps, but at least 6 are required to finite-difference its time derivatives. Provide a longer trajectory, or a constant primer.",iexp,n)) 
        nX,nU       = length(primerᵢ.X[1]), length(primerᵢ.U[1])
        for ider = 2:nXder
            for istep = 1:n
                d = zeros(nX)
                for fd ∈ finitediff(ider-1,n,istep)
                    d .+= fd.w .* state[iexp][istep+fd.Δs].X[1]
                end
                state[iexp][istep].X[ider] .= d ./ Δt[iexp]^(ider-1)
            end
        end
        for ider = 2:nUder
            for istep = 1:n
                d = zeros(nU)
                for fd ∈ finitediff(ider-1,n,istep)
                    d .+= fd.w .* state[iexp][istep+fd.Δs].U[1]
                end
                state[iexp][istep].U[ider] .= d ./ Δt[iexp]^(ider-1)
            end
        end
    end
    return
end



"""
	DirectXUA{OX,OU,IA}

A non-linear direct solver for FEM-constrained optimisation.

An analysis is carried out by a call with the following syntax:

```
stateXUA         = solve(DirectXUA{OX,OU,IA};primerstate=[initialstateXUA],time=[T]);
```

The solver does not yet support interior point methods. 

# Parameters
- `OX`                0 for static analysis
                      1 for first order problems in time (viscosity, friction, measurement of velocity)
                      2 for second order problems in time (inertia, measurement of acceleration) 
- `OU`                0 for white noise prior to the unknown load process
                      2 otherwise
- `IA`                0 for XU problems (variables of class `A` will be unchanged)
                      1 for XUA problems                                                  

# Named arguments
- `dbg=(;)`           a named tuple to trace the call tree (for debugging).
- `verbose=true`      set to false to suppress printed output (for testing).
- `silenterror=false` set to true to suppress print out of error (for testing).
- `primerstate`       an `AbstractVector` of `State` (1) or an `AbstractVector` of `Vector{State}` (2).
                      It does not provide initial conditions for the problem, but an initial guess for the iterative solver.
                      As DirectXUA solves multiple experiments at once, the i-th element of `primerstate` is an initial guess for the i-th experiment.
                      If provided with (1), the i-th initial guess is constructed internally by replicating the i-th input `State` for each
                      timestep of the i-th timerange (see `time`). Being constant in time, its time derivatives are correctly zero.
                      If provided with (2), the i-th initial guess is the input `Vector{State}`, if the length corresponds to the i-th
                      timerange (see `time`). Only the values `X[1]` and `U[1]` are used: in case the boolean `setderivatives` is true, the time derivatives of the primer are
                      computed internally by finite differences over the trajectory (which requires at least 6 steps per experiment).
                      By convention the Adofs for building this primer are taken from the first experiment, first state.
- `time`              an `AbstractVector` (of same length as `primerstate`) of `AbstractRange` 
                      of times at which to compute the steps, one for each experiment.  Example: 0:0.1:5.                       
- `maxiter=50`        maximum number of Newton-Raphson iterations. 
- `maxΔλ=1e-5`        convergence criteria: the ∞-norm of the scaled `Λ` increment.
- `maxΔx=1e-5`        convergence criteria: the ∞-norm of the scaled `X` increment. 
- `maxΔu=1e-5`        convergence criteria: the ∞-norm of the scaled `U` increment. 
- `maxΔa=1e-5`        convergence criteria: the ∞-norm of the scaled `A` increment.
- `saveiter=false`    set to true so that the output `state` contains the states 
                      at each Newton-Raphson iteration (for debugging 
                      non-convergence). 
- `setderiv=true`     if true, recompute the derivatives of the initial primer trajectory with finite differences. Else, let the derivatives be the one inputed with the initial primer. 
Setting the following flags to `true` will improve the sparsity of the system. But setting
a flag to `true` when the condition isn't met causes the Hessian to be wrong, which is detrimental for convergence.                      
- `Xwhite=false`      `true` if response measurement error is a white noise process.
- `XUindep=false`     `true` if response measurement error is independant of `U`
- `UAindep=false`     `true` if `U` is independant of `A`
- `XAindep=false`     `true` if response measurement error is independant of `A`

# Output

- `state`, where `state[iexp][itime]` contains the state of the optimized model at each of these steps, or if `saveiter=true` then `state[iiter][iexp][itime]` is a state.

See also: [`solve`](@ref), [`initialize!`](@ref), [`SweepX`](@ref), [`FreqXU`](@ref)
"""
struct DirectXUA{OX,OU,IA} <: AbstractSolver end 
function solve(::Type{DirectXUA{OX,OU,IA}},pstate,verbose::𝕓,dbg;
    time::AbstractVector{AR},
    primerstate::Union{Nothing,AbstractVector},
    maxiter::ℤ=50,
    maxΔλ::ℝ=1e-5,maxΔx::ℝ=1e-5,maxΔu::ℝ=1e-5,maxΔa::ℝ=1e-5,
    saveiter::𝔹=false,
    setderiv::𝔹=true,
    wanted::Wanted=Wanted{1,OX+1,OU+1,IA}(:all,:all)) where{OX,OU,IA,AR<:AbstractRange{𝕣}}

    #  Mostly constants
    local LU
    nexp,nstep,Δt         = length(time),length.(time),step.(time)
    γ                     = 0.
    nder                  = (1,OX+1,OU+1,IA)
    if IA==1  nΔ, maxΔ     = 𝕣1(undef,4), [maxΔλ,maxΔx,maxΔu,maxΔa] 
    else      nΔ, maxΔ     = 𝕣1(undef,3), [maxΔλ,maxΔx,maxΔu      ] 
    end
    
    # State storage
    S                     = State{1,OX+1,OU+1,@NamedTuple{γ::Float64,iter::Int64}}
    state                 = [Vector{S}(undef,nstep[iexp]) for iexp=1:nexp] # state[iexp][istep]
    if eltype(primerstate) <: Muscade.State
        model,dis,Ainit = primerstate[1].model, primerstate[1].dis, copy(primerstate[1].A) 
    else
        model,dis,Ainit = primerstate[1][1].model, primerstate[1][1].dis, copy(primerstate[1][1].A)
    end

    # Test input dimension compatibility
    length(primerstate)== nexp || muscadeerror("primerstate length must be equal to the number of experiments")

    for (iexp,primerstateᵢ) ∈ enumerate(primerstate)
        for (istep,timeᵢ) = enumerate(time[iexp])
            if eltype(primerstate) <: Muscade.State
                # Case where primerstate is an AbstractVector of State. A primer trajectory of state is created from a repetition of this state.
                primer = primerstateᵢ
            else
                # Case where primerstate is already an AbstractVector of Vector{State}.
                length(primerstateᵢ)== nstep[iexp] || muscadeerror("trajectories in `primerstate` vector must match their associated time grid in `time` vector")
                primer = primerstateᵢ[istep]
            end
            state[iexp][istep] = State{1,OX+1,OU+1}(timeᵢ,deepcopy(primer.Λ),deepcopy(primer.X),deepcopy(primer.U),Ainit,(γ=0.,iter=1),model,dis)
        end
    end
    # Trajectory primer: the user provides values only; compute the matching
    # time derivatives so the primer is kinematically consistent.
    if (!(eltype(primerstate) <: Muscade.State) && (setderiv))
        setprimerderivatives!(state,Δt,nstep)
    end

    if saveiter
        stateiter         = Vector{Vector{Vector{S}}}(undef,maxiter) # stateiter[iiter][iexp][istep] 
        pstate[]          = stateiter
    else
        pstate[]          = state                                                                            
    end    

    # Prepare assembler
    verbose && @printf("\n    Preparing assembler\n")
    out,asm,dofgr         = prepare(AssemblyDirect,model,dis,wanted)          # mem and assembler for system at any given step
    assemble!{:matrices}(out,asm,dis,model,state[1][1],idmult,(;dbg...,solver=:DirectXUA,phase=:sparsity))    # create a sample "out" for preparebig
    Lvv,Lv,Lvvasm,Lvasm,Lvdis = preparebig(IA,nstep,out)                                   # mem and assembler for big system
    cLvv                  = copy(Lvv)
    for iter              = 1:maxiter
        verbose && @printf("\n    Iteration %3d\n",iter)

        verbose && @printf("        Assembling")
        SP = (γ=γ,iter=iter)
        assemblebig!{:matrices}(Lvv,Lv,Lvvasm,Lvasm,asm,model,dis,out,state,nstep,Δt,SP,(;dbg...,solver=:DirectXUA,iter=iter))
        sparser!(cLvv,Lvv,1e-20) # TODO user defined parameter
        verbose && @printf(", solving")
        try 
            LU = lu(cLvv) 
        catch 
            verbose && @printf("\n")
            muscadeerror("Lvv matrix factorization failed");
        end
        Δv               = LU\Lv # use ldiv! to save allocation

        verbose && @printf(", decrementing.\n")
        decrementbig!(state,nΔ,Lvdis,dofgr,Δv,nder,Δt,nstep)
        if saveiter
            stateiter[iter]     = deepcopy.(state) # deep, to avoid common A across iterations
        end
        verbose          && @printf(  "        maxₜ(|ΔΛ|)=%7.1e ≤ %7.1e  \n",nΔ[ind.Λ],maxΔ[ind.Λ])
        verbose          && @printf(  "        maxₜ(|ΔX|)=%7.1e ≤ %7.1e  \n",nΔ[ind.X],maxΔ[ind.X])
        verbose          && @printf(  "        maxₜ(|ΔU|)=%7.1e ≤ %7.1e  \n",nΔ[ind.U],maxΔ[ind.U])
        verbose && IA==1 && @printf(  "             |ΔA| =%7.1e ≤ %7.1e  \n",nΔ[ind.A],maxΔ[ind.A])
        if all(nΔ.≤maxΔ)  
            verbose      && @printf("\n    Converged in %3d iterations.\n",iter)
            verbose      && @printf(  "    nel=%d, nvar=%d, nstep=%d\n",getnele(model),length(Lv),sum(nstep))
            break#out of iter
        end
        iter<maxiter || muscadeerror(@sprintf("no convergence after %3d iterations. \n",iter))
    end # for iter
    return
end