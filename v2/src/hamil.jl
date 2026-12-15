

#import Base.size
#size(x::Nothing,y::Int)::Int = 1

#tstage_check(ostg,stage,stages)::Bool = (ostg==stage) || ( 1  ≥ 1   &&   3  > 1)
ttstage_check(ostg,stage,stages)::Bool = (ostg==stage) || (ostg≥stage&&stages < 3)

function enact(val::Float64,O::Op,ψ::Psi,wvs::Eigs,UR::SparseMatrixCSC{Float64,Int}
               )::SparseMatrixCSC{NUMTYPE,Int}
   out = Diagonal(fill(0.5*O.val*val,ψ.R.lng))
   @inbounds for i ∈ eachindex(O.rf)
      out *= eval_rop(O.rf[i],ψ.R)
   end
   #out = sand(out,UR)
   if !iszero(length(O.tf))#!isnothing(O.tf)
      if !isnothing(wvs.ttp) 
         tpart = sparse(I, size(wvs.ttp.vecs,1), size(wvs.ttp.vecs,1))
      else
         tpart = sparse(I,dgen(ψ.T.mc)^ψ.T.topcnt,dgen(ψ.T.mc)^ψ.T.topcnt)
      end
      @inbounds for i ∈ eachindex(O.tf)
         #part = eval_top(O.tf[i], ψ.T, wvs.top)
         #tpart = tpart*part
         tpart *= eval_top(O.tf[i], ψ.T, wvs.top)
      end # top op for 
      if stage_allow(wvs.ttp)
         tpart = sand(tpart, wvs.ttp.vecs[:,:, ψ.σ] )
      end #top-top if
      out = kron(tpart,out)
   elseif isnothing(wvs.ttp)
      out = kron(I(ψ.T.l), out)
   else # !isnothing(wvs.ttp.vals)
      out = kron(I(size(wvs.ttp.vals,1)),out)
   end #tor if
   #if
   #end vib
#   droptol!(out,1e-11)
#   tplus!(out)#val gets multiplied by 0.5 in advance of this
   return out
end
function enact_0(T::Term, ψ::Psi, wvs::Eigs,
                 UR::SparseMatrixCSC{Float64,Int})::SparseMatrixCSC{NUMTYPE,Int}
   out = enact(T.val, T.ops[1], ψ,wvs, UR)
   @inbounds for i ∈ 2:T.l
 #     if isone(ψ.R.J)&&isone(ψ.σ)
 #        @show T.nam
 #     end
      out += enact(T.val, T.ops[i], ψ,wvs, UR)
   end
#   return droptol!(out, 1e-11)
   return out
end

function enact_1t(O::Op,ψ::TPsi)::SparseMatrixCSC{NUMTYPE,Int}
   out = Diagonal(fill(0.5*O.val,ψ.l))
   @inbounds for i ∈ eachindex(O.tf)
      out *= eval_top(O.tf[i], ψ)
   end
#   droptol!(out,1e-11)
   return out
end
function enact_1t(T::Term, ψ::TPsi, topid::Int)::SparseMatrixCSC{NUMTYPE,Int}
   if T.ops[1].tf[1].q==topid
      out = enact_1t(T.ops[1], ψ)
   else
      out = spzeros(ψ.l,ψ.l)
   end
   @inbounds for i ∈ 2:T.l
      if T.ops[i].tf[1].q==topid
         out += enact_1t(T.ops[i], ψ)
      end # if
   end # for
   return T.val .*out #droptol!(T.val .*out, 1e-11)
end

function enact_tt(O::Op,ψ::TTPsi,wvs::Eigs)::SparseMatrixCSC{NUMTYPE,Int}
   out = Diagonal(fill(0.5*O.val, size(wvs.ttp.vecs,1)))
   @inbounds for i ∈ eachindex(O.tf)
      tid = O.tf[i].q
      #σid = σ2ind(ψ.tps[O.tf[i].q].σ, tid,ψ.tps[O.tf[i].q].nf)
      #part = eval_top(O.tf[i], ψ, wvs.top) 
      out *= eval_top(O.tf[i], ψ, wvs.top)  #part
   end #for
   #droptol!(out,1e-11)
   return out
end
function enact_tt(T::Term, ψ::TTPsi, wvs::Eigs)::SparseMatrixCSC{NUMTYPE,Int}
   out = enact_tt(T.ops[1], ψ, wvs)
   @inbounds for i ∈ 2:T.l
      out += enact_tt(T.ops[i], ψ, wvs)
   end
   return T.val .*out #droptol!( T.val .*out, 1e-11)
end

#processing 1 top hamiltonians
function one_topproc(wvs::Eigs,ops,ϕ::TPsi,topid::Int,σid::Int,dmc::Int)::Eigs
   stage = 2#
# initialize Hamiltonian with size 2mc+1 x 2mc+1
   Hmat = spzeros(dmc,dmc)
   for i ∈ eachindex(ops)
      op = ops[i]
      if (op.stg == stage)#&&(op.ops[1].tf[1].q == topid)
         #ϕ = ψ.tps[op.tf[1].q]
         Hmat += enact_1t(op, ϕ, topid)
#      elseif (op.stg == stage)&&(op.ops[1].tf[1].q == topid) adjust to see if topid exists in system
      else
      end # stage if
   end # ops loop
   vals,vecs = diagwrap(tplus!(Hmat)) 
   l = size(wvs.top[topid].vals,1)
   wvs.top[topid].vals[:,σid] = vals[1:l]
   wvs.top[topid].vecs[:,:,σid] = vecs[:,1:l]
   return wvs
end
function stage_1tproc(wvs::Eigs,ops,ctrl::Controls)::Eigs
   dmc = dgen(ctrl.mcalc)
   nfold = ctrl.NFOLD
#   offset = hccount
   for i ∈ 1:length(nfold), j ∈ 1:nth_σcount(nfold[i],i) 
      σ = nth_σgen(nfold[i],i)[j]
      ϕ = TPsi(nfold[i],σ,ctrl.mcalc)
      wvs = one_topproc(wvs,ops,ϕ,i,j,dmc)
   end # nested for
   return wvs
end

function stage_ttproc(wvs::Eigs,ops::Vector{Term},
            ψ::TTPsi,σind::Int,ctrl::Controls)::Eigs
   stage = 1
   #l = length(wvs.ttp.vals[:,σind])
   l = size(wvs.ttp.vals,1)
   if isnothing(wvs.top)
      Hmat = spzeros(size(wvs.ttp.vecs,1),size(wvs.ttp.vecs,1))
   else
      Hmat = 0.5 * wvs.top[1].vals[:,σ2ind(ψ,1)] 
      for i ∈ 2:length(ctrl.NFOLD)
         Hmat = vec(Hmat .+  0.5*wvs.top[i].vals[:,σ2ind(ψ,i)]') 
      end
      #Hmat = Diagonal(Hmat)
      #@show Hmat
      Hmat = spdiagm(0=>Hmat)
   end
   for i ∈ eachindex(ops)
      if ttstage_check(ops[i].stg,stage,ctrl.stages)
#         @show size(enact_tt(ops[i],ψ,wvs))
         Hmat += enact_tt(ops[i],ψ,wvs)
      #elseif ops[i].stg < 0 && ttstage_check(ops[i + ops[i].stg].stg,stage,ctrl.stages)
      #   Hmat += enact_tt(ops[i],ψ,wvs,prms[i + offset]*prms[i + op.stg + offset])
      end # stage if
   end # ops loop
#   if isone(σind)
#      @show Hmat
#   end
   vals, vecs = diagwrap(tplus!(Hmat))
   wvs.ttp.vals[:,σind], wvs.ttp.vecs[:,:,σind] = vals[1:l], vecs[:,1:l]
   return wvs
end

"""
stageproc is the stage processor. It build the ℋ matrix for a specific stage. 
inputs are: stage id #
            wvs is the wavefunctions (eigs structure)
            prms is the parameter vector
            ops is vector of operators
            ψ is the quantum number structure
            stages is the vector if stages for the operators
Outputs the Eig structure
"""
function stageproc0(ctrl,stage::Int,wvs::Eigs,ops,ψ,σid)::Eigs
   H = spzeros(ψ.R.lng, ψ.R.lng)
   U = ur(ψ.R.J,ψ.R.S) # sparse(1.0I,ψ.R.lng, ψ.R.lng) #
   if !isnothing(wvs.ttp)
      H = kron(sparse(I(size(wvs.ttp.vals,1))), H )
      H[diagind(H)] .+= kron(wvs.ttp.vals[:,σid], fill(0.5,ψ.R.lng))
   elseif isone(ctrl.stages) && isone(length(ctrl.NFOLD)) && !iszero(ctrl.NFOLD[1])
      H = kron(sparse(I,ψ.T.l, ψ.T.l), H ) 
   elseif isone(ctrl.stages) && (isone(length(ctrl.NFOLD)) && iszero(ctrl.NFOLD[1]))||iszero(length(ctrl.NFOLD))
      # do nothing
   else
      @warn "what the fuck? you shouldn't be doing ntop 1 stage. this should have crashed"
   end
   for i ∈ eachindex(ops)
      if ops[i].stg == stage || isone(ctrl.stages)
         H += enact_0(ops[i],ψ,wvs, U)
      #elseif (ops[i].stg < 0)&& (ops[i + ops[i].stg].stg == stage || isone(ctrl.stages))
      #   H += enact(ops[i],ψ,wvs,prms[i + offset]*prms[i + ops[i].stg + offset], U)
      else
      end
   end
#   @show H
   tplus!(H)
#   @show H
   vals, vecs = diagwrap(H)

   #if ((ψ.R.J==12.0)||(ψ.R.J==11.0)) && isone(ψ.σ)
   #if ((ψ.R.J==12.0)) && isone(ψ.σ)
   #   @show vecs[1:50,1:50]
   #end

   if isone(ctrl.stages)&&isone(length(ctrl.NFOLD))
      perm = reshape(collect(1:ψ.R.lng).+ ψ.R.lng*(sortperm(by=abs,ψ.T.tps[1].ms) .-1)', ψ.R.lng*ψ.T.l)
      vecs .= vecs[perm,:]
   end
   
   if ctrl.assign=="ram36"
      perm = ram36_2stg_assign(vecs,ψ.R.J,ψ.R.S, ctrl.vtcalc, ctrl.vtmax)
   elseif ctrl.assign=="belgi"
      perm = belgi_2stg_assign(vecs,ψ.R.J,ψ.R.S, ctrl.vtcalc, ctrl.vtmax)
   else
      perm = 1:Int(dgen(ψ.R.J*dgen(ψ.R.S)))*(ctrl.vtmax+1)
   end
   vldst = jinds(ψ.R.J, ψ.R.S, ctrl.vtmax+1) 
   vcdst = jinds(ψ.R.J, ψ.R.S, ctrl.vtcalc+1)
###   if ((ψ.R.J==12.0)||(ψ.R.J==11.0)) && isone(ψ.σ)
###      @show allunique(perm)
###   end
   wvs.rst.vals[vldst,σid] = vals[perm]
   wvs.rst.vecs[1:size(vecs,1),vldst,σid] = vecs[:,perm]
   return wvs
end

function H_calc(ctrl::Controls,wvs::Eigs,ops,jsσs::Matrix{Int})::Eigs
   σlist = unique(jsσs[:,2])
   σs = σgen(ctrl.NFOLD)
   if ctrl.stages==3
      #one top
      wvs = stage_1tproc(wvs,ops,ctrl)
#      println("one top stage done!")
   end
   if ctrl.stages ≥ 2
      # top-top
      for i ∈ σlist #1:size(σs,2)
         #println("now doing σ = $(σs[:,i])")
         if ctrl.stages > 2
            ψ = TTPsi(ctrl.NFOLD,σs[:,i],ctrl.mcalc,ctrl.vtcalc)
         else
            ψ = TTPsi(ctrl.NFOLD,σs[:,i],ctrl.mcalc)
         end
         wvs = stage_ttproc(wvs,ops,ψ,i,ctrl)
         #@show wvs.ttp.vals
      end
      #println("top-top stage done!")
   end
#   Threads.@threads for i ∈ 1:size(jsσs,1)
   for i ∈ 1:size(jsσs,1)
      σind = jsσs[i,2]
      j = 0.5*jsσs[i,1]
      ψ = Psi( RPsi(j, ctrl.S), TTPsi(ctrl.NFOLD,σs[:,σind],ctrl.mcalc), σind )
      wvs = stageproc0(ctrl,0,wvs,ops,ψ,σind)
   end # σ loop
#   println("rotation stage done!")
#   sparsify!(wvs.rst.vecs)
#   @show wvs
   return wvs
end

