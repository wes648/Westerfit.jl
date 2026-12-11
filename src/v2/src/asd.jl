"""
This is the Automated Suggestor of Distortions

user input:
[asd]
t1 = ["A", a]
t2 = ["B", b]
t3 = ["C", c]

the code will then generate expectation value vectors of:
Δ⟨AA⟩
Δ⟨AB⟩
Δ⟨AC⟩
Δ⟨BB⟩
Δ⟨BC⟩
Δ⟨CC⟩

function stdev(vec::Vector)::Float64
   mean = sum(vec)/length(vec)
   √(sum(abs2,vec .- mean)/length(vec))
end

they will then be normalized and compared to the normalized omc vector
tAA = std(omc/N - Δ⟨AA⟩/M)
...

if std is small operator is suggested
if mean = 0
   param_suggest: M/N

"""

function stdev(vec::Vector)::Float64
   mean = sum(vec)/length(vec)
   √(sum(abs2,vec .- mean)/length(vec))
end

function asd_inp(dict)::Vector{Term}
   𝒯 = Vector{Term}(undef, 0)
   nams = collect(keys(dict))
   for i ∈ 1:length(dict)
      for j ∈ 1:i
         ops = op_parse([dict[nams[i]][1]*" "*dict[nams[i]][1]], [1.0])
         𝒯 = vcat(𝒯, Term(nams[i]*"⋅"*nams[j], # name
            1.0, # param
            ops, # op 
            1.0, # scale
            0, # stage
            "MHz") # unit
            )
      end # j
   end # i
   return 𝒯
end

function asd_main(ctrl::Controls,lins, wvs::Eigs,omc::Vector{Float64},dict)
   printstyled("\nNow running the Automated Suggester of Distortion term!",color=:cyan)
   printstyled("\nweb search ASD for more info! :)\n\n",color=:cyan)
   𝒯 = asd_inp(dict)
   norm_omc = normalize(Diagonal(lins.wght)*omc)
   #@show norm(Diagonal(lins.wght)*omc) / length(omc)
   Jf, = deriv_calc(ctrl,𝒯,wvs,lins, omc)
   @show norm_omc[1:6]
   for i ∈ 1:length(𝒯)
      Jt = normalize(Jf[:,i])
      @show 𝒯[i].nam
      @show Jt[1:6]
#      @show norm(inv(Diagonal(lins.wght))*Jf[:,i])
      for j ∈ 1:2
         σ = norm(Jt .+ powneg1(j).*norm_omc) / length(omc)
         X = (Jt .+ powneg1(j).*norm_omc)[1:6]
         p = powneg1(j)
         @show p,X
         #@show σ
         if σ < 1e-3
            println(" ",𝒯[i], " vaguely resembles omcs!")
            X = -powneg1(j)*norm(Diagonal(lins.wght)*omc)/norm(Jt)
            println(" Parameter is likely approximately ", X)
         end # if
      end # j
   end # i
end