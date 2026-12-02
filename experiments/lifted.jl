using HomotopyContinuation, Random, LinearAlgebra

function exact_matrix(m, command)
    fock = joinpath(@__DIR__, "..", "scripts", "fock.py")
    lines = readlines(`python $fock $m $command`)
    function number(s)
        parts=split(s,'/')
        value=parse(Int,parts[1])//(length(parts)==1 ? 1 : parse(Int,parts[2]))
        f=Float64(value)
        @assert Rational{BigInt}(f)==value
        f
    end
    reduce(vcat, (permutedims(number.(split(line))) for line in lines))
end

function main(m)
    Random.seed!(43)
    grams = exact_matrix(m, "gram")
    D = (m-2)*(2*m-3)
    s = size(grams,1)-1-D
    forms = exact_matrix(m, "forms")
    H = exact_matrix(m, "physical")
    @var x[1:D] y[1:s] E
    quad = [sum(forms[(k-1)*D+i,j]*(i==j ? 1 : 2)*x[i]*x[j] for i in 1:D for j in i:D if !iszero(forms[(k-1)*D+i,j])) for k in 1:s]
    psi = [1; x; y]
    original = randn(ComplexF64,size(grams))
    dense = (grams \ (original+transpose(original)))[1:D+1,:]
    sample(A) = System([A*psi-E*[1;x]; y-quad]; variable_groups=[[x;y],[E]])
    base = sample(dense)
    R = solve(base; start_system=:total_degree, show_progress=false, seed=UInt32(42))
    @assert nnonsingular(R)==(m==4 ? 21 : 1087)
    starts = solutions(R)
    report(label,r) = println(label," finite=",nnonsingular(r)," singular=",nsingular(r)," failed=",count(is_failed,r)," infinity=",count(is_at_infinity,r)," tracked=",length(r))
    report("dense",R)
    block=copy(dense); block[1,D+2:end].=0
    for (label,A) in [("H04=0",block),("physical",H)]
        r=solve(base,sample(A),starts;show_progress=false,seed=UInt32(45))
        report(label,r)
        c=certify(sample(A), solutions(r);show_progress=false)
        println(label," certified distinct=",ndistinct_certified(c))
        @assert ndistinct_certified(c)==(m==4 ? 20 : label=="physical" ? 998 : 1024)
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    main(parse(Int,ARGS[1]))
end
