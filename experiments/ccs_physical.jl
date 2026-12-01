using HomotopyContinuation, Random, LinearAlgebra

# In the graph chart occupied columns U=(I;X), virtual bra rows W=(-X,I).
function physical_ccs(k,m)
    rng=MersenneTwister(51)
    pairs=[(i,j) for i in 1:m for j in i:m]
    ids=Dict(p=>i for (i,p) in enumerate(pairs))
    idx(a,b)=ids[minmax(a,b)]
    M=rand(rng,-12:12,length(pairs),length(pairs)); V=M+transpose(M)
    J=rand(rng,-12:12,m,m); h=J+transpose(J)
    @var X[1:m-k,1:k]
    U=[Matrix(I,k,k);X]; W=[-X Matrix(I,m-k,m-k)]
    F=[h[a,b]+sum((2*V[idx(a,b),idx(j,r)]-V[idx(a,r),idx(j,b)])*U[r,j] for j in 1:k for r in 1:m) for a in 1:m,b in 1:m]
    System(vec(W*F*U);variables=vec(X))
end

for arg in ARGS
    k,m=parse.(Int,split(arg,',')); S=physical_ccs(k,m)
    R=solve(S;start_system=:total_degree,show_progress=false,seed=UInt32(42)); C=certify(S,solutions(R);show_progress=false)
    expected=Dict((2,4)=>41,(2,5)=>231,(2,6)=>1245,(3,6)=>3483)
    @assert ndistinct_certified(C)==expected[(k,m)]
    println((k,m)," distinct certified=",ndistinct_certified(C)," tracked=",length(R)," failed=",count(is_failed,R)," singular=",nsingular(R))
end
