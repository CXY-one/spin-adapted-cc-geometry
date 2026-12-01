using HomotopyContinuation, Random, LinearAlgebra

function determinants(A)
    n=size(A,1); n==0 && return 1
    n==1 && return A[1,1]
    sum((-1)^(j+1)*A[1,j]*determinants(A[2:end,setdiff(1:n,[j])]) for j in 1:n)
end
function main(k,m)
    rng=MersenneTwister(61); @var X[1:m-k,1:k]
    U=[Matrix(I,k,k);X]
    # All Pluecker products in ordered alpha and beta determinant coordinates.
    subsets=[findall(j->!iszero(mask & (1<<(j-1))),1:m) for mask in 0:(2^m-1) if count_ones(mask)==k]
    minors=[determinants(U[J,:]) for J in subsets]; N=length(minors); D=k*(m-k)
    # Reference/singles block in orthogonal projected basis of norms 1,2,...,2.
    # Split off level >=2 products and assign arbitrary independent couplings there.
    lev=[count(>(k),J) for J in subsets]; high=[minors[i]*minors[j] for i in 1:N for j in i:N if lev[i]+lev[j]>=2]
    A=randn(rng,ComplexF64,D+1,D+1); A=Diagonal([1;fill(0.5,D)])*(A+transpose(A)); B=randn(rng,ComplexF64,D+1,length(high));
    u=[1;vec(X)]
    if k==2 && m>=6
        @var E
        positions=findall(==(2),lev)
        @var y[1:length(positions)]
        pl=copy(minors); pl[positions]=y
        high=[pl[i]*pl[j] for i in 1:N for j in i:N if lev[i]+lev[j]>=2]
        S=System([A*u+B*high-E*u; y-minors[positions]];variables=[vec(X);y;E])
    else
        rows=A*u+B*high
        S=System(rows[2:end]-rows[1]*vec(X);variables=vec(X))
    end
    R=solve(S;start_system=:total_degree,show_progress=false,seed=UInt32(42)); C=certify(S,solutions(R);show_progress=false)
    @assert ndistinct_certified(C)==Dict((2,4)=>61,(2,5)=>621,(2,6)=>6997)[(k,m)]
    println((k,m)," dense certified=",ndistinct_certified(C)," failed=",count(is_failed,R));
end
main(parse.(Int,split(ARGS[1],','))...)
