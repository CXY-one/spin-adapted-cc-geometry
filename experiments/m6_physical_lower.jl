include("lifted.jl")

function six_orbital_system()
    D, s = 36, 20
    H, forms = exact_matrix(6, "physical"), exact_matrix(6, "forms")
    @var x[1:D] y[1:s] E
    q = [sum(forms[(k-1)*D+i,j] * (i == j ? 1 : 2) * x[i]*x[j]
             for i in 1:D for j in i:D if !iszero(forms[(k-1)*D+i,j])) for k in 1:s]
    System([H*[1; x; y] - E*[1; x]; y-q]; variable_groups=[[x; y], [E]])
end

function certify_six_orbital_subset(npaths, seed)
    BLAS.set_num_threads(1)
    F = six_orbital_system()
    solver, starts = solver_startsolutions(F; start_system=:total_degree, seed=UInt32(seed))
    subset = collect(Iterators.take(starts, npaths))
    println("Tracking ", length(subset), " paths with start seed ", seed,
            " to the seed-43 six-orbital physical Hamiltonian")
    flush(stdout)
    result = solve(solver, subset; show_progress=false)
    finite = solutions(result)
    # The target is real. Include each conjugate in the same joint distinctness check.
    candidates = vcat(finite, [conj.(x) for x in finite])
    println("Nonsingular endpoints ", length(finite), "; checking ", length(candidates), " candidates")
    flush(stdout)
    cert = certify(F, candidates; show_progress=false)
    distinct = ndistinct_certified(cert)
    println("Distinct interval-certified affine roots = ", distinct)
    if (npaths, seed) == (32768, 7102)
        @assert distinct >= 17469
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    certify_six_orbital_subset(isempty(ARGS) ? 32768 : parse(Int, ARGS[1]),
                              length(ARGS) < 2 ? 7102 : parse(Int, ARGS[2]))
end
