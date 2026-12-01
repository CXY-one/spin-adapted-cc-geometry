using HomotopyContinuation
using Random

const DIM_DOUBLES = 10

function m4_system(; constrain_h04::Bool)
    Random.seed!(20261201)
    @var x[1:DIM_DOUBLES] energy

    random_complex() = randn() + im * randn()

    block = [random_complex() for _ in 1:(DIM_DOUBLES + 1),
             _ in 1:(DIM_DOUBLES + 1)]
    block = (block + transpose(block)) / 2
    coupling = [random_complex() for _ in 1:(DIM_DOUBLES + 1)]
    if constrain_h04
        coupling[1] = 0
    end

    reference_and_doubles = [1; x]
    four_excitation = sum(variable^2 for variable in x)
    residual = block * reference_and_doubles .+
        coupling .* four_excitation .-
        energy .* reference_and_doubles

    System(residual; variables=[x; energy])
end

function main()
    constrain_h04 = length(ARGS) == 1 && ARGS[1] == "--h04-zero"
    system = m4_system(; constrain_h04)
    result = solve(system; start_system=:total_degree, show_progress=true)

    println("constraint_H04_zero=", constrain_h04)
    println("tracked_paths=", length(result))
    println("finite_solutions=", nsolutions(result))
    println("nonsingular_solutions=", nnonsingular(result))
    println("paths_at_infinity=", count(is_at_infinity, result))
    println("failed_paths=", count(is_failed, result))
end

main()
