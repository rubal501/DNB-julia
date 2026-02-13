using Random
using Statistics
using DNB

function build_example_data(; n_genes = 60, n_time = 5, n_per_time = 20, group = 1:10)
    Random.seed!(123)
    n_samples = n_time * n_per_time
    expr = randn(n_genes, n_samples)
    times = repeat(collect(1:n_time), inner = n_per_time)

    transition_time = 4
    idx = findall(==(transition_time), times)
    latent = randn(length(idx))
    for g in group
        expr[g, idx] .= 2.0 .* latent .+ 0.2 .* randn(length(idx))
    end
    return expr, times
end

expr, times = build_example_data()

res = dnb_pipeline(expr, times; tau = 0.65, min_size = 5)
println("Peak time t*: ", res.t_star)
println("DNB module size at t*: ", length(res.module_star))
println("Top genes at t*: ", first(res.module_star, min(10, length(res.module_star))))

bs = dnb_bootstrap(expr, times; B = 50, tau = 0.65, min_size = 5)
println("Bootstrap t* mode: ", bs.t_star_mode)
println("Bootstrap t* median: ", bs.t_star_median)
println("Bootstrap t* 95% CI: ", bs.t_star_ci)
println("Mean Jaccard to original module: ", round(mean(bs.jaccard_to_original), digits = 3))
