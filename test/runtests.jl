using Test
using Random

using DNB

function make_synthetic_data(; n_genes = 40, n_time = 4, n_per_time = 24, group = 1:8)
    Random.seed!(7)
    n_samples = n_time * n_per_time
    expr = randn(n_genes, n_samples) .* 0.8
    times = repeat(collect(1:n_time), inner = n_per_time)

    target_time = 3
    time_idx = findall(==(target_time), times)
    latent = randn(length(time_idx))

    # Construct a dominant group at target time:
    # high within-group correlation and larger variance.
    for g in group
        expr[g, time_idx] .= 2.2 .* latent .+ 0.15 .* randn(length(time_idx))
    end

    # Keep outside genes weakly coupled to the dominant latent factor.
    outside = setdiff(1:n_genes, collect(group))
    for g in outside
        expr[g, time_idx] .= 0.15 .* latent .+ randn(length(time_idx))
    end

    return expr, times, collect(group), target_time
end

@testset "dnb_pipeline identifies synthetic transition" begin
    expr, times, true_group, true_peak = make_synthetic_data()

    res = dnb_pipeline(
        expr,
        times;
        tau = 0.6,
        min_size = 4,
    )

    overlap = length(intersect(Set(res.module_star), Set(true_group))) / length(true_group)

    @test res.t_star == true_peak
    @test overlap >= 0.5
    @test length(res.I_star) == length(unique(times))
    @test length(res.modules_star) == length(unique(times))
end

@testset "dnb_bootstrap returns valid output shapes" begin
    expr, times, _, _ = make_synthetic_data()
    B = 20

    bs = dnb_bootstrap(
        expr,
        times;
        B = B,
        tau = 0.6,
        min_size = 4,
        rng = MersenneTwister(11),
    )

    @test length(bs.t_star_samples) == B
    @test length(bs.gene_freq) == size(expr, 1)
    @test length(bs.jaccard_to_original) == B
    @test bs.I_star_samples !== nothing
    @test size(bs.I_star_samples) == (length(unique(times)), B)
    @test all(0.0 .<= bs.gene_freq .<= 1.0)
    @test all(0.0 .<= bs.jaccard_to_original .<= 1.0)
end
