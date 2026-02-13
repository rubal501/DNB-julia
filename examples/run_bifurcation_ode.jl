using Random
using Statistics
using DNB


"""
    simulate_dnb_bifurcation_ode(; kwargs...) -> (expr, times, true_group, t_star_true, meta)

Synthetic longitudinal multi-sample dataset for testing the original multi-sample
DNB pipeline with a 1D stochastic dynamical system near a saddle-node bifurcation.

Latent model (critical mode):
    dy = (p(t) - y^2) dt + noise_y * dW

Observation model (genes):
- For genes in the DNB group G:
      x_i = μ_i + s_i * y + ε_i
- For genes outside G:
      x_i = μ_i + ε_i

Key addition for unit tests:
- `schedule = :dip` creates a *localized* dip in p(t) around `t_star_target`,
  producing a clear, local peak in the DNB index around that time (stable test).

Returns:
- expr::Matrix{Float64}      (n_genes, total_samples)
- times::Vector{Int}         time label per sample (1..T)
- true_group::Vector{Int}    indices of DNB genes (1-based)
- t_star_true::Int           intended critical time index
- meta::NamedTuple           p_by_time, y summaries, params
"""
function simulate_dnb_bifurcation_ode(;
    n_genes::Int = 1000,
    group_size::Int = 30,
    T::Int = 10,
    m_per_t::Int = 20,

    # latent dynamics
    dt::Float64 = 0.01,
    steps_per_t::Int = 500,
    noise_y::Float64 = 0.30,     # ↑ helps create strong variance near criticality

    # p(t) schedule
    schedule::Symbol = :dip,     # :dip (recommended for tests) or :linear
    p_start::Float64 = 0.8,      # used for :linear
    p_end::Float64 = 0.05,       # used for :linear (avoid crossing < 0 for stability)
    p_base::Float64 = 0.8,       # used for :dip
    p_dip::Float64 = 0.75,       # used for :dip (dip depth)
    dip_width::Float64 = 1.2,    # used for :dip (Gaussian width)
    t_star_target::Int = 0,      # if 0 -> defaults to round(T/2)

    # observation model
    signal_scale::Float64 = 3.0, # ↑ makes within-group |PCC| detectable under reasonable tau
    meas_noise::Float64 = 0.20,  # ↓ measurement noise improves recoverability
    same_sign::Bool = true,      # true => strong positive corr within group (simpler MVP)

    # design
    random_group::Bool = true,
    seed::Int = 42,
)
    @assert 1 <= group_size <= n_genes
    @assert T >= 3
    @assert m_per_t >= 3
    @assert dt > 0
    @assert steps_per_t >= 10

    rng = Random.MersenneTwister(seed)

    # Choose the true DNB gene set.
    true_group = if random_group
        perm = Random.randperm(rng, n_genes)
        sort(perm[1:group_size])
    else
        collect(1:group_size)
    end

    # Gene-level baselines and sensitivities.
    μ = Random.randn(rng, n_genes) .* 0.2
    s = zeros(Float64, n_genes)

    mags = (0.8 .+ 0.4 .* Random.rand(rng, group_size)) .* signal_scale
    signs = same_sign ? ones(group_size) : sign.(Random.randn(rng, group_size))
    s[true_group] .= mags .* signs

    # Build p(t)
    if schedule == :dip
        t_star_true = (t_star_target == 0) ? Int(clamp(round(T/2), 2, T-1)) : Int(clamp(t_star_target, 2, T-1))
        p_by_time = [p_base - p_dip * exp(-((t - t_star_true)^2) / (2dip_width^2)) for t in 1:T]
    elseif schedule == :linear
        p_by_time = collect(range(p_start, p_end; length=T))
        # "true" is closest-to-zero time (for linear schedule)
        t_star_true = argmin(abs.(p_by_time))
    else
        error("Unknown schedule=$(schedule). Use :dip or :linear.")
    end

    # Simulate y trajectory up to T macro timepoints, recording y at each macro time.
    function simulate_latent_y(rng_local::AbstractRNG)
        y = 0.0
        y_at_t = zeros(Float64, T)
        for t in 1:T
            p = p_by_time[t]
            for _ in 1:steps_per_t
                y += (p - y^2) * dt + noise_y * sqrt(dt) * Random.randn(rng_local)
            end
            y_at_t[t] = y
        end
        return y_at_t
    end

    total_samples = T * m_per_t
    expr = Matrix{Float64}(undef, n_genes, total_samples)
    times = Vector{Int}(undef, total_samples)
    y_samples = Matrix{Float64}(undef, T, total_samples)

    col = 1
    for t in 1:T
        for _rep in 1:m_per_t
            y_at_t = simulate_latent_y(rng)
            y = y_at_t[t]
            expr[:, col] = μ .+ (s .* y) .+ meas_noise .* Random.randn(rng, n_genes)
            times[col] = t
            y_samples[:, col] = y_at_t
            col += 1
        end
    end

    y_by_time_mean = [mean(y_samples[t, times .== t]) for t in 1:T]
    y_by_time_sd   = [std(y_samples[t, times .== t])  for t in 1:T]

    meta = (
        p_by_time = p_by_time,
        y_by_time_mean = y_by_time_mean,
        y_by_time_sd = y_by_time_sd,
        params = (
            n_genes=n_genes, group_size=group_size, T=T, m_per_t=m_per_t,
            dt=dt, steps_per_t=steps_per_t, noise_y=noise_y,
            schedule=schedule, p_start=p_start, p_end=p_end,
            p_base=p_base, p_dip=p_dip, dip_width=dip_width, t_star_target=t_star_target,
            signal_scale=signal_scale, meas_noise=meas_noise, same_sign=same_sign,
            random_group=random_group, seed=seed
        )
    )

    return expr, times, true_group, t_star_true, meta
end



expr, times, true_group, t_star_true, meta = simulate_dnb_bifurcation_ode(
    n_genes=1000, group_size=30, T=10, m_per_t=20,
    schedule=:dip, t_star_target=6,   # force known critical time
    seed=42
)

τ = 0.6  
res = dnb_pipeline(expr, times; tau=τ, min_size=5)

overlap = length(intersect(Set(res.module_star), Set(true_group))) / length(true_group)

println("True critical time t*: ", t_star_true)
println("Estimated peak time t*: ", res.t_star)
println("Recovered module size at t*: ", length(res.module_star))
println("Overlap with true group: ", round(overlap, digits=3))
println("Control parameter by time p(t): ", round.(meta.p_by_time, digits=3))


bs = dnb_bootstrap(expr, times; B=50, tau=τ, min_size=5, rng=MersenneTwister(11))

println("Bootstrap t* mode: ", bs.t_star_mode)
println("Bootstrap t* median: ", bs.t_star_median)
println("Bootstrap t* 95% CI: ", bs.t_star_ci)


