"""
Container for bootstrap stability outputs.

Fields:
- `t_star_samples`: bootstrap peak times.
- `gene_freq`: frequency each gene appears in bootstrap peak modules.
- `jaccard_to_original`: Jaccard similarity to original peak module per bootstrap.
- `I_star_samples`: optional matrix of per-time best scores (`T x B`).
- `t_star_mode`: modal bootstrap peak time.
- `t_star_median`: median bootstrap peak time (ordinal).
- `t_star_ci`: 95% interval on peak time (ordinal quantiles mapped to labels).
- `original`: baseline non-bootstrap `DNBResult`.
"""
struct BootstrapResult{T}
    t_star_samples::Vector{T}
    gene_freq::Vector{Float64}
    jaccard_to_original::Vector{Float64}
    I_star_samples::Union{Nothing, Matrix{Float64}}
    t_star_mode::T
    t_star_median::T
    t_star_ci::Tuple{T, T}
    original::DNBResult{T}
end

"""
    dnb_bootstrap(expr, times; B=200, kwargs...) -> BootstrapResult

Run nonparametric bootstrap by resampling samples with replacement within each
time label, recomputing the full DNB pipeline each iteration.
"""
function dnb_bootstrap(
    expr::AbstractMatrix,
    times::AbstractVector;
    B::Int = 200,
    rng::AbstractRNG = Random.default_rng(),
    store_curves::Bool = true,
    kwargs...,
)
    B >= 1 || throw(ArgumentError("B must be >= 1"))

    original = dnb_pipeline(expr, times; kwargs...)
    times_unique = original.times_unique
    n_genes = size(expr, 1)
    T = length(times_unique)

    t_star_samples = Vector{eltype(times_unique)}(undef, B)
    jaccard_to_original = zeros(Float64, B)
    gene_counts = zeros(Int, n_genes)
    I_star_samples = store_curves ? zeros(Float64, T, B) : nothing

    times_vec = collect(times)
    time_to_idx = Dict(t => findall(==(t), times_vec) for t in times_unique)

    for b in 1:B
        boot_idx = _bootstrap_indices(time_to_idx, times_unique, rng)
        expr_boot = @view(expr[:, boot_idx])
        times_boot = @view(times_vec[boot_idx])

        boot_res = dnb_pipeline(expr_boot, times_boot; kwargs...)
        t_star_samples[b] = boot_res.t_star
        jaccard_to_original[b] = _jaccard(boot_res.module_star, original.module_star)

        @inbounds for g in boot_res.module_star
            gene_counts[g] += 1
        end
        if store_curves
            I_star_samples[:, b] .= boot_res.I_star
        end
    end

    gene_freq = gene_counts ./ B
    t_mode, t_median, t_ci = _summarize_tstar(t_star_samples, times_unique)

    return BootstrapResult(
        t_star_samples,
        gene_freq,
        jaccard_to_original,
        I_star_samples,
        t_mode,
        t_median,
        t_ci,
        original,
    )
end

function _bootstrap_indices(
    time_to_idx::Dict,
    times_unique::Vector,
    rng::AbstractRNG,
)
    boot_idx = Int[]
    for t in times_unique
        idx = time_to_idx[t]
        append!(boot_idx, rand(rng, idx, length(idx)))
    end
    return boot_idx
end

function _jaccard(a::Vector{Int}, b::Vector{Int})
    isempty(a) && isempty(b) && return 1.0
    A = Set(a)
    B = Set(b)
    union_size = length(union(A, B))
    union_size == 0 && return 1.0
    return length(intersect(A, B)) / union_size
end

function _summarize_tstar(samples::Vector{T}, times_unique::Vector{T}) where {T}
    counts = Dict{T, Int}()
    for t in samples
        counts[t] = get(counts, t, 0) + 1
    end

    # Tie-break by earliest time order.
    t_mode = times_unique[1]
    best_count = -1
    for t in times_unique
        c = get(counts, t, 0)
        if c > best_count
            best_count = c
            t_mode = t
        end
    end

    time_to_ord = Dict(t => i for (i, t) in enumerate(times_unique))
    ord_samples = [time_to_ord[t] for t in samples]

    med_ord = clamp(round(Int, median(ord_samples)), 1, length(times_unique))
    qs = quantile(Float64.(ord_samples), [0.025, 0.975])
    lo_ord = clamp(round(Int, qs[1]), 1, length(times_unique))
    hi_ord = clamp(round(Int, qs[2]), 1, length(times_unique))

    return t_mode, times_unique[med_ord], (times_unique[lo_ord], times_unique[hi_ord])
end
