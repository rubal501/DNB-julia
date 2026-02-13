"""
Container for DNB pipeline outputs.

Fields:
- `times_unique`: ordered time labels used for analysis.
- `I_star`: best DNB score at each time.
- `modules_star`: best module (gene indices) at each time.
- `t_star`: time label with maximal `I_star`.
- `module_star`: module at `t_star`.
- `diagnostics`: run parameters and basic metadata.
"""
struct DNBResult{T}
    times_unique::Vector{T}
    I_star::Vector{Float64}
    modules_star::Vector{Vector{Int}}
    t_star::T
    module_star::Vector{Int}
    diagnostics::Dict{Symbol, Any}
end

"""
    dnb_pipeline(expr::AbstractMatrix, times::AbstractVector; kwargs...) -> DNBResult

Run the MVP multi-sample DNB pipeline on an expression matrix (`genes x samples`)
and aligned sample time/phase labels. Module detection defaults to
hierarchical clustering (`module_method = :hierarchical`).
"""
function dnb_pipeline(
    expr::AbstractMatrix,
    times::AbstractVector;
    module_method::Symbol = :hierarchical,
    graph_method::Union{Nothing, Symbol} = nothing,
    hier_linkage::Symbol = :average,
    tau::Float64 = 0.7,
    k::Int = 20,
    min_size::Int = 5,
    w::Int = 0,
)
    n_genes, n_samples = size(expr)
    n_samples == length(times) || throw(ArgumentError("times length must match number of samples"))
    n_genes > 0 || throw(ArgumentError("expr must have at least one gene"))
    n_samples > 0 || throw(ArgumentError("expr must have at least one sample"))
    min_size >= 1 || throw(ArgumentError("min_size must be >= 1"))
    w >= 0 || throw(ArgumentError("w must be >= 0"))
    0.0 <= tau <= 1.0 || throw(ArgumentError("tau must be in [0, 1]"))

    # Backward-compatible alias: graph_method controls threshold/knn mode when provided.
    if graph_method !== nothing
        module_method = graph_method
    end
    module_method in (:hierarchical, :threshold, :knn) ||
        throw(ArgumentError("module_method must be :hierarchical, :threshold, or :knn"))
    hier_linkage in (:single, :average, :complete, :ward) ||
        throw(ArgumentError("hier_linkage must be :single, :average, :complete, or :ward"))

    expr_f = Matrix{Float64}(expr)
    times_vec = collect(times)
    times_unique = _ordered_unique(times_vec)
    T = length(times_unique)
    T > 0 || throw(ArgumentError("times cannot be empty"))

    base_idx = [findall(==(t), times_vec) for t in times_unique]
    time_indices = _build_window_indices(base_idx, w)

    I_star = zeros(Float64, T)
    modules_star = [Int[] for _ in 1:T]

    for ti in eachindex(times_unique)
        sample_idx = time_indices[ti]
        isempty(sample_idx) && continue
        module_star_t, I_star_t = _best_module(
            @view(expr_f[:, sample_idx]);
            module_method = module_method,
            hier_linkage = hier_linkage,
            tau = tau,
            k = k,
            min_size = min_size,
        )
        modules_star[ti] = module_star_t
        I_star[ti] = I_star_t
    end

    peak_idx = argmax(I_star)
    diagnostics = Dict{Symbol, Any}(
        :module_method => module_method,
        :graph_method => module_method in (:threshold, :knn) ? module_method : nothing,
        :hier_linkage => hier_linkage,
        :tau => tau,
        :k => k,
        :min_size => min_size,
        :window => w,
        :sample_counts => [length(idx) for idx in time_indices],
    )

    Ttype = eltype(times_unique)
    return DNBResult{Ttype}(
        times_unique,
        I_star,
        modules_star,
        times_unique[peak_idx],
        modules_star[peak_idx],
        diagnostics,
    )
end

function _best_module(
    expr_sub::AbstractMatrix;
    module_method::Symbol,
    hier_linkage::Symbol,
    tau::Float64,
    k::Int,
    min_size::Int,
)
    n_genes = size(expr_sub, 1)
    sd = _safe_gene_sd(expr_sub)
    absR = _safe_abs_cor(expr_sub)
    modules = _detect_modules(
        absR;
        module_method = module_method,
        hier_linkage = hier_linkage,
        tau = tau,
        k = k,
        min_size = min_size,
    )

    isempty(modules) && return Int[], 0.0

    scores = [_module_index(C, sd, absR, n_genes) for C in modules]
    best_idx = argmax(scores)
    return modules[best_idx], scores[best_idx]
end

function _detect_modules(
    absR::AbstractMatrix;
    module_method::Symbol,
    hier_linkage::Symbol,
    tau::Float64,
    k::Int,
    min_size::Int,
)
    if module_method == :hierarchical
        return _hierarchical_modules(absR; tau = tau, linkage = hier_linkage, min_size = min_size)
    end

    g = _build_graph(absR; graph_method = module_method, tau = tau, k = k)
    return [collect(comp) for comp in connected_components(g) if length(comp) >= min_size]
end

function _hierarchical_modules(
    absR::AbstractMatrix;
    tau::Float64,
    linkage::Symbol,
    min_size::Int,
)
    n_genes = size(absR, 1)
    n_genes == 0 && return Vector{Vector{Int}}()
    if n_genes == 1
        return min_size <= 1 ? [Int[1]] : Vector{Vector{Int}}()
    end

    dist = 1.0 .- absR
    @inbounds for i in 1:n_genes
        dist[i, i] = 0.0
    end

    hc = hclust(dist; linkage = linkage)
    labels = cutree(hc; h = 1.0 - tau)

    groups = Dict{Int, Vector{Int}}()
    for (gene, label) in enumerate(labels)
        push!(get!(groups, label, Int[]), gene)
    end

    return [idx for idx in values(groups) if length(idx) >= min_size]
end

function _safe_gene_sd(expr_sub::AbstractMatrix)
    sd = vec(std(expr_sub; dims = 2, corrected = false))
    sd[.!isfinite.(sd)] .= 0.0
    return sd
end

function _safe_abs_cor(expr_sub::AbstractMatrix)
    n_genes, n_samples = size(expr_sub)
    n_samples < 2 && return zeros(Float64, n_genes, n_genes)

    R = cor(permutedims(expr_sub))
    Rm = Matrix{Float64}(R)
    Rm[.!isfinite.(Rm)] .= 0.0
    absR = abs.(Rm)
    @inbounds for i in 1:n_genes
        absR[i, i] = 0.0
    end
    return absR
end

function _build_graph(absR::AbstractMatrix; graph_method::Symbol, tau::Float64, k::Int)
    n_genes = size(absR, 1)
    g = SimpleGraph(n_genes)

    if graph_method == :threshold
        @inbounds for j in 2:n_genes
            for i in 1:(j - 1)
                absR[i, j] >= tau && add_edge!(g, i, j)
            end
        end
        return g
    end

    k_eff = clamp(k, 0, max(0, n_genes - 1))
    k_eff == 0 && return g

    for i in 1:n_genes
        row = collect(enumerate(@view(absR[i, :])))
        sort!(row; by = x -> x[2], rev = true)
        added = 0
        for (j, _) in row
            if j == i
                continue
            end
            add_edge!(g, i, j)
            added += 1
            added == k_eff && break
        end
    end

    return g
end

function _module_index(C::Vector{Int}, sd::Vector{Float64}, absR::AbstractMatrix, n_genes::Int)
    sd_d = mean(@view(sd[C]))
    pcc_d = _mean_within(absR, C)
    pcc_o = _mean_outer(absR, C, n_genes)
    return sd_d * pcc_d / max(pcc_o, eps(Float64))
end

function _mean_within(absR::AbstractMatrix, C::Vector{Int})
    m = length(C)
    m < 2 && return 0.0
    s = 0.0
    count = 0
    @inbounds for b in 2:m
        j = C[b]
        for a in 1:(b - 1)
            i = C[a]
            s += absR[i, j]
            count += 1
        end
    end
    return count == 0 ? 0.0 : s / count
end

function _mean_outer(absR::AbstractMatrix, C::Vector{Int}, n_genes::Int)
    inC = falses(n_genes)
    @inbounds for i in C
        inC[i] = true
    end

    s = 0.0
    count = 0
    @inbounds for i in C
        for j in 1:n_genes
            if !inC[j]
                s += absR[i, j]
                count += 1
            end
        end
    end
    return count == 0 ? 0.0 : s / count
end

function _ordered_unique(times::Vector)
    u = collect(unique(times))
    try
        return sort(u)
    catch
        return u
    end
end

function _build_window_indices(base_idx::Vector{Vector{Int}}, w::Int)
    T = length(base_idx)
    if w == 0
        return base_idx
    end

    out = [Int[] for _ in 1:T]
    for i in 1:T
        lo = max(1, i - w)
        hi = min(T, i + w)
        for j in lo:hi
            append!(out[i], base_idx[j])
        end
    end
    return out
end
