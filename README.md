# DNB.jl (Minimal implementation)

Julia implementation of the multi-sample Dynamical Network Biomarker (DNB) pipeline for longitudinal omics data.

Internal implementation details are documented in `docs/CODEBASE.md`.

## What It Does

Given a pre-processed expression matrix (`genes x samples`) and sample time/phase labels:

1. Builds `|Pearson correlation|` structure at each time.
2. Detects candidate modules (hierarchical clustering by default).
3. Scores each module with:

   `I(C,t) = SD_d(C,t) * PCC_d(C,t) / PCC_o(C,t)`

4. Selects per-time dominant module `C*(t)` and score `I*(t)`.
5. Reports the peak time `t* = argmax_t I*(t)` and module `C*(t*)`.
6. Runs nonparametric bootstrap resampling within each time label to estimate:
   - `t*` stability (mode, median, 95% CI),
   - gene core frequencies,
   - Jaccard similarity to the original module at `t*`.

## Installation

From repository root:

```bash
julia --project -e 'using Pkg; Pkg.instantiate()'
```

## API

```julia
dnb_pipeline(expr::AbstractMatrix, times::AbstractVector; kwargs...) -> DNBResult
dnb_bootstrap(expr::AbstractMatrix, times::AbstractVector; B=200, kwargs...) -> BootstrapResult
```

### `dnb_pipeline` keyword arguments

- `module_method::Symbol = :hierarchical` (`:hierarchical`, `:threshold`, or `:knn`)
- `hier_linkage::Symbol = :average` (`:single`, `:average`, `:complete`, or `:ward`)
- `tau::Float64 = 0.7` (correlation cutoff; used in hierarchical cut and threshold mode)
- `k::Int = 20` (used for `:knn`)
- `min_size::Int = 5`
- `w::Int = 0` sliding window half-width over ordered time levels
- `graph_method` is retained as a backward-compatible alias for `:threshold`/`:knn`.

### Output structs

`DNBResult` fields:

- `times_unique`
- `I_star::Vector{Float64}`
- `modules_star::Vector{Vector{Int}}`
- `t_star`
- `module_star::Vector{Int}`
- `diagnostics::Dict{Symbol,Any}`

`BootstrapResult` fields:

- `t_star_samples`
- `gene_freq::Vector{Float64}`
- `jaccard_to_original::Vector{Float64}`
- `I_star_samples::Union{Nothing, Matrix{Float64}}`
- `t_star_mode`
- `t_star_median`
- `t_star_ci`
- `original::DNBResult`

## Minimal Example

```julia
using DNB
using Random

Random.seed!(1)
n_genes, n_time, n_per_time = 50, 4, 20
expr = randn(n_genes, n_time * n_per_time)
times = repeat(1:n_time, inner = n_per_time)

res = dnb_pipeline(expr, times; tau = 0.7, min_size = 5)
println(res.t_star)
println(length(res.module_star))

bs = dnb_bootstrap(expr, times; B = 50, tau = 0.7, min_size = 5)
println(bs.t_star_mode, " ", bs.t_star_ci)
```

Runnable synthetic example:

```bash
julia --project examples/run_synthetic.jl
```

Runnable bifurcation-based synthetic example:

```bash
julia --project examples/run_bifurcation_ode.jl
```

## Interpreting Outputs

- `res.t_star`: inferred critical transition time.
- `res.module_star`: dominant DNB gene set at `t*` (gene indices).
- `bs.gene_freq[g]`: frequency gene `g` appears in bootstrap peak modules.
- Higher `bs.jaccard_to_original` indicates stronger module stability.

## Tests

```bash
julia --project -e 'using Pkg; Pkg.test()'
```

Includes:

- Synthetic transition recovery test (expected peak time and module overlap).
- Bootstrap smoke/shape test (`B=20`).


## TODO
- Consider control and case group
- Pre processing

## References:
```
- Aihara, Kazuyuki, et al. "Dynamical network biomarkers: Theory and applications." Gene 808 (2022): 145997.
```


