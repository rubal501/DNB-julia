# Codebase Documentation

This document describes the internal structure and behavior of the MVP DNB implementation.

## Repository Layout

- `Project.toml`: package metadata and dependencies.
- `src/DNB.jl`: top-level module, imports, and exported API.
- `src/pipeline.jl`: core DNB pipeline and helper functions.
- `src/bootstrap.jl`: bootstrap resampling routines and summary metrics.
- `examples/run_synthetic.jl`: runnable example on synthetic data.
- `test/runtests.jl`: minimal correctness and shape tests.
- `README.md`: quick start and user-facing usage.

## Data Contract

- `expr` is `genes x samples` (`n_genes x n_samples`).
- `times` length must equal `n_samples`.
- Gene IDs are represented as row indices (`Int`) in this MVP.
- Time labels can be numeric or categorical-like values; ordering is:
  - sorted if values are sortable,
  - insertion order fallback if not sortable.

## Public API

### `dnb_pipeline(expr, times; kwargs...)`

Location: `src/pipeline.jl`.

Main kwargs:

- `module_method::Symbol = :hierarchical`:
  - `:hierarchical`: hierarchical clustering over distance `1 - |R|`.
  - `:threshold`: graph connected components on edges where `|R_ij| >= tau`.
  - `:knn`: graph connected components on kNN graph from `|R_ij|`.
- `hier_linkage::Symbol = :average`: linkage for hierarchical mode.
- `tau::Float64 = 0.7`: threshold for hierarchical tree cut and threshold graph mode.
- `k::Int = 20`: neighbor count for `:knn`.
- `min_size::Int = 5`: minimum connected component size.
- `w::Int = 0`: sliding window half-width over ordered time labels.

Returns `DNBResult` with:

- `times_unique`: ordered time labels analyzed.
- `I_star[t]`: best module score at each time.
- `modules_star[t]`: best module gene indices at each time.
- `t_star`: time label with maximal `I_star`.
- `module_star`: gene indices for the module at `t_star`.
- `diagnostics`: selected parameters and per-time sample counts.

### `dnb_bootstrap(expr, times; B=200, kwargs...)`

Location: `src/bootstrap.jl`.

Behavior:

- Runs baseline `dnb_pipeline` once on original data.
- For each bootstrap iteration `b`:
  - resamples sample columns with replacement *within each time label*,
  - reruns `dnb_pipeline` on the bootstrap data,
  - records peak time and peak module.
- Aggregates:
  - `t_star_samples` (length `B`),
  - `gene_freq[g]` = frequency that gene `g` appears in bootstrap peak modules,
  - `jaccard_to_original[b]` against original peak module,
  - optional `I_star_samples` matrix (`T x B`),
  - time summaries: mode, median, approximate 95% CI.

Returns `BootstrapResult`.

## Core Algorithm Flow

Entry point: `dnb_pipeline` in `src/pipeline.jl`.

1. Validate dimensions and options.
2. Compute ordered unique times.
3. Build sample index sets per time, optionally expanded by window `w`.
4. For each time:
   - compute per-gene SD (`_safe_gene_sd`),
   - compute `|Pearson correlation|` matrix (`_safe_abs_cor`),
   - detect modules (`_detect_modules`) via hierarchical clustering by default,
   - score each module with `_module_index`,
   - pick `C*(t)` and `I*(t)`.
5. Pick `t* = argmax_t I*(t)` and return `DNBResult`.

## Mathematical Definitions Used

For module `C` at time `t`:

- `SD_d(C,t)`: mean SD over genes in `C`.
- `PCC_d(C,t)`: mean `|R_ij(t)|` for `i != j`, both in `C`.
- `PCC_o(C,t)`: mean `|R_ij(t)|` for `i in C`, `j not in C`.
- `I(C,t) = SD_d(C,t) * PCC_d(C,t) / PCC_o(C,t)`.

Numerical guards:

- NaN/Inf SD values are set to `0.0`.
- NaN/Inf correlations are set to `0.0`.
- diagonal of `|R|` is forced to `0.0`.
- denominator uses `max(PCC_o, eps(Float64))`.

## Module Detection Details

### Hierarchical mode (`:hierarchical`, default)

- Distance matrix is `1 - |R|`.
- Uses `Clustering.hclust(dist; linkage=...)`.
- Tree is cut with `cutree(...; h=1 - tau)`.
- Clusters smaller than `min_size` are removed.

### Threshold mode (`:threshold`)

- Undirected edge between genes `i` and `j` if `|R_ij| >= tau`.
- Diagonal/self-edges are ignored.

### kNN mode (`:knn`)

- For each gene, choose top `k` highest absolute-correlation neighbors.
- Add undirected edges in a `SimpleGraph`; this implicitly symmetrizes.
- If `k <= 0`, graph has no edges.

## Small-Module Handling

- Clusters/components smaller than `min_size` are discarded in all modes.
- If no valid modules exist at a time, module is empty and score is `0.0`.

## Bootstrap Summaries

Location: `_summarize_tstar` in `src/bootstrap.jl`.

- `t_star_mode`: most frequent peak time.
- `t_star_median`: median over ordinal time positions.
- `t_star_ci`: 2.5% and 97.5% quantiles over ordinal time positions, mapped back to labels.

Tie-break policy for mode: earliest time in `times_unique`.

## Tests

Location: `test/runtests.jl`.

- Synthetic scenario injects a known dominant correlated gene group at one timepoint.
- Validates:
  - recovered `t_star` equals injected transition time,
  - recovered peak module overlaps known group.
- Bootstrap test validates output sizes and value ranges (`B=20`).

## Known MVP Limitations

- Returns gene indices only, not gene names/metadata.
- Uses a simple hierarchical cut rule (`h = 1 - tau`) or graph connected components.
- Correlations are recomputed from scratch each iteration/time.
- Bootstrap confidence interval for `t*` is ordinal-label based.

## Extension Points

- Add gene-name mapping in result structs.
- Add community detection options (e.g., Leiden/Louvain).
- Add alternative correlations (Spearman/robust).
- Add parallel bootstrap for speed.
- Add sparse/approximate graph construction for large `n_genes`.
