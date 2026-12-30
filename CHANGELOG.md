# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.13.0] - 2026-12-30
### Changed
- `create_group()` no longer requires cell IDs when saving a sample selection:
  passing `sample_ids` alone now sends `filter_sample_ids` to create an
  Explorer-style metacell group.
- `create_group()` accepts publication filters (`journal`, `year`, `year_from`,
  `year_to`, `publication_doi`, `study_key`); it resolves matching samples from
  the study catalog and creates the group in one call.
- `cells` and `cell_ids`/`sample_ids` remain supported for explicit cell-list
  groups; conflicting selection forms raise `ValueError`.

## [0.12.0] - 2026-12-30
### Added
- Persistent analysis group methods: `get_groups()`, `create_group()`,
  `update_group()`, `delete_group()`, and `get_group_cell_ids()` wrapping
  `/api/groups` (explicit cells or search-job cells, filter groups, rename/
  update, delete, and stored cell-ID/metacell lookup).
- `get_samples()` accepts explicit `journal`, `year`/`publication_year`,
  `year_from`, `year_to`, and `publication_doi` parameters alongside `filters`.
### Changed
- `search_samples()` now forwards publication filters (`journal`, `year`/
  `publication_year`, `year_from`, `year_to`, `publication_doi`) directly to
  the metadata `/samples/search` endpoint, matching the server-side structured
  publication filters added in malva_server. The previous client-side study-
  catalog join is no longer used for sample search; `get_publication_samples()`
  remains available for explicit publication-to-sample resolution.

## [0.11.0] - 2026-12-30
### Added
- Publication and study-catalog API methods: `get_publications()` lists
  study-level publication records/journals/years/DOIs with facets,
  `search_publications()` searches the publication index by free text,
  `get_study_columns()` returns study-level filter column definitions,
  `get_study_catalog()` browses the dataset/study catalog with publication
  metadata and sample IDs, and `get_publication_samples()` resolves a flat
  sample-level DataFrame (optionally joined to sample metadata) for matching
  publications by `study_key`, `journal`, `year`/`year_from`/`year_to`, or DOI.
- Study publication filters in sample/study discovery:
  `search_samples()` accepts `journal`, `year`/`publication_year`,
  `year_from`/`year_to`, and `publication_doi`; `get_studies()` accepts the
  same filters and can attach `journal`/`year`/`doi` columns with
  `include_publications=True`.
- `get_filter_values()` supports study publication columns (`journal`/
  `study_journal`, `year`/`study_publication_year`, `study_title`,
  `study_accession`, `doi`) via the study catalog, returning real journal and
  year values (which are not sample-record fields on the metadata service).
- Endpoints use canonical metadata paths (`/api/metadata/publications`,
  `/api/metadata/publications/search`, `/api/metadata/study-columns`,
  `/api/metadata/datasets`) in both canonical and legacy endpoint styles, so
  existing client endpoint-style selection and provider scoping continue to
  work.

## [0.10.0] - 2026-12-24
### Added
- Leiden grouping support in search results: `SearchResult.grouping` reports
  the requested and applied aggregation axis, available axes, annotation
  version/method, and a fallback reason when the server could not provide
  Leiden. `SearchResult.cluster_annotations` exposes the
  per-`(sample_id, cluster_id)` annotation table (`sample_id`, `cluster_id`,
  `cell_type`, `cl_id`, `annotation_method`, `annotation_version`, `n_cells`),
  accepting both the nested map and the metadata service's list shape.
  Cluster-keyed frames gain a `cluster_id` column whose `cell_type` is resolved
  from those annotations.
- Federated searches expose the aggregate grouping block in
  `df.attrs["grouping"]` and the per-provider annotation maps in
  `df.attrs["cluster_annotations"]`. A mixed federation reports
  `fallback_reason="mixed_federation"` and the cell-type view.
### Changed
- `search()`, `search_genes()`, `search_sequences()`, `search_federated()` and
  `submit_search()` now request Leiden grouping by default
  (`group_by="leiden"`). Rows are keyed by `(sample_id, cluster_id)` when the
  server applies the axis, and `SearchResult.to_anndata()` then uses
  `sample_id:cluster_id` observations with `cluster_id` in `obs` and the
  grouping metadata in `uns["malva"]`. Legacy cell-type results keep the
  historical `sample_id:cell_type` layout.
- Compatibility: old clients that omit `group_by` still receive the server's
  legacy cell-type default. New callers can pass `group_by="cell_type"` to ask
  explicitly for the legacy view, or `group_by=None` to omit the field and send
  the byte-identical legacy payload. Invalid `group_by` values raise
  `ValueError` before submission. The CLI `search` command accepts
  `--group-by leiden|cell_type|omit`.
- Fallback handling: when the server has no Leiden axis, or an older deployment
  ignores `group_by`, the result is reported as `requested="leiden"`,
  `applied="cell_type"` with `fallback_reason="axis_unavailable"`. A server that
  rejects `group_by` as an unknown field is retried once without it and that
  capability is remembered per client. `retrieve_cells` is unchanged.

## [0.9.2] - 2026-11-16
### Changed
- `to_anndata()` and `iter_anndata()` now assemble compact streams from
  integer columns. Observation identities are int64 keys until the final
  `sample_id:cell_id` names are built with one NumPy string cast, and genes are
  carried as integer feature codes with one append-only name table instead of
  being re-factorized for every batch. Duplicate gene entries are summed once,
  after the final variable order is known, so each matrix index is sorted in a
  single pass. On the 12,838-cell reference stream this cuts AnnData assembly
  from about 11.6 s to about 1.5 s while keeping the observation order,
  variable order, values, dtypes and `uns["malva"]` identical. Peak memory for
  a 20,000-cell stream also falls relative to 0.9.1.
### Added
- `stream_codec.ExpressionBatch` carries one decoded server frame as numeric
  arrays plus a gene-code table. The public iterator still yields the same
  pandas DataFrames, and callers that build their own accumulator can use the
  numeric form directly.

## [0.9.1] - 2026-11-16
### Changed
- `stream_cell_expression(cells=...)` now uses the compact framing with zstd
  compression by default. An unchanged call on the reference request (12,838
  cells, 19,156,722 values) transfers about 36 MB instead of 461 MB and decodes
  the same DataFrames. The options stay independent: `layout="legacy"` asks for
  the released framing and `compress=None` sends uncompressed frames, and an
  explicit choice always wins.
- A defaulted cells stream is never broken by a server that predates the
  compact options. A validation error, or a `start` frame that advertises the
  released framing, triggers one retry without the options before any batch is
  yielded. The outcome is remembered per client and base URL and logged at
  debug, so only the first stream pays for the compatibility probe.
- When no zstd decoder is installed the client keeps the compact framing and
  drops only compression instead of falling back to the released framing.
  Compact uncompressed is still about 4x smaller than the released framing, so
  it remains the faster path.
### Added
- Documented `layout="legacy"` together with `compress=None` as the way to
  force the released request, and the fallback behaviour above in the
  `stream_cell_expression` docstring and the quick start.

## [0.9.0] - 2026-11-16
### Added
- `stream_cell_expression(..., layout="compact", compress="zstd")` opts into
  the server's compact cell framing and per-frame zstd compression. On the
  reference lung-cancer request the stream falls from 461 MB to 36 MB and the
  decoded `(sample_id, cell_id, gene, value)` set is byte-identical. Decoding is
  vectorised (`np.frombuffer` plus `np.repeat`/`np.cumsum`) and does not loop
  over values. Both options are opt-in; without them the request and the
  DataFrames are exactly what 0.8.0 produces.
- `zstandard` is available as the optional `malva-client[zstd]` extra. When no
  zstd decoder is installed the client silently falls back to the default
  framing instead of failing mid-stream, and a frame that does not decode raises
  a `MalvaAPIError` naming the frame and the reason.
### Changed
- The default framing maps feature positions to gene names with one NumPy
  fancy index instead of a Python loop over every non-zero, which removes most
  of the client-side CPU from a legacy stream.

## [0.8.0] - 2026-11-16
### Added
- `CellExpressionStream` joins per-cell metadata into `obs` in `to_anndata()`,
  every `iter_anndata()` part and `write_h5ad()`. Pass `cell_metadata=` (a
  DataFrame or a dict keyed by `(sample_id, cell_id)`). A stream created from
  `cells=[...]` fetches the metadata automatically on the first conversion and
  `enrich()` shares that state. Fields such as `cell_type` and `total_counts`
  keep their names; cells without a metadata row get `NaN`.
  `include_cell_metadata=False` skips the fetch and the join.
- `CellExpressionStream.iter_anndata(chunk_obs=...)` groups consecutive server
  batches into fixed-variable-axis chunks of at least `chunk_obs` cells and
  yields them while the stream is still running. Chunks share one growing
  variable axis, so a gene keeps its column once it appears. The default
  `chunk_obs=None` still yields one AnnData per server batch.
### Changed
- `CellExpressionStream.to_anndata()` no longer triple-buffers the stream. It
  folds every batch into a sparse block as it arrives and stacks the blocks once
  at the end, instead of holding all batches, their concatenated labels, and the
  final matrix at the same time. Axis names, sorted order, `uns["malva"]`, and
  sample-metadata merging are unchanged. On a synthetic 20k-cell stream with
  1.8M non-zero entries, peak RSS above the interpreter baseline fell from
  599 MiB to 116 MiB.

## [0.7.2] - 2026-11-16
### Fixed
- `stream_cell_expression()` no longer fails with `NameError`: the frame parser
  imports `struct`.
- Streamed cell frames report the requested gene names when the server sends
  store ordinals instead of panel positions.
- `SearchResult.to_dataframe()` loads a lazy result instead of returning an
  empty frame for cached jobs.
- `CoexpressionResult` exposes empty containers instead of `None` for omitted
  sections.
### Changed
- The federation workflow no longer runs on a nightly schedule.

## [0.7.1] - 2026-11-13
### Added
- `find_metacells()` results include a `sample_uuid` column: the catalog UUID
  accepted by `get_sample_details()` and the sample-download APIs. The existing
  integer `sample_id` column is retained for backward compatibility.
- `MetacellMatchResult.assign_labels()` accepts `label_column=` to project any
  categorical sample-metadata column present after `enrich()` (for example
  `disease` or `patient`) instead of the default metacell `cell_type`.
- `find_metacells()` prefers the canonical endpoint
  `/api/coexpression/metacells/nearest` (then `/query/metacells/nearest`) and
  falls back to the legacy `/api/coexpression/clusters-to-metacells` and
  `/query/clusters-to-metacells` paths.
- `get_coexpression()` and `get_coexpression_genes()` prefer the canonical
  `/api/coexpression/by-job` (then `/query/by-job`) and fall back to the legacy
  `/api/coexpression/query-by-job` and `/query-by-job` paths.

## [0.7.0] - 2026-11-11
### Added
- `find_metacells(method=...)` supports the optional `"hellinger"` and
  `"panel_lda"` server scoring spaces while keeping `"cosine"` as the exact
  legacy default.
- `MetacellMatchResult.assign_labels()` now uses server per-cell-type top-k
  scores for the new spaces (`weight="auto"`), and still supports the legacy
  similarity/rank neighbour aggregation via `weight="similarity"`/`"rank"`.

## [0.5.0] - 2026-11-09
### Added
- `stream_cell_expression()` returns a `CellExpressionStream` that yields
  sparse per-cell batches and converts them with `to_anndata()`,
  `iter_anndata()` or `write_h5ad()`, optionally enriched with sample metadata.
- `SearchResult.to_anndata()` builds a cells × genes AnnData object (obs are
  `sample_id` × `cell_type` pairs) with provenance in `uns["malva"]`.
- `find_metacells()` and the `MetacellMatchResult` wrapper map local clusters to
  Malva metacells, with `assign_labels()` writing cell-type labels back to the
  input AnnData. `compare_clusters_to_metacells()` remains as a deprecated
  alias.
- `differential_expression()`, `differential_expression_from_cells()` and
  `DifferentialExpressionResult` expose server-computed DE tables.
- `project_cells_to_metacells()` projects an AnnData object onto metacells.
- Workspace/provider context on `MalvaClient` (`workspace`, `dataset_id`,
  `provider_id`), `set_workspace()`, `get_workspace()` and `get_datasets()`.
  Config file/env support uses `MALVA_WORKSPACE`, `MALVA_DATASET_ID` and
  `MALVA_PROVIDER_ID`.
- `provider=` scoping on sample/metadata methods, sent as the `?provider=`
  query parameter. Explicit arguments override the client default.
- `search_federated()` with per-provider provenance in `df.attrs`, visible
  failed-shard errors, an optional `strict=True`, and a stable empty-result
  schema.
- Study discovery falls back to the dataset hierarchy when
  `/samples/api/studies` or the per-dataset studies endpoint is empty.
- Canonical Explorer endpoints are preferred, with automatic one-time fallback
  to the historical paths. `MALVA_ENDPOINT_STYLE=auto|canonical|legacy` and
  `client.endpoint_style` expose the resolved style.
- `retrieve_cells()` accepts the DataFrame returned by `search_federated()` and
  retrieves cells from a completed shard, optionally selected with `provider=`.
- `scripts/live_check.py` runs the whole public client surface against a
  deployed server, including a Scanpy reference query, and writes a PASS/FAIL
  report. The `live-check` CI job uploads that report as a build artifact.

### Fixed
- `retrieve_cells()` now forwards an explicitly selected federated shard's
  provider id as `?provider=` to every search-service retrieval call and skips
  the local values export, so remote shard jobs resolve on their own service.
- Federated searches without explicit `provider_ids` now resolve the default
  provider list from `get_workspace()` before submitting, so canonical
  `POST /api/search` is dispatched as a federated job. Failed or empty
  workspace lookups omit the field and log a warning.
- `retrieve_cells()` now treats cell-expression values-export timeouts as
  recoverable and falls back through the full-search, cell-ID, global-ID and
  Explorer fetchers while preserving the final aggregated error.
- Unknown federation provider ids are rejected before submission instead of
  producing a zero-shard job that stays `running`.
- A zero-shard federated job that never leaves `running` now raises a clear
  error after the poll budget.
- `get_sample_details()` surfaces the server error body and provider context.
- `get_study_samples()` raises instead of silently returning an empty list when
  the hierarchy reports samples that the provider route cannot return.

## [0.4.0] - 2026-10-26
### Added
- Cell Explorer client methods: build, list, preview, delete, download and load
  per-user metacell cohorts stored as Zarr. The cohort schema is
  `malva.cell_explorer.v1` (`obs/*`, `var/gene`, `X`, `layers/raw`, optional
  `obsm/X_umap`).
- `malva_client cell-explorer` CLI commands for listing, building and
  downloading cohorts.
- Large Explorer responses above the API Gateway 10 MB cap are followed
  transparently when the Explorer returns a `303` redirect to a presigned S3
  URL.

## [0.3.4] - 2026-06-05
### Added
- Coverage APIs accept `stage_callback` and log separate search, server-result generation, download, and parse stages for large coverage responses.
- `get_cells_by_metadata()` for search-independent all-cell denominator retrieval by sample and/or cell type. Database-wide retrieval is available with explicit `include_all_database_cells=True`.
- Aggregate result columns now use a single Expression Explorer-style schema: `rel`, `exp`, `pct`, `raw_kmers`, and `cell_count`. Legacy expression names are still accepted by helper methods such as `aggregate_by(..., expr_column=...)` when they can be mapped unambiguously.

### Changed
- Quickstart and tutorials now avoid placeholder sample IDs and document the meaning of aggregate and per-cell expression values.
- `retrieve_cells()` documentation clarifies that denominator cells should be fetched independently with `get_cells_by_metadata()`, while fallback positive-cell-only endpoints may report `value=1`.
- All-cell metadata decoding uses categorical cell types and rounded/clipped `uint16` total counts for lower memory use and faster DataFrame construction.

### Fixed
- `retrieve_cells()` now prefers the direct msgpack per-cell expression values endpoint, which uses the same raw k-mer value resolver as the Explorer matrix export without generating a ZIP. Aggregate searches therefore return raw per-cell values instead of all `1.0` positive indicators when values are available.
- Removed stale docs examples that produced errors with placeholder IDs or non-existent tutorial links.

## [0.3.2] - 2026-05-07
### Added
- `retrieve_cells()` for direct per-cell retrieval from an existing search job,
  including cell IDs, feature metadata, sample metadata, and per-cell
  normalization factors when the metadata endpoint is available.
- `project_cells()` and sample-scoped `get_coexpression(..., filter_sample_ids=...)`
  support for projecting selected cells or selected samples onto coexpression
  indices.

### Changed
- Cell-level workflows now use the two-step search-then-retrieve path
  consistently across docs, examples, and tests.

## [0.3.1] - 2026-02-27
### Bugfix
- [Internal] An issue where the availability of lazy-loaded data was not checked before loading the dataframe

## [0.3.0] - 2026-02-26

### Added
- **`min_kmer_presence` / `max_kmer_presence`** parameters on `search()`,
  `search_sequences()`, and `search_genes()` - filter k-mers
  by database prevalence to reduce noise from rare errors or ubiquitous
  repeats
- **Unified `search_sequences()`** now accepts either a single `str` or a
  `List[str]`.  A single string (up to 500 kb) is sent directly; a list
  (total ≤ 100 kb) is submitted as a FASTA batch.  `search_sequence()` is
  removed; pass a string to `search_sequences()` instead

### Changed
- **All search methods submit jobs asynchronously** (`wait_for_completion`
  is now handled by client-side polling only).  This prevents 502 Bad
  Gateway errors from nginx proxy read timeouts on long-running searches
- `stranded` parameter now correctly maps to server's `unstranded_mode`
  field (previously the key was sent verbatim and ignored by the server)
- `window_size` and `threshold` parameters removed - these were server-
  internal and never had any effect on results

### Fixed
- **502 Bad Gateway on long searches**: POST `/search` no longer holds
  the connection open; the server starts the job and returns a `job_id`
  immediately
- **"still running" after Redis write failure**: `GET /search/{job_id}`
  now falls back to the on-disk result file when Redis holds a stale
  `running`/`pending` entry (happens when the Redis connection resets
  after a long job)
- **Empty results for all searches**: `SearchResult._convert_to_dataframe`
  now handles the `_fmt: col` columnar expression format returned by the
  server (previously every gene was silently skipped)
- **Non-JSON error responses**: `_request` now catches
  `requests.exceptions.JSONDecodeError` (simplejson variant) and reports
  the HTTP status code and body instead of a cryptic "Request failed" error

## [0.2.0] - 2026-02-06

### Added
- **Search parameters**: `window_size`, `threshold`, and `stranded` options on `search()`, `submit_search()`, and all methods that delegate to them
- **Batch sequence search**: `search_sequences()` method for querying multiple DNA sequences at once
- **Coverage analysis**: `get_coverage()`, `get_sequence_coverage()`, `get_coverage_data()`, `download_coverage_wig()`, and `get_coverage_filter_options()` methods on `MalvaClient`
- **`CoverageResult` model**: with `to_dataframe()`, `plot()`, `download_wig()`, and `get_filter_options()` methods
- **Dataset discovery**: `get_datasets_hierarchy()`, `get_dataset_studies()`, `get_study_samples()`, `get_sample_details()`, `get_filter_values()`, and `get_overview_stats()` methods
- **CLI flags**: `--window-size`, `--threshold`, `--stranded` for the `search` command
- **Query parameters guide**: new documentation page with recommended settings per use case
- **Tutorials section** in documentation with notebook integration
- **CHANGELOG.md** for tracking releases
- `sphinx-design` and `nbsphinx` extensions for documentation

### Fixed
- **Job management methods** (`submit_search`, `get_job_status`, `get_job_results`, `list_jobs`, `wait_for_job`, `cancel_job`) were defined as standalone functions instead of `MalvaClient` methods, causing `NameError` at runtime
- Removed non-existent `get_coverage_for_region` from `__init__.py` exports

### Changed
- Version is now derived from `importlib.metadata` with `pyproject.toml` as single source of truth
- Documentation overhauled with grid cards layout, notebook integration, and correct URLs
- Updated all repository and documentation URLs to `malva-bio` organization
- Documentation: removed separate examples section; all content consolidated into quickstart guide

## [0.1.0] - 2025-01-01

### Added
- Initial release
- `MalvaClient` with search, sample browsing, and download functionality
- `SearchResult` and `SingleCellResult` models
- CLI with `search`, `config`, `login`, and `quota` commands
- Sphinx documentation with Furo theme
