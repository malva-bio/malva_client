Quick Start
===========

This guide shows a minimal Malva client workflow that can be run from top to
bottom once your API credentials are configured. For installation instructions
see :doc:`installation`.

Authentication
--------------

Before querying Malva, create an API token at `malva.bio <https://malva.bio>`_
(**Profile > Generate API Token**) and store it with the CLI:

.. code-block:: bash

   malva_client config --server https://malva.mdc-berlin.de --token YOUR_API_TOKEN

Alternatively, set both ``MALVA_API_URL`` and ``MALVA_API_TOKEN`` in your shell
before running Python, or run ``malva_client login``.

Connect
-------

.. code-block:: python

   from malva_client import MalvaClient

   client = MalvaClient()
   print(client.is_authenticated())

Select a workspace
------------------

A workspace identifies one project index (dataset). Pass it explicitly or set
the environment variables once:

.. code-block:: bash

   export MALVA_WORKSPACE="atlas:human"
   export MALVA_DATASET_ID="human"
   export MALVA_PROVIDER_ID="malva-public-index"

.. code-block:: python

   client = MalvaClient(workspace="atlas:human", dataset_id="human")
   # or later:
   client.set_workspace(workspace="atlas:human", dataset_id="human")

The client sends these values in the ``X-Malva-Workspace``,
``X-Malva-Dataset``, and ``X-Malva-Provider`` headers. It also includes
``dataset_id`` in searches. A per-call ``dataset_id`` argument takes
precedence over the configured default. Only ``search_federated``,
``stream_cell_expression``, and ``find_metacells`` accept a per-call
``dataset_id``; other searches use the constructor, ``set_workspace()``, or
``MALVA_DATASET_ID``.

Provider scoping
----------------

Metadata and sample methods accept a ``provider`` argument:

.. code-block:: python

   samples = client.get_samples(provider="malva-public-index")
   studies = client.get_studies(provider="malva-public-index")
   values = client.get_filter_values("organ", provider="malva-public-index")

The client sends the value as the ``provider`` query parameter. A per-call
argument takes precedence over the client-level ``provider_id``. Set the
client-level value in the constructor, with ``set_workspace(provider_id=...)``,
or with ``MALVA_PROVIDER_ID``.

Run Searches
------------

Gene search
^^^^^^^^^^^

Search by gene symbol and inspect the aggregate expression table:

.. code-block:: python

   result = client.search("BRCA1")
   df = result.df
   print(df.head())
   print(df.columns.tolist())
   print(result.grouping["applied"])   # "leiden" or "cell_type"

By default the client asks for Leiden grouping (``group_by="leiden"``). Rows
are keyed by sample and cluster with a ``cluster_id`` column, and ``cell_type``
is resolved from the cluster annotations. Common columns include ``sample_id``,
``cluster_id``, ``cell_type``, ``gene_sequence``, ``rel``, ``exp``, ``pct``,
``raw_kmers``, and ``cell_count``. These expression columns match the
Expression Explorer display modes. If the server cannot apply the Leiden axis
(for example an older deployment or a dataset without clusters), the result
falls back to the sample × cell-type rows and ``result.grouping["applied"]``
reports ``"cell_type"``.

Federated search
^^^^^^^^^^^^^^^^

When the Explorer has several providers configured, ``search_federated``
submits the query to every shard and returns one table with the provider
origin as the first columns:

.. code-block:: python

   df = client.search_federated("FOXP3", dataset_id="main")
   print(df[["provider", "provider_id", "sample_id", "cell_type", "rel"]])

``provider`` is the human-readable provider name; ``provider_id`` is the
stable id used to address that shard. Pass ``provider_ids=[...]`` to restrict
the search; requested ids are validated against ``get_workspace()`` before the
job is submitted.

Every result, including an empty successful search, exposes provenance in
``df.attrs``: ``job_id``, ``status``, ``shards``, ``providers``, ``errors``
and ``shard_errors``. Failed shards emit a warning and are listed in
``attrs["errors"]`` instead of being silently dropped. Pass ``strict=True`` to
raise ``MalvaAPIError`` when any shard fails.

Leiden grouping
^^^^^^^^^^^^^^^

``search``, ``search_genes``, ``search_sequences``, ``search_federated`` and
``submit_search`` accept ``group_by`` and default to ``"leiden"``: rows are
keyed by ``(sample_id, cluster_id)`` plus the per-cluster annotations.

.. code-block:: python

   result = client.search("FOXP3")
   print(result.grouping["applied"])          # "leiden" or "cell_type"
   print(result.cluster_annotations.head())   # sample/cluster -> cell type

The default is safe on older deployments and on data without a Leiden axis.
The server answers with the legacy cell-type view and ``result.grouping``
reports the fallback:

.. code-block:: python

   grouping = result.grouping
   if grouping["applied"] == "leiden":
       frame = result.df            # cluster-keyed rows, with cluster_id
       labels = result.cluster_annotations
   else:
       frame = result.df            # the usual cell-type view
       print(grouping["fallback_reason"])   # e.g. "axis_unavailable"

Always branch on ``grouping["applied"]``: it is the authoritative statement of
which dimension the frame actually carries. ``grouping["requested"]`` is the
dimension the client asked for, ``grouping["annotation"]`` reports the
annotation version/method when Leiden was applied, and ``grouping["axes"]``
lists the axes the response supports. A request can still opt into the legacy
payload explicitly: ``group_by="cell_type"`` sends ``"cell_type"``, while
``group_by=None`` omits the field entirely, exactly like a pre-0.10 client.
Invalid values raise ``ValueError`` before submission. Old clients that omit
``group_by`` continue to receive the server's legacy cell-type default.

Servers that predate the axis either ignore ``group_by`` (reported as
``fallback_reason="axis_unavailable"``) or reject it as an unknown field; the
client retries once without the field and remembers that outcome per client.
For federated searches the aggregate block is in ``df.attrs["grouping"]`` and
the per-provider annotation maps are in ``df.attrs["cluster_annotations"]``.
A federation where only some providers applied Leiden reports
``fallback_reason="mixed_federation"``. ``retrieve_cells`` is unchanged.

Study discovery
^^^^^^^^^^^^^^^

``get_studies`` and ``get_dataset_studies`` fall back to the dataset hierarchy
when a provider's study endpoint returns no rows. In that case ``get_studies``
adds a ``dataset_id`` column so the study can be passed directly to
``get_study_samples(dataset_id, study_name)``. If a hierarchy-derived study
cannot be read through the provider's sample route, the client raises a clear
``MalvaAPIError`` rather than returning a misleading empty list.

Sequence search
^^^^^^^^^^^^^^^

Search a DNA sequence of at least 24 nucleotides (nt). A k-mer is a DNA
subsequence of length k; the index uses k = 24. The example sequence is 24 nt
long.

.. code-block:: python

   sequence = "ATCGATCGATCGATCGATCGATCG"
   sequence_result = client.search_sequences(sequence)
   print(sequence_result.df.head())

Batch search
^^^^^^^^^^^^

Submit multiple genes in one request and compare the returned rows by query:

.. code-block:: python

   batch = client.search_genes(["BRCA1", "TP53"])
   batch_df = batch.df
   print(batch_df[["gene_sequence", "sample_id", "cell_type", "rel"]].head())

Tune K-mer Filters
------------------

Use ``min_kmer_presence``, ``max_kmer_presence``, and ``stranded`` to control
which k-mers participate in sequence matching:

.. code-block:: python

   filtered = client.search_sequences(
       sequence,
       max_kmer_presence=10000,
       stranded=False,
   )
   print(filtered.df.head())

See :doc:`query_parameters` for guidance on choosing these values.

Work with Results
-----------------

``enrich()`` attaches sample metadata and returns the same result object, so it
chains naturally. Only sample IDs that are not already available locally are
requested from Malva:

.. code-block:: python

   result = client.search("SPP1")
   result.enrich()

   print(result.available_filter_fields())

   # This may be empty if no matching rows exist in the current index.
   brain = result.filter_by(organ="brain")
   print(brain.to_dataframe().head())

   by_cell_type = result.aggregate_by("cell_type", agg_func="mean")
   print(by_cell_type.head())

The older ``enrich_with_metadata()`` name still works and is an alias.

Convert search results to AnnData
---------------------------------

Use ``to_anndata()`` to get a standard in-memory AnnData object. When Leiden
grouping was applied, observations are unique ``sample_id`` × ``cluster_id``
pairs with ``cluster_id`` and ``cell_type`` in ``obs``; legacy cell-type
results keep unique ``sample_id`` × ``cell_type`` observations. Variables are
genes and ``X`` is a sparse float32 matrix of relative expression. Sample
metadata is in ``obs`` and provenance is in ``uns["malva"]``:

.. code-block:: python

   adata = client.search("SPP1, CD3D").enrich().to_anndata()
   print(adata)
   print(adata.obs.head())
   print(adata.var_names[:10])


Expression Columns
------------------

Aggregate search results use one row per ``sample_id`` × grouping × query:
``cluster_id`` when Leiden grouping was applied, or ``cell_type`` for the
legacy fallback view. The main expression columns are:

``rel``
   Relative normalized expression used by the default Explorer view.

``exp``
   Raw aggregate expression value from the search result payload.

``pct``
   Percent of cells positive for the query in that sample × group.
   Divide by 100 to obtain fraction expressing.

``raw_kmers``
   Mean raw k-mer hit count per expressing cell, without normalization.

``cell_count``
   Number of positive cells in that sample × group.

Per-cell retrieval is different: ``retrieve_cells()`` returns positive cells,
and its ``value`` column contains raw per-cell expression/k-mer counts when the
server has stored per-cell values for that search. Missing cell × feature
entries are omitted rather than zero-filled.

Retrieve Cells
--------------

Use ``retrieve_cells()`` when you need cell IDs for downstream analysis. Start
with a normal aggregate search, then choose an encoded sample ID from the cells
that were returned.

.. code-block:: python

   result = client.search("SPP1")
   cells = client.retrieve_cells(result, include_sample_metadata=False)

   sample_id = int(cells.cells.iloc[0]["sample_id"])
   sample_cells = client.retrieve_cells(
       result,
       sample_ids=[sample_id],
       include_sample_metadata=True,
   )

   cell_ids = sample_cells.get_cell_ids()
   cell_df = sample_cells.to_dataframe(include_sample_metadata=True)
   print(cell_ids.head())
   print(cell_df.head())

Fallback retrieval endpoints report a positive-cell indicator in ``value``:
``1`` means that the cell matched the query. Some calculations, such as the
fraction of expressing cells or the mean expression including zeros, also need
the cells that did not match. Call ``get_cells_by_metadata()`` to fetch all
cells for the selected samples, and reuse that table across searches:

.. code-block:: python

   all_cells = client.get_cells_by_metadata(sample_ids=[sample_id])
   print(all_cells[["sample_id", "cell_id", "cell_type", "total_counts"]].head())

Fetching every cell in the database is also supported through
``get_cells_by_metadata(include_all_database_cells=True)``, but it is a large
operation and is intentionally not part of the quick-start workflow.

Stream per-cell expression
--------------------------

For selected samples, ``stream_cell_expression()`` streams sparse non-zero
per-cell values in batches instead of building one large matrix in memory.
Pass a gene panel whenever possible; without one the server has to scan the
full expression store.

.. code-block:: python

   for batch in client.stream_cell_expression(
       sample_ids=[sample_id],
       gene_ids=["SPP1", "CD3D"],
   ):
       print(batch.head())

Each batch is a pandas ``DataFrame`` with ``sample_id``, ``cell_id``,
``store_index``, ``gene``, and ``value`` columns. Only non-zero entries are
returned. Iterate over the batches rather than wrapping large streams in
``list()``.

The returned object is a small ``CellExpressionStream`` wrapper. You can still
loop over it exactly as above, or convert it to AnnData. ``to_anndata()`` reads
the whole stream and builds a cells × genes sparse float32 matrix; observation
names are ``sample_id:cell_id`` and variables are genes. Each batch is folded
into a sparse block as it arrives and the blocks are stacked once at the end, so
peak memory stays close to one copy of the expression data. With
``layout="compact"`` the accumulator works on integer sample, cell and feature
codes, builds observation names with one NumPy string cast at the end, and never
re-factorizes the gene axis per batch:

.. code-block:: python

   stream = client.stream_cell_expression(
       sample_ids=[sample_id],
       gene_ids=["SPP1", "CD3D"],
   )
   adata = stream.to_anndata()
   print(adata)

For large selections, use ``write_h5ad()``. It writes the stream to disk with
bounded memory and can be read lazily afterwards:

.. code-block:: python

   client.stream_cell_expression(
       sample_ids=[sample_id],
       gene_ids=["SPP1", "CD3D"],
   ).write_h5ad("cells.h5ad")

   import anndata as ad
   backed = ad.read_h5ad("cells.h5ad", backed="r")
   print(backed)

If you prefer to build the matrix yourself, ``iter_anndata()`` yields one
AnnData per server batch:

.. code-block:: python

   import anndata as ad

   parts = client.stream_cell_expression(
       sample_ids=[sample_id],
       gene_ids=["SPP1", "CD3D"],
   ).iter_anndata()
   combined = ad.concat(parts, join="outer", fill_value=0)
   print(combined)

Pass ``chunk_obs`` to let the client group consecutive batches into chunks of at
least that many cells while the stream runs. A chunk is emitted as soon as the
accumulated batches hold ``chunk_obs`` cells. Each chunk is a cells × genes
AnnData with CSR float32 ``X``, ``sample_id:cell_id`` observations and gene
symbols as variables; it carries every gene discovered so far, and a gene keeps
its column once it appears:

.. code-block:: python

   # before 0.8.0: collect per-batch parts, then concatenate them
   parts = client.stream_cell_expression(sample_ids=[sample_id]).iter_anndata()
   combined = ad.concat(parts, join="outer", fill_value=0)

   # 0.8.0: consume fixed-size chunks as they are emitted
   chunks = client.stream_cell_expression(
       sample_ids=[sample_id],
   ).iter_anndata(chunk_obs=5_000)
   for chunk in chunks:
       print(chunk.shape)  # e.g. (5000, 812), (5000, 830), (1200, 830)

Chunks are cut at batch boundaries, so an early chunk cannot contain a gene that
the server only sends later. Concatenate the chunks with ``anndata.concat``
(``join="outer"``) or zero-pad the shorter ones when you need one rectangular
matrix. Use ``to_anndata()`` when you want the complete matrix without chunk
bookkeeping.


Get expression for specific cells
---------------------------------

If you already have a list of cells, pass ``(sample_id, cell_id)`` pairs.
Cells come back in the same order:

.. code-block:: python

    cells = [(sample_id, "cell-1"), (sample_id, "cell-2")]  # replace with your pairs
    for batch in client.stream_cell_expression(
        cells=cells,
        gene_ids=["CD3D", "CD3E"],
    ):
        print(batch.head())

This is useful when you have sorted a cell table by expression and want to
fetch the cells in high-to-low order. Leave out ``gene_ids`` to get all
features for each cell.

``cells`` streams use the server's compact framing with zstd compression by
default. The compact framing sends cell identity once and row deltas instead of
four flat arrays, and compression brings the reference 19.2 M-value request from
about 460 MB to about 36 MB. The defaults are transparent: a server that rejects
the options, or whose start frame advertises the released framing, is retried
once without them, and the client remembers that outcome. Every choice can be
made explicit, and an explicit choice always wins:

.. code-block:: python

   # released framing and no compression: the exact 0.8.0 request
   client.stream_cell_expression(cells=cells, layout="legacy", compress=None)

   # compact framing with uncompressed frames
   client.stream_cell_expression(cells=cells, compress=None)

   # released framing with compressed frames (newer servers only)
   client.stream_cell_expression(cells=cells, layout="legacy")

Values stay ``float32`` unless you ask for ``values="f16"``, which halves the
value payload at about ``1e-3`` relative error and requires the compact layout.
Compression needs ``zstandard`` or ``numcodecs`` on the client: install
``malva-client[zstd]`` to be sure. If neither is importable the client keeps the
compact framing and drops only compression, which is still smaller and faster
than the released framing. Decoding always follows the start frame, so mixed
server versions produce the same DataFrames.

For these cells, the conversion methods fetch the metadata once and join it
into ``obs``. Every per-cell field keeps its name, so ``cell_type``,
``total_counts`` and any other column returned by the metadata service are
available directly:

.. code-block:: python

    adata = client.stream_cell_expression(
        cells=cells,
        gene_ids=["CD3D", "CD3E"],
    ).to_anndata()
    print(adata.obs[["cell_type", "total_counts"]].head())

Cells without a metadata row get ``NaN``. Pass your own table with
``cell_metadata=`` (a DataFrame or a dict keyed by ``(sample_id, cell_id)``), or
set ``include_cell_metadata=False`` to skip the fetch and the join. Call
``enrich()`` when you want to fetch the metadata ahead of time.

The server needs a cell-major CSR index in the expression store. If the store
does not have one, the call fails with a clear "not available yet" error
instead of scanning the whole store.

Coverage Results
----------------

Coverage queries return aggregate tracks, not single-cell coverage. Use
``to_dataframe()`` for the cell-type × position display matrix and
``to_long_dataframe()`` when you need sample-aware downstream filtering:

.. code-block:: python

   coverage = client.get_coverage("chr11", 67435510, 67439682)

   matrix = coverage.to_dataframe()
   per_sample = coverage.to_long_dataframe()

   sample_rows = per_sample[per_sample["sample_id"] == per_sample.iloc[0]["sample_id"]]
   print(matrix.head())
   print(sample_rows.head())

The long table has one row per genomic position × sample × cell type and
includes ``raw_signal``, ``cell_count``, and ``mean_signal``.

Coverage-like Cell Retrieval
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The coverage API currently returns aggregate coverage tracks and does not yet
provide a dedicated endpoint for retrieving every per-cell hit behind a coverage
region. When you need a cell-level approximation for a sequence or genomic
segment, one practical workaround is to submit the sequence as overlapping
search probes in a normal search job, then call ``retrieve_cells()`` on that
job. This returns cells positive for one or more sliding-window probes.

The following is example code and may need to be adjusted for your sequence,
window size, step size, strandedness, and downstream filtering:

.. code-block:: python

   def sliding_windows(sequence, window=48, step=24):
       sequence = sequence.upper().replace(" ", "").replace("\n", "")
       return [
           sequence[i:i + window]
           for i in range(0, max(len(sequence) - window + 1, 0), step)
           if len(sequence[i:i + window]) == window
       ]

   # Example sequence; replace with your region/sequence of interest.
   sequence = (
       "ACAGGCTGAAGGAGTTTTATTTCAAATGGTTGCCTGATGCCTGTGGTT"
       "AACCACAGGCATCAGGCAACCATTTGAAATAAAACTCCTTCAGCCTGT"
   )

   probes = sliding_windows(sequence, window=48, step=24)
   result = client.search_sequences(probes, stranded=False)

   positive_cells = client.retrieve_cells(
       result,
       include_sample_metadata=True,
   ).to_dataframe(include_sample_metadata=True)

   print(positive_cells.head())

If you need denominator cells for fraction-expressing or mean-including-zero
calculations, fetch the metadata-defined cell universe for the samples observed
in ``positive_cells``:

.. code-block:: python

   sample_ids = positive_cells["sample_id"].dropna().astype(int).unique().tolist()
   denominator_cells = client.get_cells_by_metadata(sample_ids=sample_ids)
   print(denominator_cells.head())

Compare Your Clusters to Malva Metacells
-----------------------------------------

If you have your own AnnData object, you can ask which Malva cells look most
like each of your clusters. The data stays local: the client averages cells
inside each cluster and sends only the small cluster × gene matrix, not every
cell.

.. code-block:: python

   import scanpy as sc

   # Normalise and log-transform first (the client warns if X still looks
   # like raw integer counts). Your object is never modified by the client.
   sc.pp.normalize_total(adata, target_sum=1e4)
   sc.pp.log1p(adata)

   matches = client.find_metacells(
       adata,
       groupby="leiden",          # any categorical obs column
       dataset_id="Human_Cell_Atlas",
       top_n=50,
       method="cosine",           # exact legacy default
       # method="hellinger"      # optional composition space
       # method="panel_lda"      # optional weighted-panel space
   )
   print(matches.to_dataframe().head())

The result is a small ``MetacellMatchResult`` object with one row per cluster
and ranked metacell. Use ``to_dataframe()`` whenever you want a plain pandas
table. Columns are ``cluster``, ``rank``, ``metacell_id``, ``sample_id``,
``sample_uuid``, ``cell_type``, ``n_cells``, ``similarity`` (cosine),
``distance`` (``1 - similarity``), and ``enrichment_score`` (a per-cluster
z-score of similarity across all metacells). ``sample_uuid`` is the catalog UUID
accepted by ``get_sample_details()`` and the sample-download APIs;
``sample_id`` remains the internal integer id for backward compatibility.

Sample metadata is merged locally when you already have it, so no extra
metadata request is made:

.. code-block:: python

   sample_meta = my_sample_table.set_index("sample_id")  # your own table
   matches = client.find_metacells(
       adata,
       groupby="leiden",
       dataset_id="Human_Cell_Atlas",
       sample_metadata=sample_meta,
   ).enrich()

Genes that are not present in the Malva dataset are ignored, and the client
warns which ones were missing.

Assign one label per cluster
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``assign_labels()`` uses the server's per-cell-type top-k scores for the
``hellinger`` and ``panel_lda`` methods. For ``cosine`` results, it sums
neighbor similarities. Pass ``weight="similarity"`` or ``weight="rank"`` to use
neighbor aggregation. The method returns a table with the label, confidence,
and number of supporting metacells. Pass
``adata`` to also write the labels (and optionally the confidence) into
``obs``:

.. code-block:: python

   labels = matches.assign_labels(
       adata,
       column="malva_cell_type",
       confidence_column="malva_confidence",
   )
   print(labels)

   print(adata.obs[["leiden", "malva_cell_type", "malva_confidence"]].head())

By default the assigned label is the atlas metacell ``cell_type``. Any
categorical sample-metadata column merged through ``find_metacells(...,
sample_metadata=...)`` / ``enrich()`` can be projected instead with
``label_column`` — for example ``disease`` or ``patient``:

.. code-block:: python

   labels = matches.assign_labels(
       adata,
       column="malva_disease",
       label_column="disease",
   )
   print(adata.obs[["leiden", "malva_disease"]].head())

Server per-cell-type scores only describe ``cell_type``, so other
``label_column`` values are projected by aggregating the neighbour weights.

``compare_clusters_to_metacells()`` remains available as a deprecated alias for
``find_metacells()``.

Asynchronous Jobs
-----------------

Submit without waiting, poll status, and then fetch results:

.. code-block:: python

   pending = client.search("FOXP3", wait_for_completion=False)
   job_id = pending.job_id

   status = client.get_job_status(job_id)
   print(status["status"])

   completed = client.wait_for_job(job_id, max_wait=600)
   completed_df = completed.df
   print(completed_df.head())

Command-Line Interface
----------------------

The same basic search workflow is available from the terminal:

.. code-block:: bash

   malva_client search "BRCA1" --output results.csv --format csv
   malva_client search "ATCGATCGATCGATCGATCGATCG" --output sequence_results.json --format json
   malva_client quota

CLI searches also request Leiden grouping by default. Pass
``--group-by cell_type`` for the explicit legacy view or ``--group-by omit`` to
send no ``group_by`` field at all.

Next Steps
----------

Coverage, coexpression, dataset discovery, and sample download workflows depend
on the datasets and samples you want to analyze. See the dedicated tutorials and
API reference for those workflows.
