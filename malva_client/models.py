import gzip
import io
import logging
import sqlite3
import tempfile
import zipfile
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Iterable, List, Optional, Tuple, Union

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from malva_client import stream_codec
from malva_client.exceptions import (
    MalvaAPIError,
)

if TYPE_CHECKING:
    from malva_client.client import MalvaClient

logger = logging.getLogger(__name__)


def _make_unique_names(values: Iterable[Any]) -> List[str]:
    """Turn arbitrary labels into unique strings, preserving order."""
    seen: Dict[str, int] = {}
    names: List[str] = []
    for value in values:
        name = str(value)
        count = seen.get(name, 0)
        seen[name] = count + 1
        names.append(name if count == 0 else f"{name}_{count}")
    return names


def _is_missing(value: Any) -> bool:
    """Return True for scalar missing values without failing on lists/arrays."""
    if isinstance(value, (list, tuple, dict, set, np.ndarray)):
        return False
    try:
        result = pd.isna(value)
    except (TypeError, ValueError):
        return False
    return bool(result) if isinstance(result, (bool, np.bool_)) else False


def _coerce_obs_id(series: pd.Series) -> pd.Series:
    """Use int64 when possible so h5ad can store ID columns without strings."""
    numeric = pd.to_numeric(series, errors="coerce")
    if numeric.notna().all():
        as_int = numeric.astype("int64")
        if np.allclose(numeric.to_numpy(dtype=float), as_int.to_numpy(dtype=float)):
            return as_int
        return numeric.astype("float64")
    return series.astype(str)


def _metadata_to_frame(metadata: Any) -> pd.DataFrame:
    """Normalise local sample metadata to a DataFrame with a ``sample_id`` column."""
    if metadata is None:
        return pd.DataFrame()
    if isinstance(metadata, pd.DataFrame):
        frame = metadata.copy()
        if "sample_id" not in frame.columns:
            frame = frame.reset_index()
        if "sample_id" not in frame.columns and len(frame.columns):
            frame = frame.rename(columns={frame.columns[0]: "sample_id"})
        return frame
    if isinstance(metadata, dict):
        if not metadata:
            return pd.DataFrame()
        try:
            frame = pd.DataFrame.from_dict(metadata, orient="index")
        except ValueError:
            frame = pd.DataFrame(metadata)
        frame = frame.reset_index()
        if "sample_id" not in frame.columns and len(frame.columns):
            frame = frame.rename(columns={frame.columns[0]: "sample_id"})
        return frame
    return pd.DataFrame(metadata)


def _merge_sample_metadata(frame: pd.DataFrame, metadata: Any) -> pd.DataFrame:
    """Left-merge metadata by ``sample_id`` without duplicating existing columns."""
    meta = _metadata_to_frame(metadata)
    if meta.empty or "sample_id" not in meta.columns or "sample_id" not in frame.columns:
        return frame
    duplicate = [
        column for column in meta.columns if column in frame.columns and column != "sample_id"
    ]
    if duplicate:
        meta = meta.drop(columns=duplicate)
    if meta.shape[1] <= 1:
        return frame
    return frame.merge(meta, on="sample_id", how="left", suffixes=("", "_metadata"))


def _attach_cell_metadata(adata: ad.AnnData, metadata: Any) -> ad.AnnData:
    """Left-join per-cell metadata onto ``adata.obs`` without reordering rows.

    ``metadata`` is a DataFrame with ``sample_id`` and ``cell_id`` columns (or
    an equivalent two-level index) or a dict keyed by ``(sample_id, cell_id)``.
    Every other column is added to ``obs`` under its own name. Cells without a
    metadata row get ``NaN``; extra metadata rows are ignored; existing obs
    columns are never replaced.
    """
    meta = _cell_metadata_frame(metadata)
    if meta.empty or adata.n_obs == 0:
        return adata
    if "sample_id" not in adata.obs.columns or "cell_id" not in adata.obs.columns:
        return adata
    extra = [
        column
        for column in meta.columns
        if column not in ("sample_id", "cell_id") and column not in adata.obs.columns
    ]
    if not extra:
        return adata

    payload = _coerce_cell_keys(meta)
    payload = pd.concat([payload, meta[extra].reset_index(drop=True)], axis=1)
    payload = payload.drop_duplicates(["sample_id", "cell_id"], keep="last")

    obs = adata.obs.copy()
    obs["_malva_sample_key"] = _coerce_obs_id(obs["sample_id"])
    obs["_malva_cell_key"] = _coerce_obs_id(obs["cell_id"])
    merged = obs.merge(
        payload.rename(columns={"sample_id": "_malva_sample_key", "cell_id": "_malva_cell_key"}),
        on=["_malva_sample_key", "_malva_cell_key"],
        how="left",
        sort=False,
    )
    merged.index = adata.obs.index
    adata.obs = merged.drop(columns=["_malva_sample_key", "_malva_cell_key"])
    return adata


def _cell_metadata_frame(metadata: Any) -> pd.DataFrame:
    """Normalise per-cell metadata to a frame with ``sample_id`` and ``cell_id``."""
    if metadata is None:
        return pd.DataFrame()
    if isinstance(metadata, pd.DataFrame):
        frame = metadata.copy()
        if frame.empty:
            return pd.DataFrame()
    elif isinstance(metadata, Mapping):
        if not metadata:
            return pd.DataFrame()
        if not all(isinstance(key, tuple) and len(key) == 2 for key in metadata):
            raise ValueError("cell_metadata dict keys must be (sample_id, cell_id) pairs")
        rows = []
        for (sample_id, cell_id), value in metadata.items():
            row = dict(value) if isinstance(value, Mapping) else {"value": value}
            row["sample_id"] = sample_id
            row["cell_id"] = cell_id
            rows.append(row)
        frame = pd.DataFrame(rows)
    else:
        raise TypeError("cell_metadata must be a DataFrame or a dict keyed by (sample_id, cell_id)")

    if "sample_id" in frame.columns and "cell_id" in frame.columns:
        return frame
    if isinstance(frame.index, pd.MultiIndex) and frame.index.nlevels >= 2:
        frame = frame.reset_index()
        if "sample_id" not in frame.columns or "cell_id" not in frame.columns:
            frame = frame.rename(
                columns={frame.columns[0]: "sample_id", frame.columns[1]: "cell_id"}
            )
        return frame
    raise ValueError("cell_metadata needs sample_id and cell_id columns or a two-level index")


def _coerce_cell_keys(frame: pd.DataFrame) -> pd.DataFrame:
    """Return sample/cell key columns with the same dtype rules as ``obs``."""
    return pd.DataFrame(
        {
            "sample_id": _coerce_obs_id(frame["sample_id"]),
            "cell_id": _coerce_obs_id(frame["cell_id"]),
        }
    )


def _normalise_cell_pairs(cells: Iterable[Any]) -> List[Tuple[Any, Any]]:
    """Turn cell selectors into ``(sample_id, cell_id)`` pairs."""
    pairs: List[Tuple[Any, Any]] = []
    for cell in cells:
        if isinstance(cell, dict):
            sample_id = cell.get("sample_id")
            cell_id = cell.get("cell_id")
        elif isinstance(cell, (tuple, list)) and len(cell) == 2:
            sample_id, cell_id = cell
        else:
            sample_id = getattr(cell, "sample_id", None)
            cell_id = getattr(cell, "cell_id", None)
        if sample_id is None or cell_id is None:
            raise ValueError(
                "Each cell must be (sample_id, cell_id), a dict, or an object with those fields"
            )
        pairs.append((sample_id, cell_id))
    if not pairs:
        raise ValueError("cells must contain at least one cell")
    return pairs


def _restrict_cell_metadata(metadata: Any, cells: Iterable[Tuple[Any, Any]]) -> pd.DataFrame:
    """Keep only metadata rows for the requested ``(sample_id, cell_id)`` pairs."""
    frame = _cell_metadata_frame(metadata)
    if frame.empty:
        return frame
    wanted = pd.DataFrame(_normalise_cell_pairs(cells), columns=["sample_id", "cell_id"])
    wanted = _coerce_cell_keys(wanted).drop_duplicates()
    keep = pd.MultiIndex.from_frame(_coerce_cell_keys(frame)).isin(pd.MultiIndex.from_frame(wanted))
    return frame.loc[np.asarray(keep)].reset_index(drop=True)


def _empty_anndata() -> ad.AnnData:
    return ad.AnnData(X=sparse.csr_matrix((0, 0), dtype=np.float32))


def _frame_to_anndata(
    batch: pd.DataFrame,
    *,
    sample_metadata: Any = None,
    uns: Optional[Dict[str, Any]] = None,
) -> ad.AnnData:
    """Convert one sparse long-format expression batch to a cells × genes AnnData."""
    required = {"sample_id", "cell_id", "gene", "value"}
    missing = required.difference(batch.columns)
    if missing:
        raise ValueError(
            "Expression batches must contain sample_id, cell_id, gene, and value columns "
            f"(missing: {', '.join(sorted(missing))})"
        )
    if batch.empty:
        return _empty_anndata()

    frame = batch.loc[:, ["sample_id", "cell_id", "gene", "value"]].copy()
    frame["_obs_key"] = frame["sample_id"].astype(str) + ":" + frame["cell_id"].astype(str)
    frame["_gene_key"] = frame["gene"].astype(str)

    obs_keys = sorted(pd.unique(frame["_obs_key"]).tolist())
    gene_keys = sorted(pd.unique(frame["_gene_key"]).tolist())
    obs_index = {key: idx for idx, key in enumerate(obs_keys)}
    var_index = {key: idx for idx, key in enumerate(gene_keys)}

    rows = frame["_obs_key"].map(obs_index).to_numpy(dtype=np.int64)
    cols = frame["_gene_key"].map(var_index).to_numpy(dtype=np.int64)
    values = pd.to_numeric(frame["value"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float32)
    matrix = sparse.coo_matrix(
        (values, (rows, cols)), shape=(len(obs_keys), len(gene_keys)), dtype=np.float32
    ).tocsr()

    first = frame.drop_duplicates("_obs_key").set_index("_obs_key")
    obs = pd.DataFrame(
        {
            "sample_id": first.loc[obs_keys, "sample_id"].to_numpy(),
            "cell_id": first.loc[obs_keys, "cell_id"].to_numpy(),
        },
        index=pd.Index(_make_unique_names(obs_keys), name="obs_names"),
    )
    if sample_metadata is not None:
        obs = _merge_sample_metadata(obs.reset_index(), sample_metadata)
        obs = obs.set_index("obs_names")
    obs["sample_id"] = _coerce_obs_id(obs["sample_id"])
    obs["cell_id"] = _coerce_obs_id(obs["cell_id"])

    var = pd.DataFrame(index=pd.Index(gene_keys, name="gene"))
    result = ad.AnnData(X=matrix, obs=obs, var=var)
    if uns:
        result.uns["malva"] = _json_safe(uns)
    return result


def _json_safe(value: Any) -> Any:
    """Convert numpy/pandas scalars to plain Python values for h5ad ``uns``."""
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (pd.Timestamp,)):
        return value.isoformat()
    return value


def _expr_data_from_columnar(expr_col: dict) -> dict:
    """Expand columnar (_fmt: col) expression_data to row-major format.

    The server encodes aggregated expression data in a compact columnar layout
    (si, ci, v0-v4 as parallel arrays) to minimise JSON payload. This function
    reconstructs the row-major 'data' list expected by _convert_to_dataframe.
    """
    si = expr_col.get("si", [])
    n = len(si)
    if n == 0:
        out = {
            "data": [],
            "samples": expr_col.get("samples", []),
            "cell_types": expr_col.get("cell_types", []),
            "columns": expr_col.get("columns", []),
            "celltype_sample_counts": expr_col.get("celltype_sample_counts", {}),
        }
    else:
        ci = expr_col.get("ci", [])
        v0 = expr_col.get("v0", [])
        v1 = expr_col.get("v1", [])
        v2 = expr_col.get("v2", [])
        v3 = expr_col.get("v3", [])
        v4 = expr_col.get("v4", [])
        out = {
            "data": [[si[j], ci[j], v0[j], v1[j], v2[j], v3[j], v4[j]] for j in range(n)],
            "samples": expr_col.get("samples", []),
            "cell_types": expr_col.get("cell_types", []),
            "columns": expr_col.get("columns", []),
            "celltype_sample_counts": expr_col.get("celltype_sample_counts", {}),
        }
    for key in ("clusters", "group_axis"):
        if key in expr_col:
            out[key] = expr_col[key]
    return out


class MalvaDataFrame:
    """
    Wrapper around pandas DataFrame with sample metadata enrichment and analysis methods
    """

    FIELD_MAPPING = {
        "specimen_from_organism.organ": "organ",
        "specimen_from_organism.organ_part": "organ_part",
        "specimen_from_organism.diseases": "disease",
        "project.project_core.project_short_name": "study",
        "project.project_core.project_title": "study_title",
        "project.contributors.laboratory": "laboratory",
        "genus_species": "species",
        "development_stage": "development_stage",
        "protocol_harmonized": "protocol",
        "sex": "sex",
        "age": "age",
        "diseases": "disease_alt",
        "uuid": "sample_uuid",
    }

    def __init__(
        self, expr_df: pd.DataFrame, client: "MalvaClient", sample_metadata: Dict[int, Dict] = None
    ):
        self.client = client
        self._base_df = expr_df.copy()
        self._df = expr_df.copy()
        self._sample_metadata = sample_metadata or {}
        self._enrich_with_metadata()

    def _enrich_with_metadata(self):
        """Enrich the dataframe with sample metadata using simplified field names"""
        if not self._sample_metadata:
            self._extract_celltype_sample_counts()
            return

        # Rebuild from the expression-only frame so repeated enrichment is idempotent.
        base = getattr(self, "_base_df", None)
        if base is None:
            base = self._df
        metadata_records = []
        for sample_id, metadata in self._sample_metadata.items():
            record = {"sample_id": sample_id}

            # Add metadata with both original and mapped field names
            for original_field, value in metadata.items():
                # Add original field
                record[original_field] = value

                # Add mapped field if mapping exists
                if original_field in self.FIELD_MAPPING:
                    mapped_field = self.FIELD_MAPPING[original_field]
                    record[mapped_field] = value

            metadata_records.append(record)

        if metadata_records:
            metadata_df = pd.DataFrame(metadata_records)
            duplicate = [
                column
                for column in metadata_df.columns
                if column in base.columns and column != "sample_id"
            ]
            if duplicate:
                metadata_df = metadata_df.drop(columns=duplicate)

            if metadata_df.shape[1] > 1:
                self._df = base.merge(
                    metadata_df, on="sample_id", how="left", suffixes=("", "_metadata")
                )
                self._convert_to_categorical()

        self._extract_celltype_sample_counts()

    def _extract_celltype_sample_counts(self):
        """Extract celltype_sample_counts from the raw data if available"""
        try:
            if hasattr(self, "raw_data") and self.raw_data:
                results = self.raw_data.get("results", {})
                for gene_key, gene_data in results.items():
                    if isinstance(gene_data, dict) and "expression_data" in gene_data:
                        expr_data = gene_data["expression_data"]
                        if "celltype_sample_counts" in expr_data:
                            self._celltype_sample_counts = expr_data["celltype_sample_counts"]
                            print(
                                f"✓ Extracted sample counts per cell type: {len(self._celltype_sample_counts)} cell types"
                            )
                            return

            # If we can't find it, we'll have to live with the fallback method
            print("ℹ️  Could not extract true sample counts per cell type")

        except Exception as e:
            print(f"⚠️  Error extracting sample counts: {e}")

    def _convert_to_categorical(self):
        """Convert string/object columns to categorical for faster filtering"""
        categorical_candidates = [
            "organ",
            "organ_part",
            "disease",
            "species",
            "development_stage",
            "sex",
            "study",
            "study_title",
            "laboratory",
            "protocol",
            "cell_type",
        ]

        for col in categorical_candidates:
            if col in self._df.columns and self._df[col].dtype == "object":
                # Only convert if the column has a reasonable number of unique values
                # (avoid converting columns with mostly unique values)
                unique_ratio = self._df[col].nunique() / len(self._df)
                if unique_ratio < 0.5:  # Less than 50% unique values
                    self._df[col] = self._df[col].astype("category")

    @property
    def df(self) -> pd.DataFrame:
        """Access the underlying pandas DataFrame"""
        return self._df

    def __getattr__(self, name):
        """Delegate pandas DataFrame methods"""
        return getattr(self._df, name)

    def __getitem__(self, key):
        """Delegate pandas DataFrame indexing"""
        return self._df[key]

    def __len__(self):
        return len(self._df)

    def filter_by(self, **kwargs) -> "MalvaDataFrame":
        """
        Filter data by any combination of metadata fields (optimized for large datasets)
        Uses simplified field names (e.g., 'organ' instead of 'specimen_from_organism.organ')

        Args:
            **kwargs: Field=value pairs for filtering

        Returns:
            New MalvaDataFrame with filtered data

        Example:
            df.filter_by(organ='brain', disease='normal', cell_type='neuron')
            df.filter_by(species='Homo sapiens', study='BrainDepressiveDisorder')
        """
        if not kwargs:
            return MalvaDataFrame(self._df.copy(), self.client, self._sample_metadata)

        # Start with all rows as True
        mask = pd.Series(True, index=self._df.index)

        # Create reverse mapping for convenience
        reverse_mapping = {v: k for k, v in self.FIELD_MAPPING.items()}

        for field, value in kwargs.items():
            # Check if field exists directly
            actual_field = field
            if field not in self._df.columns:
                # Try mapped field
                if field in reverse_mapping and reverse_mapping[field] in self._df.columns:
                    actual_field = reverse_mapping[field]
                else:
                    logging.warning(
                        f"Field '{field}' not found. Available fields: {self.available_filter_fields()}"
                    )
                    continue

            # Apply filter using boolean indexing (much faster)
            if isinstance(value, (list, tuple)):
                # For categorical columns, this is very fast
                field_mask = self._df[actual_field].isin(value)
            else:
                # For categorical columns, this is also very fast
                field_mask = self._df[actual_field] == value

            # Combine with existing mask using AND operation
            mask = mask & field_mask

        # Apply the final mask in one operation
        filtered_df = self._df[mask].copy()

        return MalvaDataFrame(filtered_df, self.client, self._sample_metadata)

    EXPRESSION_COLUMN_ALIASES = {
        "norm_expr": "rel",
        "kpt_expr": "exp",
        "raw_expr": "exp",
        "fraction_positive": "pct",
        "pct_positive": "pct",
        "raw_kmer_mean": "raw_kmers",
    }

    def _resolve_expression_column(self, expr_column: str) -> str:
        """Resolve legacy expression column names to the canonical schema."""
        if expr_column in self._df.columns:
            return expr_column
        alias = self.EXPRESSION_COLUMN_ALIASES.get(expr_column)
        if alias and alias in self._df.columns:
            return alias
        raise ValueError(f"Expression column '{expr_column}' not found")

    def aggregate_by(
        self, group_by: Union[str, List[str]], agg_func: str = "mean", expr_column: str = "rel"
    ) -> pd.DataFrame:
        """
        Aggregate expression data by specified grouping variables

        Args:
            group_by: Column name(s) to group by
            agg_func: Aggregation function ('mean', 'median', 'sum', 'count', 'std')
            expr_column: Expression column to aggregate

        Returns:
            DataFrame with aggregated results

        Example:
            df.aggregate_by('cell_type')
            df.aggregate_by(['organ', 'cell_type'])
        """
        expr_column = self._resolve_expression_column(expr_column)

        group_cols = [group_by] if isinstance(group_by, str) else group_by

        # Resolve field names
        resolved_group_cols = []
        reverse_mapping = {v: k for k, v in self.FIELD_MAPPING.items()}

        for col in group_cols:
            if col in self._df.columns:
                resolved_group_cols.append(col)
            elif col in reverse_mapping and reverse_mapping[col] in self._df.columns:
                resolved_group_cols.append(reverse_mapping[col])
            else:
                raise ValueError(f"Grouping column '{col}' not found")

        # Simple aggregation approach
        grouped = self._df.groupby(resolved_group_cols)

        # Create result DataFrame step by step
        if agg_func == "mean":
            expr_agg = grouped[expr_column].mean()
        elif agg_func == "median":
            expr_agg = grouped[expr_column].median()
        elif agg_func == "sum":
            expr_agg = grouped[expr_column].sum()
        elif agg_func == "count":
            expr_agg = grouped[expr_column].count()
        elif agg_func == "std":
            expr_agg = grouped[expr_column].std()
        elif agg_func == "min":
            expr_agg = grouped[expr_column].min()
        elif agg_func == "max":
            expr_agg = grouped[expr_column].max()
        else:
            raise ValueError(f"Unsupported aggregation function: {agg_func}")

        # Build result DataFrame
        result = pd.DataFrame(
            {
                f"{agg_func}_{expr_column}": expr_agg,
                "n_observations": grouped.size(),
            }
        )

        # Add additional metrics if columns exist
        if "cell_count" in self._df.columns:
            result["total_cells"] = grouped["cell_count"].sum()
        else:
            result["total_cells"] = grouped.size()  # Use observation count as proxy

        if "sample_id" in self._df.columns:
            result["n_samples"] = grouped["sample_id"].nunique()
        else:
            result["n_samples"] = 1  # Default

        # Reset index and sort
        result = result.reset_index()
        result = result.sort_values(f"{agg_func}_{expr_column}", ascending=False)

        return result.round(6)

    def plot_expression_by(
        self,
        group_by: str,
        limit: int = None,
        sort_by: str = "mean",
        ascending: bool = False,
        **kwargs,
    ):
        """
        Plot expression levels grouped by a metadata field

        Args:
            group_by: Column to group by for plotting
            limit: Maximum number of categories to show (shows top N)
            sort_by: How to sort categories ('mean', 'median', 'count', 'alphabetical')
            ascending: Whether to sort in ascending order (False shows highest first)
            **kwargs: Additional arguments passed to matplotlib
        """
        try:
            import matplotlib.pyplot as plt
            import seaborn as sns
        except ImportError:
            raise ImportError(
                "matplotlib and seaborn required for plotting. Install with: pip install matplotlib seaborn"
            )

        if group_by not in self._df.columns:
            raise ValueError(f"Column '{group_by}' not found")

        expr_column = self._resolve_expression_column("rel")

        # Prepare data for plotting
        plot_data = self._df.copy()

        # Calculate sorting metrics for each category
        if sort_by != "alphabetical":
            if sort_by == "mean":
                sort_values = plot_data.groupby(group_by)[expr_column].mean()
            elif sort_by == "median":
                sort_values = plot_data.groupby(group_by)[expr_column].median()
            elif sort_by == "count":
                sort_values = plot_data.groupby(group_by)[expr_column].count()
            else:
                raise ValueError(
                    "sort_by must be one of: 'mean', 'median', 'count', 'alphabetical'"
                )

            # Sort categories
            sorted_categories = sort_values.sort_values(ascending=ascending).index.tolist()
        else:
            # Alphabetical sorting
            sorted_categories = sorted(plot_data[group_by].dropna().unique())
            if not ascending:
                sorted_categories = sorted_categories[::-1]

        # Apply limit if specified
        if limit is not None and limit > 0:
            sorted_categories = sorted_categories[:limit]
            plot_data = plot_data[plot_data[group_by].isin(sorted_categories)]

        # Create the plot
        plt.figure(figsize=kwargs.get("figsize", (12, 6)))

        # Remove kwargs that shouldn't go to seaborn
        plot_kwargs = {k: v for k, v in kwargs.items() if k not in ["figsize"]}

        # Create box plot with ordered categories
        sns.boxplot(
            data=plot_data, x=group_by, y=expr_column, order=sorted_categories, **plot_kwargs
        )

        # Customize plot
        plt.xticks(rotation=45, ha="right")
        plt.xlabel(group_by.replace("_", " ").title())
        plt.ylabel("Normalized Expression")

        # Create informative title
        title_parts = [f"Expression Distribution by {group_by.replace('_', ' ').title()}"]
        if limit:
            title_parts.append(f"(Top {limit}")
            if sort_by != "alphabetical":
                title_parts.append(f"by {sort_by})")
            else:
                title_parts.append("alphabetically)")
        title = " ".join(title_parts)

        plt.title(title)
        plt.tight_layout()

        # Add summary statistics as text if there are few categories
        if len(sorted_categories) <= 10:
            stats_text = []
            for i, category in enumerate(sorted_categories):
                cat_data = plot_data[plot_data[group_by] == category][expr_column]
                if not cat_data.empty:
                    mean_val = cat_data.mean()
                    count = len(cat_data)
                    stats_text.append(f"{category}: μ={mean_val:.3f} (n={count})")

            # Add text box with statistics
            if stats_text and len(stats_text) <= 8:  # Only if not too many
                textstr = "\n".join(stats_text)
                props = dict(boxstyle="round", facecolor="wheat", alpha=0.8)
                plt.gca().text(
                    0.02,
                    0.98,
                    textstr,
                    transform=plt.gca().transAxes,
                    fontsize=8,
                    verticalalignment="top",
                    bbox=props,
                )

        return plt.gcf()

    def plot_expression_summary(
        self, group_by: str, limit: int = 10, plot_type: str = "box", **kwargs
    ):
        try:
            import matplotlib.pyplot as plt
            import seaborn as sns
        except ImportError:
            raise ImportError("matplotlib and seaborn required for plotting")

        if group_by not in self._df.columns:
            raise ValueError(f"Column '{group_by}' not found")

        # Get top categories by mean expression
        expr_column = self._resolve_expression_column("rel")
        top_categories = (
            self._df.groupby(group_by)[expr_column].mean().nlargest(limit).index.tolist()
        )

        plot_data = self._df[self._df[group_by].isin(top_categories)]

        # Create 1x3 subplot layout
        fig, axes = plt.subplots(1, 3, figsize=(18, 6))
        fig.suptitle(f"Expression Analysis by {group_by.replace('_', ' ').title()}", fontsize=16)

        # 1. Box plot (or other plot type)
        if plot_type == "box":
            sns.boxplot(data=plot_data, x=group_by, y=expr_column, order=top_categories, ax=axes[0])
            axes[0].set_title("Expression Distribution (Box Plot)")
        elif plot_type == "violin":
            sns.violinplot(
                data=plot_data, x=group_by, y=expr_column, order=top_categories, ax=axes[0]
            )
            axes[0].set_title("Expression Distribution (Violin Plot)")
        elif plot_type == "strip":
            sns.stripplot(
                data=plot_data, x=group_by, y=expr_column, order=top_categories, ax=axes[0]
            )
            axes[0].set_title("Expression Distribution (Strip Plot)")
        else:  # bar plot
            means = plot_data.groupby(group_by)[expr_column].agg(["mean", "std"])
            means = means.reindex(top_categories)
            means.plot(kind="bar", y="mean", yerr="std", ax=axes[0], color="skyblue", capsize=4)
            axes[0].set_title("Mean Expression ± SD")
            axes[0].legend().remove()

        axes[0].tick_params(axis="x", rotation=45)
        axes[0].set_xlabel(group_by.replace("_", " ").title())
        axes[0].set_ylabel("Normalized Expression")

        # 2. Number of samples per category - FIXED TO USE SERVER DATA
        sample_counts_per_category = self._get_true_sample_counts(group_by, top_categories)
        sample_counts = pd.Series(sample_counts_per_category)

        sample_counts.plot(kind="bar", ax=axes[1], color="lightcoral")
        axes[1].set_title("Number of Samples")
        axes[1].set_xlabel(group_by.replace("_", " ").title())
        axes[1].set_ylabel("Sample Count")
        axes[1].tick_params(axis="x", rotation=45)

        # Add value labels on bars
        for i, v in enumerate(sample_counts.values):
            axes[1].text(
                i,
                v + 0.01 * max(sample_counts.values),
                str(v),
                ha="center",
                va="bottom",
                fontsize=9,
            )

        # 3. Total number of cells per category
        if "cell_count" in plot_data.columns:
            cell_counts = plot_data.groupby(group_by)["cell_count"].sum().reindex(top_categories)
            ylabel = "Total Cells"
            title = "Number of Cells"
        else:
            cell_counts = plot_data.groupby(group_by).size().reindex(top_categories)
            ylabel = "Observations"
            title = "Number of Observations"

        cell_counts.plot(kind="bar", ax=axes[2], color="lightgreen")
        axes[2].set_title(title)
        axes[2].set_xlabel(group_by.replace("_", " ").title())
        axes[2].set_ylabel(ylabel)
        axes[2].tick_params(axis="x", rotation=45)

        # Add value labels on bars (format large numbers)
        for i, v in enumerate(cell_counts.values):
            if v >= 1000:
                label = f"{v / 1000:.1f}K" if v < 1000000 else f"{v / 1000000:.1f}M"
            else:
                label = str(int(v))
            axes[2].text(
                i, v + 0.01 * max(cell_counts.values), label, ha="center", va="bottom", fontsize=9
            )

        # Format y-axis for large numbers
        if max(cell_counts.values) >= 1000:
            axes[2].yaxis.set_major_formatter(
                plt.FuncFormatter(lambda x, p: f"{x / 1000:.0f}K" if x >= 1000 else f"{x:.0f}")
            )

        plt.tight_layout()

        # Print summary statistics - FIXED WITH CORRECT SAMPLE COUNTS
        print(f"\n📊 Summary for {group_by.replace('_', ' ').title()}:")
        print("-" * 50)
        for category in top_categories:
            cat_data = plot_data[plot_data[group_by] == category]
            n_samples = sample_counts_per_category.get(category, cat_data["sample_id"].nunique())
            n_cells = (
                cat_data["cell_count"].sum() if "cell_count" in cat_data.columns else len(cat_data)
            )
            mean_expr = cat_data[expr_column].mean()
            print(f"{category}: {n_samples} samples, {n_cells:,} cells, μ={mean_expr:.3f}")

        return fig

    def _get_true_sample_counts(self, group_by: str, categories: List[str]) -> Dict[str, int]:
        """Extract true sample counts from server-provided data"""

        # Method 1: Check if we have celltype_sample_counts in the data structure
        if hasattr(self, "_sample_metadata") and group_by == "cell_type":
            # Look for the celltype_sample_counts in the original search results
            # This is a bit hacky but necessary given the current data structure

            # Try to find expression_data with celltype_sample_counts
            sample_counts = {}

            # Check if any columns contain serialized data with our counts
            for col in self._df.columns:
                if "expression_data" in str(col).lower():
                    continue  # Skip for now, this is complex to extract

            # Alternative: Check if we stored this somewhere during enrichment
            if hasattr(self, "_celltype_sample_counts"):
                for category in categories:
                    sample_counts[category] = self._celltype_sample_counts.get(category, 0)
                return sample_counts

        # Method 2: Fallback - count unique samples per category (this gives wrong results but is better than nothing)
        sample_counts = {}
        for category in categories:
            cat_data = self._df[self._df[group_by] == category]
            sample_counts[category] = cat_data["sample_id"].nunique()

        return sample_counts

    def to_dataframe(self) -> pd.DataFrame:
        """Convert to a regular pandas DataFrame (copy)."""
        loader = getattr(self, "_ensure_loaded", None)
        if callable(loader):
            loader()
        return self._df.copy()

    def to_pandas(self) -> pd.DataFrame:
        """Deprecated alias for :meth:`to_dataframe`."""
        return self.to_dataframe()

    def available_fields(self) -> Dict[str, List[str]]:
        """
        Get categorized list of available fields for filtering/grouping

        Returns:
            Dictionary with categorized field names
        """
        all_columns = list(self._df.columns)

        # Categorize fields
        categories = {
            "expression": [
                col
                for col in all_columns
                if col
                in ["rel", "exp", "pct", "raw_kmers", "cell_count", "sample_idx", "cell_type_idx"]
            ],
            "basic": [
                col for col in all_columns if col in ["sample_id", "cell_type", "gene_sequence"]
            ],
            "biological": [
                col
                for col in all_columns
                if col
                in ["organ", "organ_part", "disease", "species", "development_stage", "sex", "age"]
            ],
            "study": [
                col
                for col in all_columns
                if col in ["study", "study_title", "laboratory", "protocol"]
            ],
            "technical": [
                col
                for col in all_columns
                if col
                in [
                    "chunk_id",
                    "internal_sample_id",
                    "num_cells",
                    "num_data",
                    "num_kmers",
                    "sample_uuid",
                ]
            ],
            "original_fields": [
                col for col in all_columns if "." in col
            ],  # Keep original nested field names
        }

        # Remove empty categories
        return {k: v for k, v in categories.items() if v}

    def available_filter_fields(self) -> List[str]:
        """Get simplified list of commonly used fields for filtering"""
        common_fields = [
            "organ",
            "disease",
            "species",
            "development_stage",
            "sex",
            "age",
            "study",
            "laboratory",
            "protocol",
            "cell_type",
        ]
        return [field for field in common_fields if field in self._df.columns]

    def field_info(self) -> pd.DataFrame:
        """
        Get detailed information about available fields

        Returns:
            DataFrame with field names, types, unique values count, and examples
        """
        info_data = []

        for col in self._df.columns:
            unique_vals = self._df[col].dropna().unique()

            info_data.append(
                {
                    "field_name": col,
                    "data_type": str(self._df[col].dtype),
                    "non_null_count": self._df[col].count(),
                    "unique_values": len(unique_vals),
                    "example_values": ", ".join(map(str, unique_vals[:3]))
                    if len(unique_vals) > 0
                    else "No data",
                    "category": self._categorize_field(col),
                }
            )

        return pd.DataFrame(info_data).sort_values(["category", "field_name"])

    def _categorize_field(self, field_name: str) -> str:
        """Categorize a field for better organization"""
        if field_name in [
            "rel",
            "exp",
            "pct",
            "raw_kmers",
            "cell_count",
            "sample_idx",
            "cell_type_idx",
        ]:
            return "expression"
        elif field_name in ["sample_id", "cell_type", "gene_sequence"]:
            return "basic"
        elif field_name in [
            "organ",
            "organ_part",
            "disease",
            "species",
            "development_stage",
            "sex",
            "age",
        ]:
            return "biological"
        elif field_name in ["study", "study_title", "laboratory", "protocol"]:
            return "study"
        elif "." in field_name:
            return "original_nested"
        else:
            return "technical"

    def unique_values(self, field: str, limit: int = 20) -> List:
        """
        Get unique values for a specific field

        Args:
            field: Field name to get unique values for
            limit: Maximum number of values to return

        Returns:
            Sorted list of unique values
        """
        if field not in self._df.columns:
            # Try to find field in mapping
            reverse_mapping = {v: k for k, v in self.FIELD_MAPPING.items()}
            if field in reverse_mapping:
                field = reverse_mapping[field]
            else:
                available = self.available_filter_fields()
                raise ValueError(f"Field '{field}' not found. Available fields: {available}")

        unique_vals = self._df[field].dropna().unique()
        sorted_vals = sorted(unique_vals, key=lambda x: str(x))

        if len(sorted_vals) > limit:
            return sorted_vals[:limit]
        return sorted_vals

    def value_counts(self, field: str, limit: int = 10) -> pd.Series:
        """Get value counts for a field"""
        if field not in self._df.columns:
            reverse_mapping = {v: k for k, v in self.FIELD_MAPPING.items()}
            if field in reverse_mapping:
                field = reverse_mapping[field]
            else:
                raise ValueError(f"Field '{field}' not found")

        return self._df[field].value_counts().head(limit)


_CLUSTER_ANNOTATION_COLUMNS = [
    "sample_id",
    "cluster_id",
    "cell_type",
    "cl_id",
    "annotation_method",
    "annotation_version",
    "n_cells",
]

_LEGACY_GROUPING = {
    "requested": "cell_type",
    "applied": "cell_type",
    "axes": ["cell_type"],
    "annotation": None,
    "fallback_reason": None,
}


def _cluster_annotation_lookup(raw) -> Dict[Tuple[str, str], Dict[str, Any]]:
    """Index ``cluster_annotations`` by ``(sample_id, cluster_id)``.

    Accepts the nested map from the search results and the metadata service's
    list shape (``{"clusters": [...]}`` or a bare list of rows).
    """
    lookup: Dict[Tuple[str, str], Dict[str, Any]] = {}
    if isinstance(raw, list):
        rows = raw
    elif isinstance(raw, dict) and isinstance(raw.get("clusters"), list):
        rows = raw["clusters"]
    elif isinstance(raw, dict):
        rows = []
        for sample_id, clusters in raw.items():
            if not isinstance(clusters, dict):
                continue
            for cluster_id, annotation in clusters.items():
                if isinstance(annotation, dict):
                    row = dict(annotation)
                    row.setdefault("sample_id", sample_id)
                    row.setdefault("cluster_id", cluster_id)
                    rows.append(row)
    else:
        return lookup
    for row in rows:
        if not isinstance(row, dict):
            continue
        if row.get("sample_id") is None or row.get("cluster_id") is None:
            continue
        lookup[(str(row["sample_id"]), str(row["cluster_id"]))] = row
    return lookup


def _cluster_annotation_frame(raw) -> pd.DataFrame:
    """The ``cluster_annotations`` table as a DataFrame (empty when absent)."""
    if isinstance(raw, list):
        rows = [dict(row) for row in raw if isinstance(row, dict)]
    elif isinstance(raw, dict) and isinstance(raw.get("clusters"), list):
        rows = [dict(row) for row in raw["clusters"] if isinstance(row, dict)]
    elif isinstance(raw, dict):
        rows = []
        for sample_id, clusters in raw.items():
            if not isinstance(clusters, dict):
                continue
            for cluster_id, annotation in clusters.items():
                if isinstance(annotation, dict):
                    row = dict(annotation)
                    row.setdefault("sample_id", sample_id)
                    row.setdefault("cluster_id", cluster_id)
                    rows.append(row)
    else:
        rows = []
    frame = pd.DataFrame(rows)
    for column in _CLUSTER_ANNOTATION_COLUMNS:
        if column not in frame.columns:
            frame[column] = None
    return frame[_CLUSTER_ANNOTATION_COLUMNS]


class SearchResult(MalvaDataFrame):
    """Container for search results that extends MalvaDataFrame for direct analysis.

    Data loading is lazy: if raw_data contains no 'results' (e.g. it is the
    initial POST response or a lightweight status response), the DataFrame is
    populated on first access to .df by fetching the job results endpoint
    (canonical ``/api/search/<job_id>/results`` or legacy
    ``/api/expression-data/<job_id>/results``) from the server.
    """

    def __init__(
        self,
        raw_data: Dict[str, Any],
        client: "MalvaClient",
        requested_group_by: Optional[str] = None,
    ):
        self.raw_data = raw_data
        self.client = client
        self._enriched = False
        self._job_id = raw_data.get("job_id") if isinstance(raw_data, dict) else None
        # Remember what the client asked for so a legacy response without a
        # ``grouping`` block still reports ``requested`` accurately.
        self._requested_group_by = requested_group_by

        # Try to build DataFrame immediately; mark for lazy fetch if no data yet.
        expr_df = self._convert_to_dataframe()
        self._needs_lazy_fetch = expr_df.empty and bool(self._job_id)

        local_metadata = raw_data.get("_sample_metadata", {}) if isinstance(raw_data, dict) else {}
        super().__init__(expr_df, client, sample_metadata=local_metadata)
        self._sample_metadata = local_metadata

    def _ensure_loaded(self):
        """Lazily fetch expression data from the server if not yet loaded."""
        if not self._needs_lazy_fetch:
            return
        self._needs_lazy_fetch = False
        aggregate_expression = (
            self.raw_data.get("aggregate_expression") if isinstance(self.raw_data, dict) else None
        )
        try:
            import time as _time

            logger.info(f"Fetching results for job {self._job_id} ...")
            t0 = _time.time()
            response = self.client._request(
                "GET", self.client._endpoint("search_job_results", job_id=self._job_id)
            )
            # response may be a dict or a SearchResults wrapper
            if hasattr(response, "_data"):
                response = response._data
            n_genes = len(response.get("results", {})) if isinstance(response, dict) else 0
            logger.info(f"Results parsed in {_time.time() - t0:.1f}s: {n_genes} genes")
            if aggregate_expression is not None and isinstance(response, dict):
                response.setdefault("aggregate_expression", aggregate_expression)
            if isinstance(response, dict):
                response.setdefault("job_id", self._job_id)
            self.raw_data = response
            if isinstance(response, dict) and response.get("job_id"):
                self._job_id = response.get("job_id")
            self._df = self._convert_to_dataframe()
            self._base_df = self._df.copy()
            sample_meta = response.get("_sample_metadata", {}) if isinstance(response, dict) else {}
            self._sample_metadata = sample_meta
            self._enrich_with_metadata()
        except Exception as exc:
            logger.error(f"Failed to fetch results for job {self._job_id}: {exc}")

    @property
    def df(self) -> "pd.DataFrame":
        """Return the expression DataFrame, fetching lazily if needed."""
        self._ensure_loaded()
        return self._df

    def _convert_to_dataframe(self) -> pd.DataFrame:
        """Convert raw search results to DataFrame - keep sample-level aggregates"""
        if not self.raw_data or not isinstance(self.raw_data, dict):
            return pd.DataFrame()

        results = self.raw_data.get("results", {})
        if not results:
            return pd.DataFrame()

        annotation_lookup = _cluster_annotation_lookup(self.raw_data.get("cluster_annotations"))
        all_data = []
        for gene_seq, result in results.items():
            if gene_seq.startswith("_") or not isinstance(result, dict):
                continue

            # Handle the new compact expression_data format
            if "expression_data" in result:
                expression_data = result["expression_data"]
                # Expand columnar format (_fmt: col) to row-major before reading 'data'.
                # The job results endpoint returns a columnar layout.
                if isinstance(expression_data, dict) and expression_data.get("_fmt") == "col":
                    expression_data = _expr_data_from_columnar(expression_data)
                data = expression_data.get("data", [])
                columns = expression_data.get("columns", [])
                samples = expression_data.get("samples", [])
                cell_types = expression_data.get("cell_types", [])
                clusters = expression_data.get("clusters", [])

                if data and columns:
                    # Keep sample x cell-type aggregate rows and expose the same
                    # metric columns used by Expression Explorer display modes.
                    col_idx = {str(name): idx for idx, name in enumerate(columns)}

                    def _value(row, name, default_idx=None, default=0.0):
                        idx = col_idx.get(name, default_idx)
                        if idx is None or idx >= len(row):
                            return default
                        return row[idx]

                    group_col = (
                        "cell_type_idx"
                        if "cell_type_idx" in col_idx
                        else "cluster_idx"
                        if "cluster_idx" in col_idx
                        else "cell_type_idx"
                    )
                    group_col_idx = col_idx.get(group_col, 1)

                    sample_rows = []
                    for row in data:
                        if len(row) >= 5:
                            sample_idx = int(_value(row, "sample_idx", 0, 0))
                            cell_type_idx = int(_value(row, group_col, group_col_idx, 0))
                            norm_expr = float(_value(row, "norm_expr", 2, 0.0))
                            kpt_expr = float(_value(row, "kpt_expr", 3, norm_expr))
                            cell_count = int(_value(row, "cell_count", 4, 0))
                            fraction_positive = float(_value(row, "fraction_positive", 5, 0.0))
                            raw_kmer_mean = float(
                                _value(row, "raw_kmer_mean", col_idx.get("raw_expr", 6), kpt_expr)
                            )
                            sample_id = (
                                samples[sample_idx]
                                if sample_idx < len(samples)
                                else f"sample_{sample_idx}"
                            )
                            cluster_id = None
                            if clusters:
                                cluster_id = (
                                    clusters[cell_type_idx]
                                    if cell_type_idx < len(clusters)
                                    else f"cluster_{cell_type_idx}"
                                )
                            if cell_type_idx < len(cell_types):
                                cell_type = cell_types[cell_type_idx]
                            elif cluster_id is not None:
                                cell_type = str(cluster_id)
                            else:
                                cell_type = f"celltype_{cell_type_idx}"
                            if cluster_id is not None:
                                annotation = annotation_lookup.get(
                                    (str(sample_id), str(cluster_id))
                                )
                                if annotation and annotation.get("cell_type"):
                                    cell_type = annotation["cell_type"]

                            row_entry = {
                                "sample_idx": sample_idx,
                                "cell_type_idx": cell_type_idx,
                                "sample_id": sample_id,
                                "cell_type": cell_type,
                                "gene_sequence": gene_seq,
                                "rel": norm_expr,
                                "exp": kpt_expr,
                                "pct": fraction_positive * 100.0,
                                "raw_kmers": raw_kmer_mean,
                                "cell_count": cell_count,
                                "sample_celltype_id": f"{sample_id}_{cell_type}",
                            }
                            if cluster_id is not None:
                                row_entry["cluster_id"] = cluster_id
                            sample_rows.append(row_entry)

                    if sample_rows:
                        df = pd.DataFrame(sample_rows)
                        all_data.append(df)
                    continue

            # FALLBACK: Handle old format for backward compatibility
            expression_data = result.get("expression_data", {})
            if not expression_data:
                # Try old direct format
                if "cell" in result and "expression" in result and "sample" in result:
                    df = pd.DataFrame(
                        {
                            "cell_id": result["cell"],
                            "rel": result["expression"],
                            "sample_id": result["sample"],
                            "gene_sequence": gene_seq,
                        }
                    )
                    all_data.append(df)
                continue

            # Handle old expression_data format
            data = expression_data.get("data", [])
            columns = expression_data.get("columns", [])
            samples = expression_data.get("samples", [])
            cell_types = expression_data.get("cell_types", [])

            if not data:
                continue

            # Create DataFrame from compact data
            df = pd.DataFrame(data, columns=columns)

            # Replace indices with actual values
            if "sample_idx" in df.columns:
                df["sample_id"] = df["sample_idx"].map(
                    lambda x: samples[x] if x < len(samples) else x
                )
            clusters = expression_data.get("clusters", [])
            group_idx_col = (
                "cell_type_idx"
                if "cell_type_idx" in df.columns
                else "cluster_idx"
                if "cluster_idx" in df.columns
                else None
            )
            if group_idx_col is not None:
                if clusters:
                    df["cluster_id"] = df[group_idx_col].map(
                        lambda x: clusters[int(x)] if int(x) < len(clusters) else str(x)
                    )
                df["cell_type"] = df[group_idx_col].map(
                    lambda x: cell_types[int(x)] if int(x) < len(cell_types) else "Unknown"
                )
                if clusters and annotation_lookup and "sample_id" in df.columns:
                    resolved = []
                    for _, row in df.iterrows():
                        annotation = annotation_lookup.get(
                            (str(row["sample_id"]), str(row["cluster_id"]))
                        )
                        resolved.append(
                            annotation.get("cell_type")
                            if annotation and annotation.get("cell_type")
                            else row["cell_type"]
                        )
                    df["cell_type"] = resolved

            df["gene_sequence"] = gene_seq
            all_data.append(df)

        if all_data:
            result_df = pd.concat(all_data, ignore_index=True)
            if "norm_expr" in result_df.columns and "rel" not in result_df.columns:
                result_df["rel"] = result_df["norm_expr"]
            if "kpt_expr" in result_df.columns and "exp" not in result_df.columns:
                result_df["exp"] = result_df["kpt_expr"]
            elif "raw_expr" in result_df.columns and "exp" not in result_df.columns:
                result_df["exp"] = result_df["raw_expr"]
            if "fraction_positive" in result_df.columns and "pct" not in result_df.columns:
                result_df["pct"] = result_df["fraction_positive"].astype(float) * 100.0
            elif "pct_positive" in result_df.columns and "pct" not in result_df.columns:
                result_df["pct"] = result_df["pct_positive"]
            if "raw_kmer_mean" in result_df.columns and "raw_kmers" not in result_df.columns:
                result_df["raw_kmers"] = result_df["raw_kmer_mean"]

            legacy_columns = [
                "norm_expr",
                "kpt_expr",
                "raw_expr",
                "fraction_positive",
                "pct_positive",
                "raw_kmer_mean",
            ]
            result_df = result_df.drop(
                columns=[c for c in legacy_columns if c in result_df.columns]
            )
            if "cell_type" in result_df.columns:
                result_df["cell_type"] = result_df["cell_type"].astype("category")
            return result_df
        else:
            return pd.DataFrame()

    @property
    def job_id(self) -> str:
        """Get the job ID for this search"""
        if isinstance(self.raw_data, dict) and self.raw_data.get("job_id"):
            return str(self.raw_data.get("job_id"))
        return str(self._job_id or "")

    @property
    def status(self) -> str:
        """Get the current status of the search"""
        return self.raw_data.get("status", "unknown")

    @property
    def grouping(self) -> Dict[str, Any]:
        """Which dimension the result actually carries.

        ``grouping["applied"]`` is the authoritative answer: ``"cell_type"``
        (the legacy view, also returned by a server that could not provide the
        axis) or ``"leiden"`` (cluster-keyed rows plus ``cluster_annotations``).
        A server without the axis, including an older deployment that ignores
        ``group_by``, produces a legacy response without a ``grouping`` block;
        it is reported as the requested axis falling back to ``"cell_type"``
        with ``fallback_reason="axis_unavailable"`` so callers can always branch
        on ``applied``.
        """
        self._ensure_loaded()
        raw = self.raw_data.get("grouping") if isinstance(self.raw_data, dict) else None
        if not isinstance(raw, dict):
            requested = (
                "leiden" if getattr(self, "_requested_group_by", None) == "leiden" else "cell_type"
            )
            grouping = dict(_LEGACY_GROUPING)
            grouping["requested"] = requested
            grouping["fallback_reason"] = "axis_unavailable" if requested == "leiden" else None
            return grouping
        applied = "leiden" if str(raw.get("applied")) == "leiden" else "cell_type"
        axes = raw.get("axes")
        annotation = raw.get("annotation")
        requested_raw = raw.get("requested")
        if requested_raw is None:
            requested_raw = getattr(self, "_requested_group_by", None) or "cell_type"
        return {
            "requested": "leiden" if str(requested_raw) == "leiden" else "cell_type",
            "applied": applied,
            "axes": (
                [str(axis) for axis in axes]
                if isinstance(axes, list)
                else (["cell_type", "leiden"] if applied == "leiden" else ["cell_type"])
            ),
            "annotation": annotation if isinstance(annotation, dict) else None,
            "fallback_reason": raw.get("fallback_reason"),
        }

    @property
    def cluster_annotations(self) -> pd.DataFrame:
        """Per-``(sample_id, cluster_id)`` annotation table (empty when absent).

        Columns: ``sample_id``, ``cluster_id``, ``cell_type``, ``cl_id``,
        ``annotation_method``, ``annotation_version``, ``n_cells``. This is the
        map needed to roll cluster rows up to cell types client-side; it is
        empty for a legacy cell-type response.
        """
        self._ensure_loaded()
        raw = self.raw_data.get("cluster_annotations") if isinstance(self.raw_data, dict) else None
        return _cluster_annotation_frame(raw)

    @property
    def results(self) -> Dict[str, Any]:
        """Get the raw search results"""
        self._ensure_loaded()
        return self.raw_data.get("results", {})

    def __len__(self) -> int:
        self._ensure_loaded()
        return len(self._df)

    def __getitem__(self, key):
        self._ensure_loaded()
        return self._df[key]

    @property
    def shape(self):
        self._ensure_loaded()
        return self._df.shape

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        try:
            pending = object.__getattribute__(self, "_needs_lazy_fetch")
        except AttributeError:
            pending = False
        if pending:
            self._ensure_loaded()
        try:
            frame = object.__getattribute__(self, "_df")
        except AttributeError as exc:
            raise AttributeError(name) from exc
        return getattr(frame, name)

    @property
    def total_cells(self) -> int:
        """Get total number of cells found"""
        self._ensure_loaded()
        if "cell_count" in self._df.columns:
            return int(self._df["cell_count"].sum())
        else:
            # Fallback to counting combinations
            return len(self._df)

    def enrich(self, sample_metadata: Optional[Union[pd.DataFrame, Dict[Any, Any]]] = None):
        """Attach sample metadata to the result and return ``self``.

        Metadata already available locally is reused. Only sample IDs that are
        still missing are requested from Malva, so calling ``enrich()`` again is
        cheap. This method is metadata-only: it never runs GO or cell-type
        enrichment.
        """
        self._ensure_loaded()
        if self._df.empty:
            return self

        sample_ids = self._df["sample_id"].drop_duplicates().tolist()
        local = dict(self._sample_metadata or {})

        if sample_metadata is not None:
            meta = _metadata_to_frame(sample_metadata)
            for _, row in meta.iterrows():
                sample_id = row.get("sample_id")
                if sample_id is None:
                    continue
                try:
                    sample_id = int(sample_id)
                except (TypeError, ValueError):
                    pass
                values = {
                    key: value
                    for key, value in row.drop(labels=["sample_id"]).to_dict().items()
                    if not _is_missing(value)
                }
                local.setdefault(sample_id, {}).update(values)

        missing = []
        for sample_id in sample_ids:
            try:
                key = int(sample_id)
            except (TypeError, ValueError):
                key = sample_id
            if key not in local or not local.get(key):
                missing.append(sample_id)

        if missing and self.client is not None:
            try:
                fetched = self.client.get_sample_metadata(missing)
            except Exception as exc:  # pragma: no cover - network failure path
                logger.warning("Could not fetch sample metadata: %s", exc)
                fetched = {}
            for sample_id, values in (fetched or {}).items():
                try:
                    key = int(sample_id)
                except (TypeError, ValueError):
                    key = sample_id
                local.setdefault(key, {}).update(values or {})

        self._sample_metadata = local
        self._enrich_with_metadata()
        self._enriched = True
        return self

    def enrich_with_metadata(self) -> "SearchResult":
        """Deprecated alias for :meth:`enrich`."""
        return self.enrich()

    def to_anndata(self) -> ad.AnnData:
        """Materialise the aggregated search result as an observations × genes AnnData.

        When the result carries Leiden grouping (a ``cluster_id`` column),
        observations are unique ``sample_id`` × ``cluster_id`` pairs and
        ``obs`` includes ``cluster_id`` alongside ``cell_type``. Legacy results
        without clusters keep the historical ``sample_id`` × ``cell_type``
        layout. Variables are genes (``gene_sequence``), ``X`` is a sparse
        float32 matrix of relative normalized expression (``rel``), sample
        metadata is included in ``obs`` when available, and provenance is
        stored in ``uns['malva']``.
        """
        self._ensure_loaded()
        if self._df.empty:
            return _empty_anndata()

        frame = self._df.copy()
        if "cell_type" not in frame.columns:
            frame["cell_type"] = "unknown"
        if "gene_sequence" not in frame.columns:
            raise ValueError("SearchResult has no 'gene_sequence' column to use as var_names")

        value_column = "rel"
        if value_column not in frame.columns:
            value_column = "exp" if "exp" in frame.columns else None
        if value_column is None:
            frame["_value"] = 1.0
            value_column = "_value"

        use_clusters = "cluster_id" in frame.columns and frame["cluster_id"].notna().any()
        if use_clusters:
            frame["_cluster_key"] = frame["cluster_id"].astype(str)
            frame["_obs_key"] = frame["sample_id"].astype(str) + ":" + frame["_cluster_key"]
            obs_axis = "sample_id:cluster_id"
            layout = "sample_x_cluster_by_gene"
        else:
            frame["_obs_key"] = (
                frame["sample_id"].astype(str) + ":" + frame["cell_type"].astype(str)
            )
            obs_axis = "sample_id:cell_type"
            layout = "sample_x_cell_type_by_gene"
        frame["_gene_key"] = frame["gene_sequence"].astype(str)

        obs_keys = sorted(pd.unique(frame["_obs_key"]).tolist())
        var_keys = sorted(pd.unique(frame["_gene_key"]).tolist())
        obs_index = {key: idx for idx, key in enumerate(obs_keys)}
        var_index = {key: idx for idx, key in enumerate(var_keys)}

        rows = frame["_obs_key"].map(obs_index).to_numpy(dtype=np.int64)
        cols = frame["_gene_key"].map(var_index).to_numpy(dtype=np.int64)
        values = (
            pd.to_numeric(frame[value_column], errors="coerce")
            .fillna(0.0)
            .to_numpy(dtype=np.float32)
        )
        matrix = sparse.coo_matrix(
            (values, (rows, cols)), shape=(len(obs_keys), len(var_keys)), dtype=np.float32
        ).tocsr()

        # One representative row per observation for metadata columns.
        representative = frame.drop_duplicates("_obs_key").set_index("_obs_key")
        obs_data = {
            "sample_id": representative.loc[obs_keys, "sample_id"].to_numpy(),
            "cell_type": representative.loc[obs_keys, "cell_type"].to_numpy(),
        }
        if use_clusters:
            obs_data["cluster_id"] = representative.loc[obs_keys, "cluster_id"].to_numpy()
        obs = pd.DataFrame(
            obs_data,
            index=pd.Index(_make_unique_names(obs_keys), name="obs_names"),
        )
        metadata = self._sample_metadata
        if metadata:
            aliased = {}
            for sample_id, values in metadata.items():
                row = dict(values or {})
                for original, mapped in self.FIELD_MAPPING.items():
                    if original in row:
                        row[mapped] = row[original]
                aliased[sample_id] = row
            metadata = aliased
        obs = _merge_sample_metadata(obs.reset_index(), metadata)
        obs = obs.set_index("obs_names")
        obs["sample_id"] = _coerce_obs_id(obs["sample_id"])

        # Number of genes with a non-zero value per observation.
        obs["n_genes"] = np.asarray((matrix > 0).sum(axis=1)).ravel().astype(np.int64)

        var = pd.DataFrame(index=pd.Index(var_keys, name="gene_sequence"))

        result = ad.AnnData(X=matrix, obs=obs, var=var)
        uns = {
            "source": "search",
            "job_id": self.job_id,
            "status": self.status,
            "layout": layout,
            "value": value_column,
            "obs_axis": obs_axis,
            "var_axis": "gene_sequence",
        }
        if use_clusters:
            uns["grouping"] = self.grouping
        result.uns["malva"] = _json_safe(uns)
        return result

    def write_h5ad(self, path: Union[str, Path]):
        """Write the aggregate result to ``path`` as a standard ``.h5ad`` file."""
        self.to_anndata().write_h5ad(path)
        return self

    def __repr__(self) -> str:
        self._ensure_loaded()
        if self._df.empty:
            return "SearchResult: No data found"

        lines = []
        lines.append("🔬 Malva Search Results")
        lines.append("=" * 50)

        # FIXED: Always try to get actual cell count first
        if "cell_count" in self._df.columns and not self._df["cell_count"].isna().all():
            total_cells = int(self._df["cell_count"].sum())
            lines.append(f"📊 Total cells: {total_cells:,}")
            lines.append(f"📊 Sample/cell_type combinations: {len(self._df)}")
        else:
            # Fallback: count rows but label correctly
            lines.append(f"📊 Data points: {len(self._df)}")
            lines.append("📊 Individual cell counts not available")

        lines.append(
            f"🧬 Genes/sequences: {self._df['gene_sequence'].nunique() if 'gene_sequence' in self._df.columns else 'N/A'}"
        )
        lines.append(
            f"🧪 Samples: {self._df['sample_id'].nunique() if 'sample_id' in self._df.columns else 'N/A'}"
        )
        lines.append(
            f"🔬 Cell types: {self._df['cell_type'].nunique() if 'cell_type' in self._df.columns else 'N/A'}"
        )

        # Expression stats remain the same (these are per sample/cell_type aggregate)
        if "rel" in self._df.columns:
            lines.append(
                f"📈 Expression range: {self._df['rel'].min():.3f} - {self._df['rel'].max():.3f}"
            )
            lines.append(f"📊 Mean expression: {self._df['rel'].mean():.3f}")

        lines.append("")

        # Metadata status
        if self._enriched:
            lines.append("✅ Enriched with sample metadata")
            biological_fields = [
                f for f in ["organ", "disease", "species", "study"] if f in self._df.columns
            ]
            if biological_fields:
                lines.append(f"🏷️  Available metadata: {', '.join(biological_fields)}")
        else:
            lines.append("ℹ️  Basic expression data only")
            lines.append("💡 Run .enrich_with_metadata() to add sample metadata for filtering by:")
            lines.append("   • Organ, disease, species")
            lines.append("   • Study, laboratory, protocol")
            lines.append("   • Age, sex, development stage")

        lines.append("")
        lines.append("🔍 Available methods:")
        lines.append("   • .filter_by(organ='brain', disease='normal')")
        lines.append("   • .aggregate_by('cell_type')")
        lines.append("   • .plot_expression_by('organ')")
        lines.append("   • .available_filter_fields()")

        return "\n".join(lines)

    def __str__(self) -> str:
        """String representation"""
        return self.__repr__()

    def _repr_html_(self) -> str:
        """HTML representation for Jupyter notebooks"""
        self._ensure_loaded()
        if self._df.empty:
            return "<div><strong>SearchResult:</strong> No data found</div>"

        html = []
        html.append(
            '<div style="border: 1px solid #ddd; padding: 10px; border-radius: 5px; font-family: monospace;">'
        )
        html.append('<h3 style="margin-top: 0;">🔬 Malva Search Results</h3>')

        # Stats table
        html.append('<table style="border-collapse: collapse; margin: 10px 0;">')
        html.append(f"<tr><td><strong>Total cells:</strong></td><td>{len(self._df):,}</td></tr>")
        html.append(
            f"<tr><td><strong>Genes/sequences:</strong></td><td>{self._df['gene_sequence'].nunique() if 'gene_sequence' in self._df.columns else 'N/A'}</td></tr>"
        )
        html.append(
            f"<tr><td><strong>Samples:</strong></td><td>{self._df['sample_id'].nunique() if 'sample_id' in self._df.columns else 'N/A'}</td></tr>"
        )
        html.append(
            f"<tr><td><strong>Cell types:</strong></td><td>{self._df['cell_type'].nunique() if 'cell_type' in self._df.columns else 'N/A'}</td></tr>"
        )

        if "rel" in self._df.columns:
            html.append(
                f"<tr><td><strong>Expression range:</strong></td><td>{self._df['rel'].min():.3f} - {self._df['rel'].max():.3f}</td></tr>"
            )
            html.append(
                f"<tr><td><strong>Mean expression:</strong></td><td>{self._df['rel'].mean():.3f}</td></tr>"
            )

        html.append("</table>")

        # Metadata status
        if self._enriched:
            html.append(
                '<div style="color: green;">✅ <strong>Enriched with sample metadata</strong></div>'
            )
        else:
            html.append(
                '<div style="color: orange;">ℹ️ <strong>Basic expression data only</strong></div>'
            )
            html.append(
                '<div style="margin: 5px 0; font-size: 0.9em;">Run <code>.enrich_with_metadata()</code> to add sample metadata for advanced filtering</div>'
            )

        html.append("</div>")
        return "".join(html)


def _arrays_to_anndata(
    sample_ids: Iterable[Any],
    cell_ids: Iterable[Any],
    genes: Iterable[Any],
    values: Iterable[Any],
    *,
    sample_metadata: Any = None,
    uns: Optional[Dict[str, Any]] = None,
    var_names: Optional[Iterable[str]] = None,
) -> ad.AnnData:
    """Build a cells × genes sparse AnnData from aligned long-format arrays."""
    sample_ids = np.asarray(list(sample_ids), dtype=object)
    cell_ids = np.asarray(list(cell_ids), dtype=object)
    genes = np.asarray([str(gene) for gene in genes], dtype=object)
    values = np.asarray(list(values), dtype=np.float32)
    if len(sample_ids) == 0:
        return _empty_anndata()

    obs_keys = np.asarray(
        [f"{sample}:{cell}" for sample, cell in zip(sample_ids, cell_ids)], dtype=object
    )
    unique_obs = sorted(pd.unique(obs_keys).tolist())
    gene_keys = (
        [str(gene) for gene in var_names]
        if var_names is not None
        else sorted(pd.unique(genes).tolist())
    )
    obs_index = {key: idx for idx, key in enumerate(unique_obs)}
    var_index = {key: idx for idx, key in enumerate(gene_keys)}

    rows = np.fromiter((obs_index[key] for key in obs_keys), dtype=np.int64, count=len(obs_keys))
    cols = np.fromiter((var_index[key] for key in genes), dtype=np.int64, count=len(genes))
    matrix = sparse.coo_matrix(
        (values, (rows, cols)), shape=(len(unique_obs), len(gene_keys)), dtype=np.float32
    ).tocsr()

    first_seen: Dict[str, int] = {}
    for index, key in enumerate(obs_keys):
        first_seen.setdefault(key, index)
    first_positions = [first_seen[key] for key in unique_obs]

    obs = pd.DataFrame(
        {
            "sample_id": sample_ids[first_positions],
            "cell_id": cell_ids[first_positions],
        },
        index=pd.Index(_make_unique_names(unique_obs), name="obs_names"),
    )
    if sample_metadata is not None:
        obs = _merge_sample_metadata(obs.reset_index(), sample_metadata)
        obs = obs.set_index("obs_names")
    obs["sample_id"] = _coerce_obs_id(obs["sample_id"])
    obs["cell_id"] = _coerce_obs_id(obs["cell_id"])

    var = pd.DataFrame(index=pd.Index(gene_keys, name="gene"))
    result = ad.AnnData(X=matrix, obs=obs, var=var)
    if uns:
        result.uns["malva"] = _json_safe(uns)
    return result


class _ObsAxis:
    """Observation axis keyed by integer ``(sample_id, cell_id)`` pairs.

    The common case packs the pair into one ``int64`` (a dense sample code in
    the high 32 bits and the cell id in the low 32 bits), so de-duplication is
    one ``pd.factorize`` plus a binary search over the keys already seen. No
    per-cell string is built until :meth:`finish`, and the final
    ``sample:cell`` names are produced with one NumPy cast. Arbitrary string or
    float identifiers keep the previous, slower object path.
    """

    def __init__(self):
        self._mode: Optional[str] = None
        self._sorted_keys = np.empty(0, dtype=np.int64)
        self._sorted_rows = np.empty(0, dtype=np.int64)
        self._keys_obj = pd.Index([], dtype=object)
        self._samples_parts: List[np.ndarray] = []
        self._cells_parts: List[np.ndarray] = []
        self._sample_codes: Dict[int, int] = {}
        self._sample_code_values: List[int] = []
        self._count = 0

    @property
    def n_obs(self) -> int:
        return self._count

    @property
    def mode(self) -> Optional[str]:
        return self._mode

    @staticmethod
    def _integer_columns(samples: Any, cells: Any) -> Optional[Tuple[np.ndarray, np.ndarray]]:
        """Return non-negative int64 columns, or None when the int key cannot hold them."""
        sample_values = np.asarray(samples)
        cell_values = np.asarray(cells)
        if sample_values.dtype.kind not in "iu" or cell_values.dtype.kind not in "iu":
            return None
        if sample_values.size == 0:
            return (
                np.empty(0, dtype=np.int64),
                np.empty(0, dtype=np.int64),
            )
        limit = np.iinfo(np.int64).max
        if sample_values.dtype.kind == "u" and int(sample_values.max()) > limit:
            return None
        if cell_values.dtype.kind == "u" and int(cell_values.max()) > limit:
            return None
        sample_int = sample_values.astype(np.int64, copy=False)
        cell_int = cell_values.astype(np.int64, copy=False)
        if int(sample_int.min()) < 0 or int(cell_int.min()) < 0:
            return None
        if int(cell_int.max()) >= (1 << 32):
            return None
        return sample_int, cell_int

    @staticmethod
    def _string_keys(samples: Any, cells: Any) -> np.ndarray:
        sample_keys = pd.Series(samples).astype(str)
        cell_keys = pd.Series(cells).astype(str)
        return (sample_keys + ":" + cell_keys).to_numpy(dtype=object)

    def _sample_code(self, value: int) -> int:
        code = self._sample_codes.get(value)
        if code is None:
            code = len(self._sample_code_values)
            self._sample_codes[value] = code
            self._sample_code_values.append(value)
        return code

    def _pack(self, sample_int: np.ndarray, cell_int: np.ndarray) -> np.ndarray:
        if sample_int.size == 0:
            return np.empty(0, dtype=np.int64)
        if int(sample_int.min()) == int(sample_int.max()):
            sample_codes = np.full(
                sample_int.size, self._sample_code(int(sample_int[0])), dtype=np.int64
            )
        else:
            local, unique = pd.factorize(sample_int, sort=False)
            codes = np.fromiter(
                (self._sample_code(int(value)) for value in unique.tolist()),
                dtype=np.int64,
                count=len(unique),
            )
            sample_codes = codes[local]
        return (sample_codes << 32) | cell_int

    def _to_object(self) -> None:
        """Switch to the exact-string path, preserving rows and their order."""
        if self._mode == "object":
            return
        if self._count:
            samples = np.concatenate(self._samples_parts)
            cells = np.concatenate(self._cells_parts)
            self._keys_obj = pd.Index(self._string_keys(samples, cells), dtype=object)
            self._samples_parts = [np.asarray(samples, dtype=object)]
            self._cells_parts = [np.asarray(cells, dtype=object)]
        else:
            self._keys_obj = pd.Index([], dtype=object)
            self._samples_parts = []
            self._cells_parts = []
        self._sorted_keys = np.empty(0, dtype=np.int64)
        self._sorted_rows = np.empty(0, dtype=np.int64)
        self._mode = "object"

    def _add_object(self, samples: Any, cells: Any) -> np.ndarray:
        keys = self._string_keys(samples, cells)
        local, unique = pd.factorize(keys, sort=False)
        codes = self._keys_obj.get_indexer(unique)
        new = codes < 0
        if new.any():
            _, first_index = np.unique(local, return_index=True)
            new_slots = np.flatnonzero(new)
            start = self._count
            codes[new_slots] = np.arange(start, start + new_slots.size, dtype=np.int64)
            self._keys_obj = self._keys_obj.append(pd.Index(unique[new], dtype=object))
            self._samples_parts.append(np.asarray(samples, dtype=object)[first_index[new_slots]])
            self._cells_parts.append(np.asarray(cells, dtype=object)[first_index[new_slots]])
            self._count += int(new_slots.size)
        return np.asarray(codes, dtype=np.int64)[local]

    def add(self, samples: Any, cells: Any) -> np.ndarray:
        """Append one batch and return the global observation row per entry."""
        integer_columns = self._integer_columns(samples, cells)
        if integer_columns is None:
            self._to_object()
            return self._add_object(samples, cells)
        if self._mode == "object":
            return self._add_object(samples, cells)

        self._mode = "int"
        sample_int, cell_int = integer_columns
        keys = self._pack(sample_int, cell_int)
        local, unique = pd.factorize(keys, sort=False)
        positions = np.searchsorted(self._sorted_keys, unique)
        found = np.zeros(unique.size, dtype=bool)
        if self._sorted_keys.size:
            clipped = np.minimum(positions, self._sorted_keys.size - 1)
            found = self._sorted_keys[clipped] == unique
            positions = clipped

        new = ~found
        if new.any():
            _, first_index = np.unique(local, return_index=True)
            new_slots = np.flatnonzero(new)
            new_rows = np.arange(self._count, self._count + new_slots.size, dtype=np.int64)
            all_keys = np.concatenate([self._sorted_keys, unique[new]])
            all_rows = np.concatenate([self._sorted_rows, new_rows])
            order = np.argsort(all_keys, kind="stable")
            self._sorted_keys = all_keys[order]
            self._sorted_rows = all_rows[order]
            self._samples_parts.append(sample_int[first_index[new_slots]])
            self._cells_parts.append(cell_int[first_index[new_slots]])
            self._count += int(new_slots.size)
            positions = np.searchsorted(self._sorted_keys, unique)

        return self._sorted_rows[positions][local]

    def finish(self, *, sort: bool) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return names, samples, cells, and the row order for ``sort``."""
        count = self._count
        if count == 0:
            empty = np.empty(0, dtype=object)
            return (
                empty,
                np.empty(0, dtype=np.int64),
                np.empty(0, dtype=np.int64),
                np.empty(0, dtype=np.int64),
            )
        samples = np.concatenate(self._samples_parts)
        cells = np.concatenate(self._cells_parts)
        if self._mode == "int":
            raw = np.char.add(
                np.char.add(samples.astype(str), ":"),
                cells.astype(str),
            ).astype(object)
        else:
            raw = self._keys_obj.to_numpy()
        order = np.argsort(raw, kind="stable") if sort else np.arange(count)
        ordered_raw = raw[order]
        if self._mode == "int":
            names = ordered_raw
        else:
            names = np.asarray(_make_unique_names(ordered_raw), dtype=object)
        return names, samples[order], cells[order], order


class _AnnDataAccumulator:
    """Fold expression batches into one cells × genes CSR matrix.

    The accumulator is the single implementation behind
    :meth:`CellExpressionStream.to_anndata` and the chunked mode of
    :meth:`CellExpressionStream.iter_anndata`. It keeps

    * the observation axis in first-seen order, named ``sample_id:cell_id``;
    * the variable axis in first-seen order, so the column of a gene that has
      already been seen never moves;
    * one CSR block per ingested batch with ``cells_in_batch`` rows and every
      gene discovered so far as columns.

    Compact streams hand over :class:`~malva_client.stream_codec.ExpressionBatch`
    objects whose genes are integer codes, so a batch costs numeric array work
    only: no per-cell strings, no repeated string factorization, and no full
    ``var`` re-factorization. Plain DataFrames keep the same behaviour through
    the array path below. Blocks are widened by metadata only when a batch
    introduces new genes and stacked with one :func:`scipy.sparse.vstack` in
    :meth:`finish`, so the stream never materialises a concatenated copy of all
    batches. Cells split across server batches are folded into one observation
    row at that point.
    """

    def __init__(
        self,
        *,
        sample_metadata: Any = None,
        uns: Optional[Dict[str, Any]] = None,
    ):
        self._sample_metadata = sample_metadata
        self._uns = uns
        self._obs = _ObsAxis()
        self._var_names: List[str] = []
        self._var_name_to_code: Dict[str, int] = {}
        # Client feature code -> accumulator column. Codes arrive in
        # first-appearance order, so the table only ever grows.
        self._client_code_map = np.empty(0, dtype=np.int64)
        self._blocks: List[sparse.csr_matrix] = []
        self._block_rows: List[np.ndarray] = []

    @property
    def n_obs(self) -> int:
        """Number of distinct observations ingested so far."""
        return self._obs.n_obs

    @property
    def n_vars(self) -> int:
        """Number of distinct genes discovered so far."""
        return len(self._var_names)

    @property
    def bytes_estimate(self) -> int:
        """Approximate memory held by the blocks and the label indexes.

        Counts the sparse arrays exactly and adds a rough per-label overhead,
        which is enough to drive a progress bar without scanning every string.
        """
        sparse_bytes = sum(
            block.data.nbytes + block.indices.nbytes + block.indptr.nbytes for block in self._blocks
        )
        return int(sparse_bytes + 64 * self.n_obs + 64 * self.n_vars)

    def _var_column(self, name: str) -> int:
        column = self._var_name_to_code.get(name)
        if column is None:
            column = len(self._var_names)
            self._var_name_to_code[name] = column
            self._var_names.append(name)
        return column

    def _client_columns(self, batch: stream_codec.ExpressionBatch) -> np.ndarray:
        """Map a compact batch's client codes to accumulator columns."""
        new_codes = batch.new_codes
        highest = int(new_codes.max()) if new_codes.size else -1
        if batch.gene_codes.size:
            highest = max(highest, int(batch.gene_codes.max()))
        if highest >= self._client_code_map.size:
            grown = np.full(highest + 1, -1, dtype=np.int64)
            grown[: self._client_code_map.size] = self._client_code_map
            self._client_code_map = grown
        if new_codes.size:
            for code in new_codes.tolist():
                name = str(batch.gene_names[code])
                column = self._var_column(name)
                self._client_code_map[code] = column
        return self._client_code_map[batch.gene_codes]

    def _dataframe_columns(self, batch: pd.DataFrame) -> np.ndarray:
        """Map a DataFrame's gene strings to accumulator columns."""
        genes = batch["gene"].astype(str)
        local, unique = pd.factorize(genes, sort=False)
        columns = np.fromiter(
            (self._var_column(str(name)) for name in unique),
            dtype=np.int64,
            count=len(unique),
        )
        return columns[local]

    @staticmethod
    def _block_shape(obs_rows: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Return distinct block rows and the local row per entry.

        Compact frames carry complete cells in request order, so their global
        rows are usually non-decreasing and grouped. That path avoids a hash
        pass and uses the run boundaries directly. Anything else falls back to
        ``np.unique``.
        """
        if obs_rows.size == 0:
            return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
        if np.all(obs_rows[1:] >= obs_rows[:-1]):
            changes = np.flatnonzero(obs_rows[1:] != obs_rows[:-1]) + 1
            starts = np.concatenate(([0], changes))
            block_rows = obs_rows[starts]
            counts = np.diff(np.append(starts, obs_rows.size))
            local_rows = np.repeat(np.arange(block_rows.size, dtype=np.int64), counts)
            return block_rows, local_rows
        block_rows, local_rows = np.unique(obs_rows, return_inverse=True)
        return block_rows.astype(np.int64, copy=False), local_rows.astype(np.int64, copy=False)

    @staticmethod
    def _csr_block(
        obs_rows: np.ndarray,
        var_columns: np.ndarray,
        values: np.ndarray,
        n_vars: int,
    ) -> Tuple[sparse.csr_matrix, np.ndarray]:
        """Build one block from row pointers without sorting its columns.

        The server does not promise that feature positions arrive in ascending
        order within a cell, and the final variable axis is only known after
        the last batch. Sorting every block here and sorting again for the
        final column permutation would scan the indices twice. The block is
        therefore left non-canonical; :meth:`finish` sorts and sums duplicate
        entries exactly once, after the columns have reached their final order.
        """
        block_rows, local_rows = _AnnDataAccumulator._block_shape(obs_rows)
        n_rows = int(block_rows.size)
        counts = np.bincount(local_rows, minlength=n_rows)
        indptr = np.empty(n_rows + 1, dtype=np.int64)
        indptr[0] = 0
        np.cumsum(counts, out=indptr[1:])
        index_dtype = np.int32 if n_vars < (1 << 31) else np.int64
        block = sparse.csr_matrix(
            (
                values.astype(np.float32, copy=False),
                var_columns.astype(index_dtype, copy=False),
                indptr,
            ),
            shape=(n_rows, n_vars),
            copy=False,
        )
        return block, block_rows

    def add(self, batch: Any) -> "_AnnDataAccumulator":
        """Ingest one batch without iterating its rows in Python."""
        if batch is None:
            return self
        if isinstance(batch, stream_codec.ExpressionBatch):
            if batch.values.size == 0:
                return self
            obs_rows = self._obs.add(batch.sample_ids, batch.cell_ids)
            var_columns = self._client_columns(batch)
            if var_columns.size and bool((var_columns < 0).any()):
                raise ValueError("Expression batch references an unknown feature code")
            if self._blocks and self._blocks[0].shape[1] != self.n_vars:
                self._widen_blocks(self.n_vars)
            block, block_rows = self._csr_block(obs_rows, var_columns, batch.values, self.n_vars)
            self._blocks.append(block)
            self._block_rows.append(block_rows)
            return self
        if not isinstance(batch, pd.DataFrame):
            raise TypeError("Expression batches must be DataFrames or ExpressionBatch objects")
        if batch.empty:
            return self
        required = {"sample_id", "cell_id", "gene", "value"}
        missing = required.difference(batch.columns)
        if missing:
            raise ValueError(
                "Expression batches must contain sample_id, cell_id, gene, and value "
                f"columns (missing: {', '.join(sorted(missing))})"
            )

        obs_rows = self._obs.add(
            batch["sample_id"].to_numpy(copy=False),
            batch["cell_id"].to_numpy(copy=False),
        )
        var_columns = self._dataframe_columns(batch)
        if self._blocks and self._blocks[0].shape[1] != self.n_vars:
            self._widen_blocks(self.n_vars)
        values = pd.to_numeric(batch["value"], errors="coerce").fillna(0.0)
        block, block_rows = self._csr_block(
            obs_rows, var_columns, values.to_numpy(dtype=np.float32), self.n_vars
        )
        self._blocks.append(block)
        self._block_rows.append(block_rows)
        return self

    def _widen_blocks(self, n_vars: int) -> None:
        """Extend existing blocks to ``n_vars`` columns without copying data.

        New genes are appended to the variable axis, so a block keeps its data,
        indices and row pointers; only the declared shape changes.
        """
        self._blocks = [
            block
            if block.shape[1] == n_vars
            else sparse.csr_matrix(
                (block.data, block.indices, block.indptr),
                shape=(block.shape[0], n_vars),
                copy=False,
            )
            for block in self._blocks
        ]

    def _stack(self) -> sparse.csr_matrix:
        matrix = sparse.vstack(self._blocks, format="csr", dtype=np.float32)
        if matrix.shape[0] == self.n_obs:
            rows = np.concatenate(self._block_rows) if self._block_rows else np.empty(0)
            if rows.size == self.n_obs and np.array_equal(
                rows, np.arange(self.n_obs, dtype=np.int64)
            ):
                return matrix
        # A cell whose entries arrived in more than one batch owns one row per
        # block. Sum those rows back into the single observation row.
        rows = np.concatenate(self._block_rows)
        selector = sparse.csr_matrix(
            (np.ones(rows.size, dtype=np.float32), (rows, np.arange(rows.size))),
            shape=(self.n_obs, rows.size),
            dtype=np.float32,
        )
        return (selector @ matrix).tocsr()

    @staticmethod
    def _reorder_columns(matrix: sparse.csr_matrix, order: np.ndarray) -> sparse.csr_matrix:
        """Permute CSR columns and canonicalise the result in one pass.

        ``sum_duplicates`` sorts each row and sums duplicate gene entries, which
        covers both the column permutation and any duplicate ``(cell, gene)``
        pair that arrived in one batch or in several stores.
        """
        if order.size and not np.array_equal(order, np.arange(order.size)):
            inverse = np.empty(order.size, dtype=matrix.indices.dtype)
            inverse[order] = np.arange(order.size, dtype=matrix.indices.dtype)
            matrix = sparse.csr_matrix(
                (matrix.data, inverse[matrix.indices], matrix.indptr),
                shape=matrix.shape,
                copy=False,
            )
        matrix.sum_duplicates()
        return matrix

    def finish(self, *, sort: bool = False) -> ad.AnnData:
        """Return the AnnData for everything ingested so far.

        With ``sort=False`` observations and variables keep first-seen order.
        With ``sort=True`` both axes are sorted by name, which is the order
        :meth:`CellExpressionStream.to_anndata` has always returned.
        """
        if self.n_obs == 0 or self.n_vars == 0:
            return _empty_anndata()
        names, samples, cells, obs_order = self._obs.finish(sort=sort)
        var_names = np.asarray(self._var_names, dtype=object)
        var_order = (
            np.argsort(var_names, kind="stable")
            if sort
            else np.arange(var_names.size, dtype=np.int64)
        )

        matrix = self._stack()
        if sort and not np.array_equal(obs_order, np.arange(obs_order.size)):
            matrix = matrix[obs_order]
        matrix = self._reorder_columns(matrix, var_order)

        obs = pd.DataFrame(
            {"sample_id": samples, "cell_id": cells},
            index=pd.Index(names, name="obs_names"),
        )
        if self._sample_metadata is not None:
            obs = _merge_sample_metadata(obs.reset_index(), self._sample_metadata)
            obs = obs.set_index("obs_names")
        if self._obs.mode != "int":
            obs["sample_id"] = _coerce_obs_id(obs["sample_id"])
            obs["cell_id"] = _coerce_obs_id(obs["cell_id"])

        var = pd.DataFrame(index=pd.Index(var_names[var_order], name="gene"))
        result = ad.AnnData(X=matrix, obs=obs, var=var)
        if self._uns:
            result.uns["malva"] = _json_safe(self._uns)
        return result

    def flush(self) -> ad.AnnData:
        """Return the current chunk and start a new one on the same var axis.

        Observations and blocks are cleared; the genes discovered so far stay,
        so the next chunk keeps their column positions and appends new genes at
        the end.
        """
        chunk = self.finish()
        self._obs = _ObsAxis()
        self._blocks = []
        self._block_rows = []
        return chunk


class CellExpressionStream:
    """Iterable wrapper around a server cell-expression stream.

    Iterating the object yields the same pandas DataFrames as before: one frame
    per server batch with ``sample_id``, ``cell_id``, ``store_index``, ``gene``
    and ``value`` columns. The convenience methods materialise those batches as
    standard AnnData objects.

    Per-cell metadata supplied as ``cell_metadata`` (a DataFrame or a dict keyed
    by ``(sample_id, cell_id)``) is joined into ``obs`` by every conversion
    method. When the stream was built from an explicit ``cells`` list and no
    metadata was supplied, the first conversion fetches it once with
    ``MalvaClient.get_cells_by_metadata``; :meth:`enrich` shares that state.
    Pass ``include_cell_metadata=False`` to skip both the fetch and the join.
    """

    def __init__(
        self,
        batches: Any,
        *,
        client: Optional[Any] = None,
        dataset_id: Optional[str] = None,
        sample_ids: Optional[List[Any]] = None,
        gene_ids: Optional[List[str]] = None,
        sample_metadata: Optional[Any] = None,
        cells: Optional[Iterable[Any]] = None,
        cell_metadata: Optional[Any] = None,
        include_cell_metadata: bool = True,
        fast_batches: Optional[Any] = None,
    ):
        self._batches = batches
        self._fast_batches = fast_batches
        self.client = client
        self.dataset_id = dataset_id
        self.sample_ids = list(sample_ids) if sample_ids is not None else None
        self.gene_ids = list(gene_ids) if gene_ids is not None else None
        self._sample_metadata = _metadata_to_frame(sample_metadata)
        self._cells = _normalise_cell_pairs(cells) if cells is not None else None
        self._cell_metadata = _cell_metadata_frame(cell_metadata)
        self.include_cell_metadata = bool(include_cell_metadata)
        self._cell_metadata_fetched = False
        self._enriched = False

    def __iter__(self):
        for batch in self._iter_raw():
            if isinstance(batch, stream_codec.ExpressionBatch):
                yield batch.to_frame()
            else:
                yield batch

    def _iter_raw(self):
        """Yield the internal batches: expression arrays when the stream has them."""
        if self._fast_batches is not None:
            source = self._fast_batches()
        else:
            source = self._batches
        source = source() if callable(source) else source
        return iter(source)

    def _batch_to_anndata(
        self,
        batch: Any,
        *,
        uns: Optional[Dict[str, Any]] = None,
    ) -> ad.AnnData:
        """Convert one internal batch, using the array path when available."""
        if isinstance(batch, stream_codec.ExpressionBatch):
            accumulator = _AnnDataAccumulator(
                sample_metadata=self._sample_metadata,
                uns=uns,
            )
            # A standalone batch has no earlier accumulator to seed its code
            # table, so every code it uses counts as new for this conversion.
            accumulator.add(
                stream_codec.ExpressionBatch(
                    batch.sample_ids,
                    batch.cell_ids,
                    batch.gene_codes,
                    batch.values,
                    batch.store_index,
                    batch.gene_names,
                    np.unique(batch.gene_codes),
                )
            )
            return accumulator.finish(sort=True)
        return _frame_to_anndata(
            batch,
            sample_metadata=self._sample_metadata,
            uns=uns,
        )

    def __repr__(self) -> str:
        return f"CellExpressionStream(dataset_id={self.dataset_id!r})"

    @property
    def cell_metadata(self) -> pd.DataFrame:
        """Resolved per-cell metadata, empty when none was supplied or fetched."""
        return self._cell_metadata.copy()

    def enrich(
        self,
        sample_metadata: Optional[Union[pd.DataFrame, Dict[Any, Any]]] = None,
        cell_metadata: Optional[Any] = None,
    ):
        """Attach metadata used by the AnnData conversion methods.

        ``sample_metadata`` is keyed by ``sample_id``. ``cell_metadata`` is a
        DataFrame or dict keyed by ``(sample_id, cell_id)`` and is joined into
        ``obs``. When the stream was created from an explicit ``cells`` list and
        no cell metadata is available yet, the client fetches it once for those
        cells with ``get_cells_by_metadata(..., include_cell_metadata=True)``.
        The conversion methods do this automatically; calling ``enrich`` is only
        needed to supply metadata or fetch it ahead of time.
        ``include_cell_metadata=False`` skips that fetch.
        """
        if sample_metadata is not None:
            meta = _metadata_to_frame(sample_metadata)
            if self._sample_metadata.empty:
                self._sample_metadata = meta
            else:
                self._sample_metadata = pd.concat(
                    [self._sample_metadata, meta], ignore_index=True
                ).drop_duplicates("sample_id", keep="last")

        if cell_metadata is not None:
            incoming = _cell_metadata_frame(cell_metadata)
            if self._cell_metadata.empty:
                self._cell_metadata = incoming
            elif not incoming.empty:
                self._cell_metadata = pd.concat(
                    [self._cell_metadata, incoming], ignore_index=True
                ).drop_duplicates(["sample_id", "cell_id"], keep="last")

        self._ensure_enriched()

        if (
            (self._sample_metadata.empty or not self._enriched)
            and self.client is not None
            and self.sample_ids
        ):
            known = set()
            if not self._sample_metadata.empty and "sample_id" in self._sample_metadata.columns:
                known = {str(value) for value in self._sample_metadata["sample_id"].tolist()}
            missing = [sample_id for sample_id in self.sample_ids if str(sample_id) not in known]
            if missing:
                try:
                    fetched = self.client.get_sample_metadata(missing)
                except Exception as exc:  # pragma: no cover - network failure path
                    logger.warning("Could not fetch sample metadata: %s", exc)
                    fetched = {}
                if fetched:
                    meta = _metadata_to_frame(fetched)
                    if self._sample_metadata.empty:
                        self._sample_metadata = meta
                    else:
                        self._sample_metadata = pd.concat(
                            [self._sample_metadata, meta], ignore_index=True
                        ).drop_duplicates("sample_id", keep="last")
        self._enriched = True
        return self

    def _ensure_enriched(self) -> "CellExpressionStream":
        """Fetch per-cell metadata once, before any AnnData conversion.

        The conversion methods call this so a stream built from an explicit
        ``cells`` list gets ``cell_type``, ``total_counts`` and the other
        metadata fields without an explicit :meth:`enrich`. ``enrich`` shares
        this state, so mixing conversions never repeats the request.
        """
        if self._cell_metadata_fetched:
            return self
        self._cell_metadata_fetched = True
        if (
            not self.include_cell_metadata
            or not self._cell_metadata.empty
            or not self._cells
            or self.client is None
        ):
            return self

        sample_ids = sorted({int(sample_id) for sample_id, _ in self._cells})
        try:
            fetched = self.client.get_cells_by_metadata(
                sample_ids=sample_ids,
                include_cell_metadata=True,
            )
        except Exception as exc:  # pragma: no cover - network failure path
            logger.warning("Could not fetch cell metadata: %s", exc)
            return self
        if fetched is not None and not fetched.empty:
            self._cell_metadata = _restrict_cell_metadata(fetched, self._cells)
        return self

    def _with_cell_metadata(self, adata: ad.AnnData) -> ad.AnnData:
        """Join the resolved per-cell metadata unless the caller opted out."""
        if not self.include_cell_metadata:
            return adata
        return _attach_cell_metadata(adata, self._cell_metadata)

    def _uns(self) -> Dict[str, Any]:
        return {
            "source": "cell_expression_stream",
            "dataset_id": self.dataset_id,
            "sample_ids": self.sample_ids,
            "gene_ids": self.gene_ids,
            "layout": "cells_by_genes",
        }

    def to_anndata(self) -> ad.AnnData:
        """Materialise the full stream as a cells × genes sparse AnnData.

        Observation names are ``sample_id:cell_id`` and variables are genes,
        both in sorted order. The stream is folded into per-batch CSR blocks as
        it arrives, so peak memory stays close to one copy of the expression
        data instead of holding every batch plus a concatenated copy. This is a
        terminal operation: the whole stream is consumed and cannot be
        re-converted. Per-cell metadata resolved on the stream becomes ``obs``
        columns unless ``include_cell_metadata=False``.
        """
        self._ensure_enriched()
        accumulator = _AnnDataAccumulator(
            sample_metadata=self._sample_metadata,
            uns=self._uns(),
        )
        for batch in self._iter_raw():
            accumulator.add(batch)
        return self._with_cell_metadata(accumulator.finish(sort=True))

    def iter_anndata(self, chunk_obs: Optional[int] = None):
        """Yield sparse AnnData parts while the stream is consumed.

        ``chunk_obs=None`` (the default) yields one AnnData per server batch,
        each with its own sorted variable axis. Combine the parts with
        ``anndata.concat(parts, join="outer", fill_value=0)``.

        ``chunk_obs=N`` groups consecutive batches until a chunk holds at least
        ``N`` cells, yields that chunk, and starts the next one. Chunks share a
        growing variable axis: genes keep the position where they first
        appeared and genes discovered later are appended, so an emitted chunk
        never contains a gene first seen afterwards. To build one matrix from
        several chunks, use ``anndata.concat(chunks, join="outer",
        fill_value=0)`` or zero-pad the shorter chunks yourself; concatenation
        is only needed to add the columns discovered later, not to align the
        genes already present. The last chunk may hold fewer than ``N`` cells.

        Chunks are cut at batch boundaries. A cell whose entries are spread over
        two batches inside one chunk becomes a single observation; if the
        server splits it across a chunk boundary, the cell appears in both
        chunks and the caller decides how to merge it.

        Each part carries ``uns["malva"]`` with ``batch`` or ``chunk`` set and
        the same per-cell metadata columns in ``obs``, unless
        ``include_cell_metadata=False``. Either mode is terminal: the stream is
        consumed once.
        """
        self._ensure_enriched()
        if chunk_obs is None:
            for batch in self._iter_raw():
                if batch is None:
                    continue
                if isinstance(batch, pd.DataFrame) and batch.empty:
                    continue
                uns = self._uns()
                uns["batch"] = True
                yield self._with_cell_metadata(self._batch_to_anndata(batch, uns=uns))
            return

        if isinstance(chunk_obs, bool) or not isinstance(chunk_obs, int) or chunk_obs < 1:
            raise ValueError("chunk_obs must be a positive integer or None")
        uns = self._uns()
        uns["chunk"] = True
        accumulator = _AnnDataAccumulator(
            sample_metadata=self._sample_metadata,
            uns=uns,
        )
        for batch in self._iter_raw():
            accumulator.add(batch)
            if accumulator.n_obs >= chunk_obs:
                yield self._with_cell_metadata(accumulator.flush())
        if accumulator.n_obs:
            yield self._with_cell_metadata(accumulator.flush())

    def write_h5ad(self, path: Union[str, Path]):
        """Write the stream to ``path`` with bounded memory.

        The stream is spooled to a temporary SQLite database, then assembled in
        cell chunks of at most ``cell_chunk_size`` observations. Only one chunk
        is held in memory at a time. Per-cell metadata is joined into ``obs``
        for every chunk unless ``include_cell_metadata=False``. Read the result
        lazily with ``anndata.read_h5ad(path, backed="r")``.
        """
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        cell_chunk_size = 10_000
        self._ensure_enriched()
        part_paths: List[str] = []
        with tempfile.TemporaryDirectory(prefix="malva_stream_") as tmpdir:
            db_path = str(Path(tmpdir) / "entries.sqlite")
            connection = sqlite3.connect(db_path)
            try:
                connection.execute(
                    "CREATE TABLE entries (sample_id, cell_id, gene TEXT, value REAL)"
                )
                empty = True
                for batch in self:
                    if batch is None or batch.empty:
                        continue
                    required = {"sample_id", "cell_id", "gene", "value"}
                    missing = required.difference(batch.columns)
                    if missing:
                        raise ValueError(
                            "Expression batches must contain sample_id, cell_id, gene, and "
                            f"value columns (missing: {', '.join(sorted(missing))})"
                        )
                    empty = False
                    rows = [
                        (
                            sample_id,
                            cell_id,
                            str(gene),
                            float(value) if value is not None else 0.0,
                        )
                        for sample_id, cell_id, gene, value in zip(
                            batch["sample_id"].tolist(),
                            batch["cell_id"].tolist(),
                            batch["gene"].tolist(),
                            pd.to_numeric(batch["value"], errors="coerce").fillna(0.0).tolist(),
                        )
                    ]
                    connection.executemany(
                        "INSERT INTO entries VALUES (?, ?, ?, ?)",
                        rows,
                    )
                connection.commit()

                if empty:
                    _empty_anndata().write_h5ad(path)
                    return self

                var_names = [
                    row[0]
                    for row in connection.execute(
                        "SELECT DISTINCT gene FROM entries ORDER BY gene"
                    ).fetchall()
                ]

                cursor = connection.execute(
                    "SELECT sample_id, cell_id, gene, value FROM entries "
                    "ORDER BY sample_id, cell_id, gene"
                )
                part_index = 0
                while True:
                    chunk_sample: List[Any] = []
                    chunk_cell: List[Any] = []
                    chunk_gene: List[Any] = []
                    chunk_value: List[float] = []
                    seen_cells = set()
                    while len(seen_cells) < cell_chunk_size:
                        row = cursor.fetchone()
                        if row is None:
                            break
                        sample_id, cell_id, gene, value = row
                        chunk_sample.append(sample_id)
                        chunk_cell.append(cell_id)
                        chunk_gene.append(gene)
                        chunk_value.append(value)
                        seen_cells.add((sample_id, cell_id))
                    if not chunk_sample:
                        break
                    part = self._with_cell_metadata(
                        _arrays_to_anndata(
                            chunk_sample,
                            chunk_cell,
                            chunk_gene,
                            chunk_value,
                            sample_metadata=self._sample_metadata,
                            uns=self._uns(),
                            var_names=var_names,
                        )
                    )
                    part_path = str(Path(tmpdir) / f"part_{part_index:05d}.h5ad")
                    part.write_h5ad(part_path, compression="gzip")
                    part_paths.append(part_path)
                    part_index += 1
            finally:
                connection.close()

            if not part_paths:
                _empty_anndata().write_h5ad(path)
                return self

            if len(part_paths) == 1:
                import shutil

                shutil.copyfile(part_paths[0], path)
                return self

            concat_on_disk = getattr(getattr(ad, "experimental", None), "concat_on_disk", None)
            if concat_on_disk is not None:
                if path.exists():
                    path.unlink()
                concat_on_disk(
                    part_paths,
                    path,
                    join="outer",
                    fill_value=0,
                    uns_merge="first",
                )
            else:  # pragma: no cover - compatibility with old anndata
                parts = [ad.read_h5ad(part_path) for part_path in part_paths]
                ad.concat(parts, join="outer", fill_value=0).write_h5ad(path)
        return self


class MetacellMatchResult:
    """Small, DataFrame-like result returned by :meth:`MalvaClient.find_metacells`."""

    def __init__(
        self,
        matches: pd.DataFrame,
        *,
        client: Optional[Any] = None,
        dataset_id: Optional[str] = None,
        groupby: Optional[str] = None,
        cluster_order: Optional[List[str]] = None,
        sample_metadata: Optional[Any] = None,
        representation: Optional[str] = None,
        cell_type_scores: Optional[pd.DataFrame] = None,
    ):
        self._matches = matches.copy()
        self.client = client
        self.dataset_id = dataset_id
        self.groupby = groupby
        self.cluster_order = list(cluster_order or [])
        self._sample_metadata = _metadata_to_frame(sample_metadata)
        self.representation = representation
        self._cell_type_scores = (
            cell_type_scores.copy()
            if isinstance(cell_type_scores, pd.DataFrame)
            else pd.DataFrame()
        )
        self.labels_: Optional[pd.DataFrame] = None

    def __getattr__(self, name: str):
        if name.startswith("_"):
            raise AttributeError(name)
        return getattr(self._matches, name)

    def __getitem__(self, key):
        return self._matches[key]

    def __len__(self):
        return len(self._matches)

    def __repr__(self) -> str:
        return f"MetacellMatchResult({len(self._matches)} rows)\n{self._matches!r}"

    def to_dataframe(self) -> pd.DataFrame:
        """Return the ranked metacell matches as a pandas DataFrame."""
        return self._matches.copy()

    def to_pandas(self) -> pd.DataFrame:
        """Deprecated alias for :meth:`to_dataframe`."""
        return self.to_dataframe()

    def enrich(self, sample_metadata: Optional[Union[pd.DataFrame, Dict[Any, Any]]] = None):
        """Merge local sample metadata (and keep metacell columns) in place."""
        meta = self._sample_metadata
        if sample_metadata is not None:
            incoming = _metadata_to_frame(sample_metadata)
            if meta.empty:
                meta = incoming
            else:
                meta = pd.concat([meta, incoming], ignore_index=True).drop_duplicates(
                    "sample_id", keep="last"
                )
        self._sample_metadata = meta
        if not meta.empty:
            self._matches = _merge_sample_metadata(self._matches, meta)
        return self

    def assign_labels(
        self,
        adata: Optional[Any] = None,
        groupby: Optional[str] = None,
        *,
        column: str = "malva_cell_type",
        confidence_column: Optional[str] = None,
        weight: str = "auto",
        write_to_obs: bool = True,
        label_column: str = "cell_type",
    ) -> pd.DataFrame:
        """Assign one Malva label per local cluster.

        By default the label is the metacell ``cell_type``. Any categorical
        sample-metadata column present on the matches can be projected instead
        by passing ``label_column`` — e.g. ``label_column="disease"`` or
        ``label_column="patient"`` after :meth:`enrich`. Labels are chosen by
        summing the neighbour weights per value of ``label_column`` for each
        cluster. Confidence is the winning share of the total weight.

        With the new ``method="hellinger"`` / ``"panel_lda"`` spaces the server
        returns per-cell-type top-k scores. ``weight="auto"`` (the default) uses
        those scores when present and falls back to the legacy similarity sum
        for raw-cosine results. Pass ``weight="similarity"`` or ``weight="rank"``
        to force the legacy neighbour aggregation. Server scores are specific to
        metacell ``cell_type``, so any other ``label_column`` always uses the
        neighbour aggregation.

        When ``adata`` is supplied (and ``write_to_obs`` is true), the labels
        are written to ``adata.obs[column]``.
        """
        if self._matches.empty:
            labels = pd.DataFrame(
                columns=["cluster", label_column, "confidence", "n_metacells", "weight"]
            )
            self.labels_ = labels
            return labels

        frame = self._matches.copy()
        if label_column not in frame.columns:
            raise ValueError(f"Metacell matches have no '{label_column}' column")
        if "cluster" not in frame.columns:
            raise ValueError("Metacell matches have no 'cluster' column")
        if weight == "auto":
            weight = "server" if not self._cell_type_scores.empty else "similarity"
        if weight == "server":
            if self._cell_type_scores.empty or label_column != "cell_type":
                # Per-cell-type scores cannot be projected onto another column.
                weight = "similarity"
            else:
                labels = self._labels_from_scores()
                self.labels_ = labels
                if adata is not None and write_to_obs:
                    self._write_labels(
                        adata, groupby, column, confidence_column, labels, label_column
                    )
                return labels
        if weight not in frame.columns:
            weight = "similarity" if "similarity" in frame.columns else None
        if weight is None:
            frame["_weight"] = 1.0
            weight = "_weight"
        frame["_weight"] = pd.to_numeric(frame[weight], errors="coerce").fillna(0.0)

        grouped = (
            frame.groupby(["cluster", label_column], observed=True)
            .agg(weight=("_weight", "sum"), n_metacells=("metacell_id", "nunique"))
            .reset_index()
        )
        total = grouped.groupby("cluster", observed=True)["weight"].transform("sum")
        grouped["confidence"] = np.where(total > 0, grouped["weight"] / total, 0.0)
        best = (
            grouped.sort_values(["cluster", "weight"], ascending=[True, False])
            .drop_duplicates("cluster")
            .set_index("cluster")
        )
        labels = best[[label_column, "confidence", "n_metacells", "weight"]].copy()
        labels.index.name = "cluster"
        if self.cluster_order:
            order = [cluster for cluster in self.cluster_order if cluster in labels.index]
            order += [cluster for cluster in labels.index if cluster not in order]
            labels = labels.loc[order]
        labels = labels.reset_index()
        self.labels_ = labels

        if adata is not None and write_to_obs:
            self._write_labels(adata, groupby, column, confidence_column, labels, label_column)
        return labels

    def _labels_from_scores(self) -> pd.DataFrame:
        scores = self._cell_type_scores.copy()
        scores["score"] = pd.to_numeric(scores["score"], errors="coerce").fillna(0.0)
        positive = scores["score"].clip(lower=0.0)
        # Confidence is the winning share of the five strongest candidate
        # types, not of all 300+ atlas labels.  This keeps the value comparable
        # to the legacy top-neighbour confidence while still being relative.
        top5 = positive.groupby(scores["cluster"], observed=True).apply(
            lambda s: float(s.nlargest(5).sum())
        )
        denom = scores["cluster"].map(top5).astype(float)
        scores["confidence"] = np.where(denom > 0, positive / denom, 0.0)
        best = (
            scores.sort_values(["cluster", "score"], ascending=[True, False])
            .drop_duplicates("cluster")
            .set_index("cluster")
        )
        labels = best[["cell_type", "confidence", "n_metacells", "score"]].copy()
        labels = labels.rename(columns={"score": "weight"})
        labels.index.name = "cluster"
        if self.cluster_order:
            order = [cluster for cluster in self.cluster_order if cluster in labels.index]
            order += [cluster for cluster in labels.index if cluster not in order]
            labels = labels.loc[order]
        return labels.reset_index()

    def _write_labels(
        self, adata, groupby, column, confidence_column, labels, label_column="cell_type"
    ) -> None:
        groupby = groupby or self.groupby
        if groupby is None:
            raise ValueError("groupby is required when writing labels to adata.obs")
        if groupby not in adata.obs.columns:
            raise KeyError(f"'{groupby}' is not a column in adata.obs")
        mapping = dict(zip(labels["cluster"].astype(str), labels[label_column]))
        values = adata.obs[groupby].astype(str)
        adata.obs[column] = values.map(mapping).astype("category")
        if confidence_column:
            confidence_map = dict(zip(labels["cluster"].astype(str), labels["confidence"]))
            adata.obs[confidence_column] = values.map(confidence_map).astype(float)


class CellExpressionMatrixResult:
    """
    Per-cell result returned by MalvaClient.retrieve_cells().

    New results are built directly from search and metadata endpoints. The
    older ZIP-backed constructor remains supported for compatibility.
    """

    def __init__(
        self,
        archive_path: Optional[Union[str, Path]] = None,
        export_record: Optional[Dict[str, Any]] = None,
        client: Optional["MalvaClient"] = None,
        *,
        cells: Optional[pd.DataFrame] = None,
        features: Optional[pd.DataFrame] = None,
        matrix_entries: Optional[pd.DataFrame] = None,
        normalization_factors: Optional[pd.DataFrame] = None,
        sample_metadata: Optional[pd.DataFrame] = None,
        barcodes: Optional[pd.DataFrame] = None,
        job_id: Optional[str] = None,
        source: str = "direct",
    ):
        self.archive_path = Path(archive_path) if archive_path is not None else None
        self.export_record = export_record or {}
        self.client = client
        self.export_id = self.export_record.get("export_id")
        self.job_id = job_id or self.export_record.get("job_id")
        self.source = source or self.export_record.get("source", "direct")
        self.status = self.export_record.get("status", "completed")

        self._cells_df: Optional[pd.DataFrame] = cells.copy() if cells is not None else None
        self._features_df: Optional[pd.DataFrame] = (
            features.copy() if features is not None else None
        )
        self._normalization_df: Optional[pd.DataFrame] = (
            normalization_factors.copy() if normalization_factors is not None else None
        )
        self._sample_metadata_df: Optional[pd.DataFrame] = (
            sample_metadata.copy() if sample_metadata is not None else None
        )
        self._barcodes_df: Optional[pd.DataFrame] = (
            barcodes.copy() if barcodes is not None else None
        )
        self._matrix_entries_df: Optional[pd.DataFrame] = (
            matrix_entries.copy() if matrix_entries is not None else None
        )

    def _read_gz_tsv(self, member: str) -> pd.DataFrame:
        if self.archive_path is None:
            return pd.DataFrame()

        if not self.archive_path.exists():
            raise FileNotFoundError(f"Archive not found: {self.archive_path}")
        with zipfile.ZipFile(self.archive_path) as zf:
            if member not in zf.namelist():
                return pd.DataFrame()
            with zf.open(member) as raw:
                with gzip.GzipFile(fileobj=raw, mode="rb") as gz:
                    return pd.read_csv(gz, sep="\t")

    @property
    def cells(self) -> pd.DataFrame:
        """Rows of the matrix: row_index, sample_id, cell_id."""
        if self._cells_df is None:
            self._cells_df = self._read_gz_tsv("cells.tsv.gz")
        return self._cells_df.copy()

    @property
    def features(self) -> pd.DataFrame:
        """Columns of the matrix: feature_index, job_id, feature, label, and source."""
        if self._features_df is None:
            self._features_df = self._read_gz_tsv("features.tsv.gz")
        return self._features_df.copy()

    @property
    def normalization_factors(self) -> pd.DataFrame:
        """Per-cell size factors aligned by row_index, when available."""
        if self._normalization_df is None:
            self._normalization_df = self._read_gz_tsv("normalization_factors.tsv.gz")
        return self._normalization_df.copy()

    @property
    def sample_metadata(self) -> pd.DataFrame:
        """Sample metadata table keyed by sample_id, when available."""
        if self._sample_metadata_df is None:
            self._sample_metadata_df = self._read_gz_tsv("sample_metadata.tsv.gz")
        return self._sample_metadata_df.copy()

    @property
    def barcodes(self) -> pd.DataFrame:
        """Optional barcode table aligned by row_index."""
        if self._barcodes_df is None:
            self._barcodes_df = self._read_gz_tsv("barcodes.tsv.gz")
        return self._barcodes_df.copy()

    @property
    def matrix_entries(self) -> pd.DataFrame:
        """
        Sparse matrix entries as row_index, feature_index, value.

        Values are raw per-cell expression or k-mer hit counts. Missing
        row/feature pairs are zero.
        """
        if self._matrix_entries_df is not None:
            return self._matrix_entries_df.copy()

        if self.archive_path is None:
            self._matrix_entries_df = pd.DataFrame(columns=["row_index", "feature_index", "value"])
            return self._matrix_entries_df.copy()

        if not self.archive_path.exists():
            raise FileNotFoundError(f"Archive not found: {self.archive_path}")

        with zipfile.ZipFile(self.archive_path) as zf:
            if "matrix.mtx.gz" not in zf.namelist():
                self._matrix_entries_df = pd.DataFrame(
                    columns=["row_index", "feature_index", "value"]
                )
                return self._matrix_entries_df.copy()

            with zf.open("matrix.mtx.gz") as raw:
                with gzip.GzipFile(fileobj=raw, mode="rb") as gz:
                    text = io.TextIOWrapper(gz, encoding="utf-8")
                    for line in text:
                        if not line.startswith("%"):
                            break
                    try:
                        entries = pd.read_csv(
                            text,
                            sep=r"\s+",
                            names=["row_index", "feature_index", "value"],
                            engine="python",
                        )
                    except pd.errors.EmptyDataError:
                        entries = pd.DataFrame(columns=["row_index", "feature_index", "value"])

        if entries.empty:
            entries = pd.DataFrame(columns=["row_index", "feature_index", "value"])
        else:
            entries["row_index"] = entries["row_index"].astype("int64")
            entries["feature_index"] = entries["feature_index"].astype("int64")
            entries["value"] = entries["value"].astype("float32")

        self._matrix_entries_df = entries
        return self._matrix_entries_df.copy()

    def get_cell_ids(self, sample_ids: Optional[Union[int, List[int]]] = None) -> pd.DataFrame:
        """
        Return sample_id/cell_id pairs from the matrix rows.

        Args:
            sample_ids: Optional encoded sample ID or list of sample IDs.
        """
        cells = self.cells
        if sample_ids is None or cells.empty:
            return cells
        if isinstance(sample_ids, (int, np.integer)):
            sample_set = {int(sample_ids)}
        else:
            sample_set = {int(s) for s in sample_ids}
        return cells[cells["sample_id"].isin(sample_set)].copy()

    def positive_cells(
        self,
        feature: Optional[Union[str, int]] = None,
        sample_ids: Optional[Union[int, List[int]]] = None,
    ) -> pd.DataFrame:
        """
        Return cells with non-zero expression in any retrieved feature or one feature.

        Args:
            feature: Feature label/name or feature_index. If omitted, returns
                all cells that are present in the retrieved matrix rows.
            sample_ids: Optional encoded sample ID or list of sample IDs.
        """
        cells = self.get_cell_ids(sample_ids)
        if feature is None or cells.empty:
            return cells

        features = self.features
        if isinstance(feature, (int, np.integer)):
            feature_indices = {int(feature)}
        else:
            feature_text = str(feature)
            mask = features.get("feature", pd.Series(dtype=object)).astype(str).eq(
                feature_text
            ) | features.get("label", pd.Series(dtype=object)).astype(str).eq(feature_text)
            feature_indices = set(features.loc[mask, "feature_index"].astype(int).tolist())
        if not feature_indices:
            raise ValueError(f"Feature not found in result: {feature}")

        entries = self.matrix_entries
        row_ids = set(
            entries.loc[entries["feature_index"].isin(feature_indices), "row_index"]
            .astype(int)
            .tolist()
        )
        return cells[cells["row_index"].isin(row_ids)].copy()

    def to_dataframe(
        self, normalized: bool = False, include_sample_metadata: bool = False
    ) -> pd.DataFrame:
        """
        Convert the sparse matrix to a long DataFrame.

        Args:
            normalized: Add normalized_value = value / size_factor when
                normalization factors are available.
            include_sample_metadata: Merge sample metadata by sample_id.
        """
        entries = self.matrix_entries
        cells = self.cells
        features = self.features

        if entries.empty:
            columns = [
                "row_index",
                "sample_id",
                "cell_id",
                "feature_index",
                "feature",
                "label",
                "value",
            ]
            return pd.DataFrame(columns=columns)

        df = entries.merge(cells, on="row_index", how="left")
        df = df.merge(features, on="feature_index", how="left")

        if normalized:
            norm = self.normalization_factors
            if not norm.empty and "size_factor" in norm.columns:
                norm = norm[["row_index", "total_counts", "size_factor"]].copy()
                df = df.merge(norm, on="row_index", how="left")
                sf = pd.to_numeric(df["size_factor"], errors="coerce")
                df["normalized_value"] = df["value"] / sf.replace(0, np.nan)

        if include_sample_metadata:
            meta = self.sample_metadata
            if not meta.empty and "sample_id" in meta.columns:
                df = df.merge(meta, on="sample_id", how="left", suffixes=("", "_sample"))

        return df

    def for_sample(
        self, sample_id: int, normalized: bool = False, include_sample_metadata: bool = False
    ) -> pd.DataFrame:
        """Return long matrix entries for one encoded sample ID."""
        cells = self.get_cell_ids(int(sample_id))
        if cells.empty:
            return pd.DataFrame()
        row_ids = set(cells["row_index"].astype(int).tolist())
        entries = self.matrix_entries
        subset = entries[entries["row_index"].isin(row_ids)]
        if subset.empty:
            return pd.DataFrame()

        original_entries = self._matrix_entries_df
        try:
            self._matrix_entries_df = subset
            return self.to_dataframe(
                normalized=normalized,
                include_sample_metadata=include_sample_metadata,
            )
        finally:
            self._matrix_entries_df = original_entries

    def to_single_cell_result(
        self,
        feature: Optional[Union[str, int]] = None,
        sample_ids: Optional[Union[int, List[int]]] = None,
        normalized: bool = False,
    ) -> "SingleCellResult":
        """
        Convert one retrieved feature to the legacy SingleCellResult shape.

        This is useful for existing downstream code that expects columns
        cell_id, expression, and sample_id.
        """
        features = self.features
        if features.empty:
            return SingleCellResult({"status": "completed", "results": {}}, self.client)

        if feature is None:
            if len(features) != 1:
                raise ValueError("feature is required when the result has multiple features")
            feature_index = int(features.iloc[0]["feature_index"])
            feature_label = str(features.iloc[0].get("label") or features.iloc[0].get("feature"))
        elif isinstance(feature, (int, np.integer)):
            feature_index = int(feature)
            row = features[features["feature_index"] == feature_index]
            feature_label = (
                str(row.iloc[0].get("label") or row.iloc[0].get("feature"))
                if not row.empty
                else str(feature)
            )
        else:
            feature_text = str(feature)
            mask = features.get("feature", pd.Series(dtype=object)).astype(str).eq(
                feature_text
            ) | features.get("label", pd.Series(dtype=object)).astype(str).eq(feature_text)
            rows = features.loc[mask]
            if rows.empty:
                raise ValueError(f"Feature not found in result: {feature}")
            feature_index = int(rows.iloc[0]["feature_index"])
            feature_label = str(rows.iloc[0].get("label") or rows.iloc[0].get("feature"))

        df = self.to_dataframe(normalized=normalized)
        df = df[df["feature_index"] == feature_index]
        if sample_ids is not None:
            if isinstance(sample_ids, (int, np.integer)):
                sample_set = {int(sample_ids)}
            else:
                sample_set = {int(s) for s in sample_ids}
            df = df[df["sample_id"].isin(sample_set)]

        expr_col = (
            "normalized_value" if normalized and "normalized_value" in df.columns else "value"
        )
        result_data = {
            "status": "completed",
            "results": {
                feature_label: {
                    "cell": df["cell_id"].astype(int).tolist(),
                    "sample": df["sample_id"].astype(int).tolist(),
                    "expression": df[expr_col].astype(float).tolist(),
                    "ncells": int(len(df)),
                }
            },
        }
        return SingleCellResult(result_data, self.client)

    def project(
        self,
        dataset_id: str,
        sample_ids: Optional[Union[int, List[int]]] = None,
        feature: Optional[Union[str, int]] = None,
        **kwargs,
    ) -> "CoexpressionResult":
        """
        Project retrieved positive cells onto a coexpression index.

        Args:
            dataset_id: Coexpression index or dataset identifier.
            sample_ids: Optional encoded sample ID or IDs to restrict cells.
            feature: Optional feature to restrict to cells positive for that
                feature. If omitted, uses all retrieved positive cells.
            **kwargs: Additional coexpression parameters, such as top_n_genes.
        """
        if self.client is None:
            raise MalvaAPIError("A MalvaClient is required for projection")
        cells = self.positive_cells(feature=feature, sample_ids=sample_ids)
        return self.client.project_cells(
            cells["cell_id"].astype(int).tolist(),
            cells["sample_id"].astype(int).tolist(),
            dataset_id=dataset_id,
            **kwargs,
        )

    def __repr__(self) -> str:
        n_cells = self.export_record.get("cell_count")
        n_features = self.export_record.get("feature_count")
        if n_cells is None:
            try:
                n_cells = len(self.cells)
            except Exception:
                n_cells = "unknown"
        if n_features is None:
            try:
                n_features = len(self.features)
            except Exception:
                n_features = "unknown"
        if self.archive_path is not None:
            location = f"archive_path='{self.archive_path}'"
        else:
            location = f"job_id='{self.job_id}', source='{self.source}'"
        return f"CellExpressionMatrixResult(cells={n_cells}, features={n_features}, {location})"


class SingleCellResult:
    """
    Represents search results at the single cell level (not aggregated by cell type)
    """

    def __init__(self, results_data: Dict[str, Any], client: Optional["MalvaClient"] = None):
        """
        Initialize SingleCellResult

        Args:
            results_data: Raw results from the API
            client: MalvaClient instance for metadata enrichment
        """
        self.raw_data = results_data
        self.client = client
        self._processed_data = None  # <-- This starts as None

        # Extract basic info
        self.job_id = results_data.get("job_id")
        self.status = results_data.get("status", "unknown")

        # Process results if available and completed
        if self.status == "completed" and "results" in results_data:
            self._process_results()

    def _process_results(self):
        """Process raw results into structured data"""
        # Check if we have a nested results structure
        if "results" in self.raw_data and "results" in self.raw_data["results"]:
            # We have nested results - this is the actual data
            results = self.raw_data["results"]["results"]
            print("DEBUG: Found nested results structure")
        elif "results" in self.raw_data:
            # Try the direct results first
            results = self.raw_data.get("results", {})
            print("DEBUG: Using direct results structure")
        else:
            results = {}
            print("DEBUG: No results found")

        # Now look for seq_1 or similar keys
        result_keys = [k for k in results.keys() if k.startswith("seq") and not k.startswith("_")]

        if not result_keys:
            # Try to find any dict with 'cell' key
            for key, value in results.items():
                if isinstance(value, dict) and "cell" in value:
                    result_keys = [key]
                    break

        if not result_keys:
            print(f"DEBUG: No valid result keys found in: {list(results.keys())}")
            self._processed_data = {
                "cells": [],
                "expression": [],
                "samples": [],
                "query_gene": None,
                "metadata": {"error": "No sequence data found"},
            }
            return

        first_key = result_keys[0]
        result_data = results[first_key]

        print(f"DEBUG: Processing key '{first_key}' with type {type(result_data)}")

        if not isinstance(result_data, dict):
            print(f"DEBUG: Result data is not a dict: {type(result_data)}")
            self._processed_data = {
                "cells": [],
                "expression": [],
                "samples": [],
                "query_gene": None,
                "metadata": {"error": f"Invalid result data type: {type(result_data)}"},
            }
            return

        # Extract the arrays
        cells = result_data.get("cell", [])
        expressions = result_data.get("expression", [])
        samples = result_data.get("sample", [])

        print(
            f"DEBUG: Found {len(cells)} cells, {len(expressions)} expressions, {len(samples)} samples"
        )

        # Store processed data
        self._processed_data = {
            "cells": cells,
            "expression": expressions,
            "samples": samples,
            "query_gene": result_data.get("sequence", first_key),
            "metadata": {
                "total_cells": result_data.get("ncells", len(cells)),
                "unique_samples": len(set(samples)) if samples else 0,
                "sequence_length": result_data.get("sequence_length"),
                "query_info": self.raw_data.get("query", {}),
                "searches_remaining": self.raw_data.get("searches_remaining"),
            },
        }

        print(f"✓ Processed {len(cells)} cells from {len(set(samples))} samples")

    @property
    def is_completed(self) -> bool:
        """Check if the search is completed"""
        return self.status == "completed"

    @property
    def is_pending(self) -> bool:
        """Check if the search is still pending"""
        return self.status == "pending"

    @property
    def has_results(self) -> bool:
        """Check if results are available"""
        return self._processed_data is not None and len(self._processed_data["cells"]) > 0

    @property
    def cell_count(self) -> int:
        """Get total number of cells in results"""
        if not self._processed_data:
            return 0
        return len(self._processed_data["cells"])

    @property
    def sample_count(self) -> int:
        """Get number of unique samples in results"""
        if not self._processed_data:
            return 0
        return len(set(self._processed_data["samples"]))

    @property
    def query_gene(self) -> Optional[str]:
        """Get the queried gene symbol or sequence"""
        if not self._processed_data:
            return None
        return self._processed_data.get("query_gene")

    def get_cell_ids(self) -> List[int]:
        """Get list of all cell IDs"""
        if not self.has_results:
            return []
        return self._processed_data["cells"]

    def get_expression_values(self) -> List[float]:
        """Get list of all expression values"""
        if not self.has_results:
            return []
        return self._processed_data["expression"]

    def get_sample_ids(self) -> List[int]:
        """Get list of all sample IDs"""
        if not self.has_results:
            return []
        return self._processed_data["samples"]

    def to_dataframe(self) -> pd.DataFrame:
        """
        Convert results to a pandas DataFrame

        Returns:
            DataFrame with columns: cell_id, expression, sample_id
        """
        if not self.has_results:
            return pd.DataFrame(columns=["cell_id", "expression", "sample_id"])

        return pd.DataFrame(
            {
                "cell_id": self._processed_data["cells"],
                "expression": self._processed_data["expression"],
                "sample_id": self._processed_data["samples"],
            }
        )

    def filter_by_expression(
        self, min_expression: float = 0, max_expression: float = float("inf")
    ) -> "SingleCellResult":
        """
        Filter results by expression thresholds

        Args:
            min_expression: Minimum expression value
            max_expression: Maximum expression value

        Returns:
            New SingleCellResult with filtered data
        """
        if not self.has_results:
            return self

        df = self.to_dataframe()
        filtered_df = df[
            (df["expression"] >= min_expression) & (df["expression"] <= max_expression)
        ]

        # Create new result object with filtered data
        filtered_data = {
            "status": "completed",
            "results": {
                "seq_1": {
                    "cell": filtered_df["cell_id"].tolist(),
                    "expression": filtered_df["expression"].tolist(),
                    "sample": filtered_df["sample_id"].tolist(),
                    "ncells": len(filtered_df),
                }
            },
        }

        return SingleCellResult(filtered_data, self.client)

    def filter_by_samples(self, sample_ids: List[int]) -> "SingleCellResult":
        """
        Filter results to specific samples

        Args:
            sample_ids: List of sample IDs to keep

        Returns:
            New SingleCellResult with filtered data
        """
        if not self.has_results:
            return self

        df = self.to_dataframe()
        filtered_df = df[df["sample_id"].isin(sample_ids)]

        # Create new result object with filtered data
        filtered_data = {
            "status": "completed",
            "results": {
                "seq_1": {
                    "cell": filtered_df["cell_id"].tolist(),
                    "expression": filtered_df["expression"].tolist(),
                    "sample": filtered_df["sample_id"].tolist(),
                    "ncells": len(filtered_df),
                }
            },
        }

        return SingleCellResult(filtered_data, self.client)

    def get_top_expressing_cells(self, n: int = 100) -> "SingleCellResult":
        """
        Get top N expressing cells

        Args:
            n: Number of top cells to return

        Returns:
            New SingleCellResult with top expressing cells
        """
        if not self.has_results:
            return self

        df = self.to_dataframe()
        top_df = df.nlargest(n, "expression")

        # Create new result object with top cells
        filtered_data = {
            "status": "completed",
            "results": {
                "seq_1": {
                    "cell": top_df["cell_id"].tolist(),
                    "expression": top_df["expression"].tolist(),
                    "sample": top_df["sample_id"].tolist(),
                    "ncells": len(top_df),
                }
            },
        }

        return SingleCellResult(filtered_data, self.client)

    def aggregate_by_sample(self) -> pd.DataFrame:
        """
        Aggregate expression data by sample

        Returns:
            DataFrame with sample-level statistics
        """
        if not self.has_results:
            return pd.DataFrame(
                columns=["sample_id", "mean_expression", "cell_count", "max_expression"]
            )

        df = self.to_dataframe()

        aggregated = (
            df.groupby("sample_id")
            .agg({"expression": ["mean", "max", "std", "count"], "cell_id": "count"})
            .round(4)
        )

        # Flatten column names
        aggregated.columns = [
            "mean_expression",
            "max_expression",
            "std_expression",
            "expression_count",
            "cell_count",
        ]
        aggregated = aggregated.reset_index()

        return aggregated

    def get_expression_stats(self) -> Dict[str, float]:
        """
        Get basic statistics about expression values

        Returns:
            Dictionary with expression statistics
        """
        if not self.has_results:
            return {}

        expression_values = np.array(self._processed_data["expression"])

        return {
            "mean": float(np.mean(expression_values)),
            "median": float(np.median(expression_values)),
            "std": float(np.std(expression_values)),
            "min": float(np.min(expression_values)),
            "max": float(np.max(expression_values)),
            "q25": float(np.percentile(expression_values, 25)),
            "q75": float(np.percentile(expression_values, 75)),
            "non_zero_cells": int(np.sum(expression_values > 0)),
            "total_cells": len(expression_values),
        }

    def enrich_with_metadata(self, sample_metadata: bool = True) -> pd.DataFrame:
        """
        Enrich results with metadata from the client

        Args:
            sample_metadata: Whether to include sample metadata

        Returns:
            DataFrame with enriched metadata
        """
        if not self.has_results or not self.client:
            return self.to_dataframe()

        df = self.to_dataframe()

        try:
            if sample_metadata:
                # Get unique sample IDs
                unique_samples = list(set(df["sample_id"].tolist()))

                # Get sample metadata
                sample_meta = self.client.get_sample_metadata(unique_samples)

                # Create sample metadata DataFrame
                meta_records = []
                for sample_id, metadata in sample_meta.items():
                    record = {"sample_id": int(sample_id)}
                    record.update(metadata)
                    meta_records.append(record)

                if meta_records:
                    sample_df = pd.DataFrame(meta_records)
                    # Merge with results
                    df = df.merge(sample_df, on="sample_id", how="left")
                    print(f"✓ Enriched with metadata for {len(sample_df)} samples")

        except Exception as e:
            print(f"Warning: Could not enrich with metadata: {e}")

        return df

    def save_to_csv(self, filename: str, include_metadata: bool = True):
        """
        Save results to CSV file

        Args:
            filename: Output filename
            include_metadata: Whether to include metadata enrichment
        """
        if include_metadata and self.client:
            df = self.enrich_with_metadata()
        else:
            df = self.to_dataframe()

        df.to_csv(filename, index=False)
        print(f"✓ Results saved to {filename} ({len(df)} cells)")

    def __repr__(self) -> str:
        if not self.has_results:
            if self.status == "pending":
                return f"SingleCellResult(status='pending', job_id='{self.job_id}')"
            return "SingleCellResult(status='no results', cells=0)"

        return (
            f"SingleCellResult(sequence_length={self._processed_data['metadata'].get('sequence_length', 'N/A')}, "
            f"cells={self.cell_count:,}, samples={self.sample_count})"
        )

    def __len__(self) -> int:
        return self.cell_count


class CoverageResult:
    """
    Represents genomic coverage data from the Malva genome browser.

    Coverage data is organized as a matrix with genomic positions as rows
    and cell types as columns. Each cell contains a coverage value.
    """

    def __init__(self, raw_data: Dict[str, Any], client: Optional["MalvaClient"] = None):
        """
        Initialize CoverageResult

        Args:
            raw_data: Raw coverage data from the API
            client: MalvaClient instance for follow-up requests
        """
        self.raw_data = raw_data
        self.client = client

        self.job_id = raw_data.get("job_id", "")
        self.region = raw_data.get("region", "")
        self.positions = raw_data.get("positions", [])
        self.cell_types = raw_data.get("cell_types", [])
        self.coverage_matrix = raw_data.get("coverage_matrix", [])
        self.sample_celltype_coverage = raw_data.get("sample_celltype_coverage", {})
        self.total_windows = raw_data.get("total_windows", len(self.positions))

    def to_long_dataframe(self) -> pd.DataFrame:
        """Return compact coverage rows by position, sample, and cell type.

        The server does not return single-cell coverage here. Rows are aggregate
        sample x cell-type values for each genomic position/probe, with raw
        signal, positive-cell count, and mean signal per positive cell.
        """
        agg = self.sample_celltype_coverage or {}
        rows = agg.get("data") or []
        if not rows:
            return pd.DataFrame(
                columns=[
                    "position",
                    "position_idx",
                    "sample_id",
                    "sample_idx",
                    "cell_type",
                    "cell_type_idx",
                    "raw_signal",
                    "cell_count",
                    "mean_signal",
                ]
            )
        positions = agg.get("positions") or self.positions or []
        samples = agg.get("samples") or []
        cell_types = agg.get("cell_types") or self.cell_types or []
        records = []
        for row in rows:
            if len(row) < 6:
                continue
            pi, si, ci = int(row[0]), int(row[1]), int(row[2])
            records.append(
                {
                    "position": positions[pi] if pi < len(positions) else pi,
                    "position_idx": pi,
                    "sample_id": samples[si] if si < len(samples) else si,
                    "sample_idx": si,
                    "cell_type": cell_types[ci] if ci < len(cell_types) else ci,
                    "cell_type_idx": ci,
                    "raw_signal": float(row[3]),
                    "cell_count": int(row[4]),
                    "mean_signal": float(row[5]),
                }
            )
        return pd.DataFrame.from_records(records)

    def to_dataframe(self) -> pd.DataFrame:
        """
        Convert coverage data to a pandas DataFrame.

        Returns:
            DataFrame with positions as index and cell types as columns
        """
        if not self.coverage_matrix or not self.cell_types:
            return pd.DataFrame()

        # Server returns coverage_matrix as (cell_types x positions);
        # transpose to (positions x cell_types) for the DataFrame
        matrix = np.array(self.coverage_matrix)
        if matrix.ndim == 2 and matrix.shape[1] != len(self.cell_types):
            matrix = matrix.T

        df = pd.DataFrame(matrix, columns=self.cell_types)

        if self.positions:
            df.index = self.positions
            df.index.name = "position"

        return df

    def get_filter_options(self) -> Dict[str, Any]:
        """
        Get available filter options for this coverage result.

        Returns:
            Dictionary with filter options
        """
        if not self.client or not self.job_id:
            return {}
        return self.client.get_coverage_filter_options(self.job_id)

    def download_wig(self, output_path: str, **filters) -> str:
        """
        Download coverage data as a WIG file.

        Args:
            output_path: Path to save the WIG file
            **filters: Optional metadata filters

        Returns:
            Path to the saved file
        """
        if not self.client or not self.job_id:
            raise MalvaAPIError("Client and job_id required to download WIG files")
        return self.client.download_coverage_wig(self.job_id, output_path, **filters)

    def plot(self, cell_types: Optional[List[str]] = None, **kwargs):
        """
        Plot coverage across the genomic region.

        Args:
            cell_types: Specific cell types to plot (default: all)
            **kwargs: Additional arguments passed to matplotlib
        """
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            raise ImportError(
                "matplotlib required for plotting. Install with: pip install matplotlib"
            )

        df = self.to_dataframe()
        if df.empty:
            print("No coverage data to plot")
            return

        if cell_types:
            available = [ct for ct in cell_types if ct in df.columns]
            if not available:
                raise ValueError(f"None of {cell_types} found. Available: {list(df.columns)}")
            df = df[available]

        fig, ax = plt.subplots(figsize=kwargs.get("figsize", (14, 6)))
        for col in df.columns:
            ax.plot(range(len(df)), df[col].values, label=col, alpha=0.8)

        ax.set_xlabel("Genomic Position")
        ax.set_ylabel("Coverage")
        ax.set_title(f"Coverage: {self.region}" if self.region else "Genomic Coverage")
        ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left", fontsize="small")
        plt.tight_layout()
        return fig

    def __repr__(self) -> str:
        n_positions = len(self.positions)
        n_cell_types = len(self.cell_types)
        return (
            f"CoverageResult(region='{self.region}', "
            f"positions={n_positions}, cell_types={n_cell_types}, "
            f"job_id='{self.job_id}')"
        )

    def __len__(self) -> int:
        return len(self.positions)


class UMAPCoordinates:
    """
    Lightweight container for UMAP coordinates from the coexpression API.

    Wraps the compact parallel-array format returned by
    ``GET /api/coexpression/umap/<dataset_id>`` and provides conversion to
    a pandas DataFrame and a simple scatter-plot method.
    """

    def __init__(self, raw_data: Dict[str, Any], client: Optional["MalvaClient"] = None):
        """
        Initialize UMAPCoordinates.

        Args:
            raw_data: Raw response from the UMAP endpoint
            client: MalvaClient instance for follow-up requests
        """
        self.raw_data = raw_data
        self.client = client

        self.x = raw_data.get("x", [])
        self.y = raw_data.get("y", [])
        self.metacell_ids = raw_data.get("metacell_id", [])
        self.n_cells = raw_data.get("n_cells", [])
        self.samples = raw_data.get("sample", [])
        self.clusters = raw_data.get("cluster", [])

    def to_dataframe(self) -> pd.DataFrame:
        """
        Convert to a pandas DataFrame.

        Returns:
            DataFrame with columns: x, y, metacell_id, n_cells, sample, cluster
        """
        data: Dict[str, Any] = {"x": self.x, "y": self.y}

        if self.metacell_ids:
            data["metacell_id"] = self.metacell_ids
        if self.n_cells:
            data["n_cells"] = self.n_cells
        if self.samples:
            data["sample"] = self.samples
        if self.clusters:
            data["cluster"] = self.clusters

        return pd.DataFrame(data)

    def plot(
        self,
        color_by: str = "cluster",
        point_size: Optional[float] = None,
        cmap: str = "tab20",
        figsize: Tuple[int, int] = (10, 8),
    ):
        """
        Scatter plot of UMAP coordinates.

        Args:
            color_by: Column to color points by (default ``'cluster'``)
            point_size: Marker size (auto-scaled if ``None``)
            cmap: Matplotlib colormap name
            figsize: Figure size as ``(width, height)``

        Returns:
            matplotlib Figure
        """
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            raise ImportError(
                "matplotlib required for plotting. Install with: pip install matplotlib"
            )

        df = self.to_dataframe()
        if df.empty:
            print("No UMAP data to plot")
            return

        fig, ax = plt.subplots(figsize=figsize)

        if point_size is None:
            point_size = max(1, 200 / (len(df) ** 0.5))

        if color_by in df.columns:
            col = df[color_by]
            if col.dtype == "object" or hasattr(col, "cat"):
                categories = col.unique()
                color_map = {cat: i for i, cat in enumerate(categories)}
                colors = col.map(color_map)
                scatter = ax.scatter(df["x"], df["y"], c=colors, s=point_size, cmap=cmap, alpha=0.7)
                handles = [
                    plt.Line2D(
                        [0],
                        [0],
                        marker="o",
                        color="w",
                        markerfacecolor=plt.get_cmap(cmap)(
                            color_map[cat] / max(len(categories) - 1, 1)
                        ),
                        markersize=8,
                        label=str(cat),
                    )
                    for cat in categories
                ]
                ax.legend(
                    handles=handles, bbox_to_anchor=(1.05, 1), loc="upper left", fontsize="small"
                )
            else:
                scatter = ax.scatter(df["x"], df["y"], c=col, s=point_size, cmap=cmap, alpha=0.7)
                plt.colorbar(scatter, ax=ax, label=color_by)
        else:
            ax.scatter(df["x"], df["y"], s=point_size, alpha=0.7)

        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_title(f"UMAP ({color_by})")
        plt.tight_layout()
        return fig

    def __repr__(self) -> str:
        return f"UMAPCoordinates(n_points={len(self.x)}, clusters={len(set(self.clusters)) if self.clusters else 'N/A'})"

    def __len__(self) -> int:
        return len(self.x)


class CoexpressionResult:
    """
    Full coexpression analysis result from the Malva coexpression API.

    Wraps the response from ``POST /api/coexpression/query-by-job`` and
    provides DataFrame conversions, top-gene retrieval, and plotting
    helpers for correlated genes, GO enrichment, and UMAP scores.
    """

    def __init__(self, raw_data: Dict[str, Any], client: Optional["MalvaClient"] = None):
        """
        Initialize CoexpressionResult.

        Args:
            raw_data: Raw response from the coexpression endpoint
            client: MalvaClient instance for follow-up requests
        """
        self.raw_data = raw_data
        self.client = client

        self.dataset_id = raw_data.get("dataset_id", "")
        self.correlated_genes = raw_data.get("correlated_genes") or []
        self.umap_scores = raw_data.get("umap_scores") or {}
        self.go_enrichment = raw_data.get("go_enrichment") or []
        self.cell_type_enrichment = raw_data.get("cell_type_enrichment") or []
        self.tissue_breakdown = raw_data.get("tissue_breakdown") or []
        self.n_query_cells = raw_data.get("n_query_cells", 0)
        self.n_mapped_metacells = raw_data.get("n_mapped_metacells", 0)

    # -- DataFrame conversions ------------------------------------------------

    def genes_to_dataframe(self) -> pd.DataFrame:
        """
        Convert correlated genes to a DataFrame.

        Returns:
            DataFrame with columns: gene, correlation, p_value (plus any
            extra fields returned by the server)
        """
        if not self.correlated_genes:
            return pd.DataFrame(columns=["gene", "correlation", "p_value"])
        return pd.DataFrame(self.correlated_genes)

    def scores_to_dataframe(self) -> pd.DataFrame:
        """
        Convert UMAP scores to a DataFrame.

        Returns:
            DataFrame with metacell-level score data
        """
        scores = self.umap_scores
        if not scores:
            return pd.DataFrame()

        # Handle parallel-array (compact) format
        if isinstance(scores, dict) and "metacell_ids" in scores:
            data: Dict[str, Any] = {}
            for key, values in scores.items():
                if isinstance(values, list):
                    data[key] = values
            return pd.DataFrame(data)

        # Handle list-of-dicts format
        if isinstance(scores, list):
            return pd.DataFrame(scores)

        return pd.DataFrame()

    def umap_to_dataframe(self) -> pd.DataFrame:
        """
        Convert UMAP score data to a DataFrame with x/y coordinates.

        Falls back to :meth:`scores_to_dataframe` when coordinates are
        embedded in the scores payload.

        Returns:
            DataFrame with UMAP coordinates and scores
        """
        return self.scores_to_dataframe()

    def go_to_dataframe(self) -> pd.DataFrame:
        """
        Convert GO enrichment results to a DataFrame.

        Returns:
            DataFrame with columns such as go_id, name, fdr, etc.
        """
        if not self.go_enrichment:
            return pd.DataFrame(columns=["go_id", "name", "fdr"])
        return pd.DataFrame(self.go_enrichment)

    def cell_type_enrichment_to_dataframe(self) -> pd.DataFrame:
        """
        Convert cell-type enrichment to a DataFrame.

        Returns:
            DataFrame with cell-type enrichment data
        """
        if not self.cell_type_enrichment:
            return pd.DataFrame()
        return pd.DataFrame(self.cell_type_enrichment)

    def tissue_breakdown_to_dataframe(self) -> pd.DataFrame:
        """
        Convert tissue breakdown to a DataFrame.

        Returns:
            DataFrame with tissue breakdown data
        """
        if not self.tissue_breakdown:
            return pd.DataFrame()
        return pd.DataFrame(self.tissue_breakdown)

    # -- Convenience ----------------------------------------------------------

    def get_top_genes(self, n: int = 20, min_correlation: float = 0.0) -> List[str]:
        """
        Get the top *n* correlated gene names.

        Args:
            n: Number of genes to return
            min_correlation: Minimum correlation to include

        Returns:
            List of gene names
        """
        df = self.genes_to_dataframe()
        if df.empty:
            return []

        if "correlation" in df.columns:
            df = df[df["correlation"] >= min_correlation]
            df = df.sort_values("correlation", ascending=False)

        gene_col = "gene" if "gene" in df.columns else df.columns[0]
        return df[gene_col].head(n).tolist()

    # -- Plotting -------------------------------------------------------------

    def plot_umap(
        self,
        color_by: str = "positive_fraction",
        point_size: Optional[float] = None,
        cmap: str = "viridis",
        figsize: Tuple[int, int] = (10, 8),
    ):
        """
        Scatter plot of UMAP coordinates coloured by a score column.

        Args:
            color_by: Column in the scores data to use for colouring
            point_size: Marker size (auto-scaled if ``None``)
            cmap: Matplotlib colormap name
            figsize: Figure size as ``(width, height)``

        Returns:
            matplotlib Figure
        """
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            raise ImportError(
                "matplotlib required for plotting. Install with: pip install matplotlib"
            )

        df = self.scores_to_dataframe()
        if df.empty:
            print("No UMAP score data to plot")
            return

        fig, ax = plt.subplots(figsize=figsize)

        if point_size is None:
            point_size = max(1, 200 / (len(df) ** 0.5))

        x_col = "umap_x" if "umap_x" in df.columns else df.columns[0]
        y_col = "umap_y" if "umap_y" in df.columns else df.columns[1]

        if color_by in df.columns:
            # resort if the data is numeric, to plot properly
            if pd.api.types.is_any_real_numeric_dtype(df[color_by]):
                df = df.sort_values(by=color_by, ascending=True)
            scatter = ax.scatter(
                df[x_col], df[y_col], c=df[color_by], s=point_size, cmap=cmap, alpha=0.7
            )
            plt.colorbar(scatter, ax=ax, label=color_by)
        else:
            ax.scatter(df[x_col], df[y_col], s=point_size, alpha=0.7)

        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_title(f"Coexpression UMAP ({color_by})")
        plt.tight_layout()
        return fig

    def plot_top_genes(self, n: int = 20, figsize: Tuple[int, int] = (8, 6)):
        """
        Horizontal bar chart of the top correlated genes.

        Args:
            n: Number of genes to show
            figsize: Figure size as ``(width, height)``

        Returns:
            matplotlib Figure
        """
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            raise ImportError(
                "matplotlib required for plotting. Install with: pip install matplotlib"
            )

        df = self.genes_to_dataframe()
        if df.empty:
            print("No correlated gene data to plot")
            return

        if "correlation" in df.columns:
            df = df.sort_values("correlation", ascending=False).head(n)
        else:
            df = df.head(n)

        gene_col = "gene" if "gene" in df.columns else df.columns[0]
        corr_col = "correlation" if "correlation" in df.columns else df.columns[1]

        fig, ax = plt.subplots(figsize=figsize)
        y_pos = range(len(df))
        ax.barh(y_pos, df[corr_col].values, color="steelblue")
        ax.set_yticks(y_pos)
        ax.set_yticklabels(df[gene_col].values)
        ax.invert_yaxis()
        ax.set_xlabel("Correlation")
        ax.set_title(f"Top {len(df)} Correlated Genes")
        plt.tight_layout()
        return fig

    def plot_go_enrichment(self, n: int = 15, figsize: Tuple[int, int] = (8, 6)):
        """
        Bar chart of GO enrichment results (−log10 FDR).

        Args:
            n: Number of GO terms to show
            figsize: Figure size as ``(width, height)``

        Returns:
            matplotlib Figure
        """
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            raise ImportError(
                "matplotlib required for plotting. Install with: pip install matplotlib"
            )

        df = self.go_to_dataframe()
        if df.empty:
            print("No GO enrichment data to plot")
            return

        fdr_col = "fdr" if "fdr" in df.columns else "p_value" if "p_value" in df.columns else None
        name_col = "name" if "name" in df.columns else df.columns[0]

        if fdr_col is None:
            print("No FDR or p-value column found in GO enrichment data")
            return

        df = df.sort_values(fdr_col, ascending=True).head(n)
        df["neg_log10_fdr"] = -np.log10(df[fdr_col].clip(lower=1e-300))

        fig, ax = plt.subplots(figsize=figsize)
        y_pos = range(len(df))
        ax.barh(y_pos, df["neg_log10_fdr"].values, color="darkorange")
        ax.set_yticks(y_pos)
        ax.set_yticklabels(df[name_col].values)
        ax.invert_yaxis()
        ax.set_xlabel("-log10(FDR)")
        ax.set_title(f"Top {len(df)} GO Enrichment Terms")
        plt.tight_layout()
        return fig

    def __repr__(self) -> str:
        parts = [f"CoexpressionResult(dataset='{self.dataset_id}'"]
        parts.append(f"genes={len(self.correlated_genes)}")
        parts.append(f"query_cells={self.n_query_cells}")
        parts.append(f"metacells={self.n_mapped_metacells}")
        if self.go_enrichment:
            parts.append(f"go_terms={len(self.go_enrichment)}")
        return ", ".join(parts) + ")"

    def __len__(self) -> int:
        return len(self.correlated_genes)


class DifferentialExpressionResult:
    """Differential-expression result returned by the coexpression service.

    Wraps ``POST /api/coexpression/differential`` (metacell groups) and
    ``POST /api/coexpression/differential-from-cells`` (cell IDs).  The
    ``genes`` list is the full tested set when ``top_n_genes=0``.
    """

    def __init__(self, raw_data: Dict[str, Any], client: Optional["MalvaClient"] = None):
        self.raw_data = raw_data
        self.client = client
        self.dataset_id = raw_data.get("dataset_id", "")
        self.genes = raw_data.get("genes", [])
        self.n_metacells_a = raw_data.get("n_metacells_a", 0)
        self.n_metacells_b = raw_data.get("n_metacells_b", 0)
        self.query_time_ms = raw_data.get("query_time_ms", 0.0)
        self.go_enrichment_a = raw_data.get("go_enrichment_a", [])
        self.go_enrichment_b = raw_data.get("go_enrichment_b", [])

    def to_dataframe(self) -> pd.DataFrame:
        """Return the per-gene statistics as a DataFrame."""
        if not self.genes:
            return pd.DataFrame(
                columns=[
                    "gene",
                    "log2_fold_change",
                    "mean_a",
                    "mean_b",
                    "p_value",
                    "adjusted_p_value",
                    "pct_a",
                    "pct_b",
                    "auc",
                ]
            )
        return pd.DataFrame(self.genes)

    def significant(self, alpha: float = 0.05) -> pd.DataFrame:
        """Return genes with adjusted p-value below ``alpha``."""
        df = self.to_dataframe()
        if df.empty or "adjusted_p_value" not in df.columns:
            return df
        return df[df["adjusted_p_value"] < alpha].copy()

    def __len__(self) -> int:
        return len(self.genes)

    def __repr__(self) -> str:
        return (
            f"DifferentialExpressionResult(dataset='{self.dataset_id}', "
            f"genes={len(self.genes)}, "
            f"metacells_a={self.n_metacells_a}, metacells_b={self.n_metacells_b})"
        )
