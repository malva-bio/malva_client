"""Leiden grouping defaults: payloads, SearchResult metadata and federations."""

import pytest

from malva_client.client import MalvaClient
from malva_client.exceptions import MalvaAPIError
from malva_client.models import SearchResult


def _client(monkeypatch, responses=None):
    client = MalvaClient.__new__(MalvaClient)
    client.base_url = "http://explorer.example"
    client.dataset_id = None
    client.provider_id = None
    client._endpoint_style = "legacy"
    client._group_by_fallback_keys = set()
    calls = []

    def fake_request(method, endpoint, **kwargs):
        calls.append((method, endpoint, kwargs))
        if responses is not None:
            return responses(endpoint, kwargs)
        return {"job_id": "job-1", "status": "completed"}

    monkeypatch.setattr(client, "_request", fake_request)
    return client, calls


def _legacy_results() -> dict:
    return {
        "FOXP3": {
            "expression_data": {
                "samples": ["s1"],
                "cell_types": ["T cell"],
                "columns": [
                    "sample_idx",
                    "cell_type_idx",
                    "norm_expr",
                    "raw_expr",
                    "cell_count",
                ],
                "data": [[0, 0, 0.9, 1.1, 10]],
            }
        }
    }


def _leiden_results(*, cluster_idx_column="cluster_idx", fmt=None) -> dict:
    expression = {
        "samples": ["s1"],
        "clusters": ["0", "1"],
        "columns": [
            "sample_idx",
            cluster_idx_column,
            "norm_expr",
            "raw_expr",
            "cell_count",
        ],
        "data": [[0, 0, 0.9, 1.1, 10], [0, 1, 0.2, 0.3, 5]],
    }
    if fmt == "col":
        expression = {
            "_fmt": "col",
            "si": [0, 0],
            "ci": [0, 1],
            "v0": [0.9, 0.2],
            "v1": [1.1, 0.3],
            "v2": [10, 5],
            "v3": [0.5, 0.2],
            "v4": [1.2, 0.4],
            "samples": ["s1"],
            "clusters": ["0", "1"],
            "columns": [
                "sample_idx",
                cluster_idx_column,
                "norm_expr",
                "kpt_expr",
                "cell_count",
                "fraction_positive",
                "raw_kmer_mean",
            ],
        }
    return {"FOXP3": {"expression_data": expression}}


def _cluster_annotations() -> dict:
    return {
        "s1": {
            "0": {
                "cell_type": "T cell",
                "cl_id": "cl-0",
                "annotation_method": "marker",
                "annotation_version": "v1",
                "n_cells": 10,
            },
            "1": {
                "cell_type": "B cell",
                "cl_id": "cl-1",
                "annotation_method": "marker",
                "annotation_version": "v1",
                "n_cells": 5,
            },
        }
    }


def _leiden_grouping() -> dict:
    return {
        "requested": "leiden",
        "applied": "leiden",
        "axes": ["cell_type", "leiden"],
        "annotation": {"version": "v1", "method": "marker"},
        "fallback_reason": None,
    }


def test_search_defaults_to_leiden_grouping(monkeypatch):
    client, calls = _client(monkeypatch)
    client.search("FOXP3")

    assert calls[0][2]["json"] == {
        "query": "FOXP3",
        "wait_for_completion": False,
        "aggregate_expression": True,
        "min_kmer_presence": 0,
        "max_kmer_presence": 100000,
        "group_by": "leiden",
    }


def test_search_with_explicit_none_keeps_the_legacy_payload(monkeypatch):
    client, calls = _client(monkeypatch)
    client.search("FOXP3", group_by=None)

    assert calls[0][2]["json"] == {
        "query": "FOXP3",
        "wait_for_completion": False,
        "aggregate_expression": True,
        "min_kmer_presence": 0,
        "max_kmer_presence": 100000,
    }


def test_explicit_cell_type_and_case_normalisation_are_forwarded(monkeypatch):
    client, calls = _client(monkeypatch)
    client.search("FOXP3", group_by="cell_type")
    client.search("FOXP3", group_by=" Leiden ")

    assert calls[0][2]["json"]["group_by"] == "cell_type"
    assert calls[1][2]["json"]["group_by"] == "leiden"


@pytest.mark.parametrize(
    "invoke",
    [
        lambda client: client.search("FOXP3", group_by="clusters"),
        lambda client: client.search("FOXP3", group_by=""),
        lambda client: client.search_genes(["FOXP3"], group_by="clusters"),
        lambda client: client.search_sequences("ATGCATGC", group_by="clusters"),
        lambda client: client.search_federated("FOXP3", group_by="clusters"),
        lambda client: client.submit_search("FOXP3", group_by="clusters"),
    ],
)
def test_invalid_group_by_is_rejected_before_submission(monkeypatch, invoke):
    client, calls = _client(monkeypatch)
    with pytest.raises(ValueError, match="group_by"):
        invoke(client)
    assert calls == []


def test_search_genes_and_sequence_searches_forward_group_by(monkeypatch):
    client, calls = _client(monkeypatch)
    client.search_genes(["FOXP3"])
    assert calls[-1][2]["json"]["group_by"] == "leiden"

    client.search_genes(["FOXP3"], group_by=None)
    assert "group_by" not in calls[-1][2]["json"]

    client.search_genes(["FOXP3"], group_by="cell_type")
    assert calls[-1][2]["json"]["group_by"] == "cell_type"

    client.search_sequences("ATGCATGC")
    assert calls[-1][2]["json"]["group_by"] == "leiden"

    client.search_sequences(["ATGC", "GCTA"])
    assert calls[-1][2]["json"]["group_by"] == "leiden"

    client.search_sequences(["ATGC", "GCTA"], group_by=None)
    assert "group_by" not in calls[-1][2]["json"]


def test_submit_search_defaults_to_leiden_and_allows_explicit_legacy(monkeypatch):
    import malva_client.storage as storage

    monkeypatch.setattr(storage, "save_search", lambda **kwargs: 1)
    monkeypatch.setattr(storage, "save_job_status", lambda **kwargs: None)
    client, calls = _client(monkeypatch)
    client._endpoint_style = "legacy"

    assert client.submit_search("FOXP3") == "job-1"
    assert calls[-1][2]["json"]["group_by"] == "leiden"

    assert client.submit_search("FOXP3", group_by="cell_type") == "job-1"
    assert calls[-1][2]["json"]["group_by"] == "cell_type"

    assert client.submit_search("FOXP3", group_by=None) == "job-1"
    assert "group_by" not in calls[-1][2]["json"]


def test_search_result_exposes_grouping_and_cluster_annotations(monkeypatch):
    client, _ = _client(monkeypatch)
    raw = {
        "job_id": "job-1",
        "status": "completed",
        "results": _leiden_results(),
        "grouping": _leiden_grouping(),
        "cluster_annotations": _cluster_annotations(),
    }
    result = SearchResult(raw, client)

    assert result.grouping["requested"] == "leiden"
    assert result.grouping["applied"] == "leiden"
    assert result.grouping["annotation"]["version"] == "v1"

    annotations = result.cluster_annotations
    assert list(annotations.columns) == [
        "sample_id",
        "cluster_id",
        "cell_type",
        "cl_id",
        "annotation_method",
        "annotation_version",
        "n_cells",
    ]
    assert set(annotations["cell_type"]) == {"T cell", "B cell"}

    frame = result.df
    assert "cluster_id" in frame.columns
    assert frame["cluster_id"].tolist() == ["0", "1"]
    assert frame.loc[frame["cluster_id"] == "0", "cell_type"].astype(str).iloc[0] == "T cell"
    assert frame.loc[frame["cluster_id"] == "1", "cell_type"].astype(str).iloc[0] == "B cell"


@pytest.mark.parametrize("cluster_idx_column", ["cluster_idx", "cell_type_idx"])
def test_leiden_result_accepts_both_index_column_names(monkeypatch, cluster_idx_column):
    client, _ = _client(monkeypatch)
    raw = {
        "job_id": "job-1",
        "status": "completed",
        "results": _leiden_results(cluster_idx_column=cluster_idx_column),
        "grouping": _leiden_grouping(),
        "cluster_annotations": _cluster_annotations(),
    }
    frame = SearchResult(raw, client).df
    assert frame["cluster_id"].tolist() == ["0", "1"]
    assert frame["cell_type"].astype(str).tolist() == ["T cell", "B cell"]


def test_leiden_columnar_expression_data_keeps_clusters(monkeypatch):
    client, _ = _client(monkeypatch)
    raw = {
        "job_id": "job-1",
        "status": "completed",
        "results": _leiden_results(fmt="col"),
        "grouping": _leiden_grouping(),
        "cluster_annotations": _cluster_annotations(),
    }
    frame = SearchResult(raw, client).df
    assert frame["cluster_id"].tolist() == ["0", "1"]
    assert frame["cell_type"].astype(str).tolist() == ["T cell", "B cell"]
    assert frame["rel"].tolist() == pytest.approx([0.9, 0.2])


def test_cluster_annotations_accepts_metadata_list_shape(monkeypatch):
    client, _ = _client(monkeypatch)
    raw = {
        "job_id": "job-1",
        "status": "completed",
        "results": _leiden_results(),
        "grouping": _leiden_grouping(),
        "cluster_annotations": {
            "clusters": [
                {"sample_id": "s1", "cluster_id": "0", "cell_type": "T cell", "n_cells": 10},
                {"sample_id": "s1", "cluster_id": "1", "cell_type": "B cell", "n_cells": 5},
            ]
        },
    }
    result = SearchResult(raw, client)
    assert result.cluster_annotations["cell_type"].tolist() == ["T cell", "B cell"]
    assert result.df["cell_type"].astype(str).tolist() == ["T cell", "B cell"]


def test_legacy_result_reports_requested_axis_and_fallback(monkeypatch):
    client, _ = _client(monkeypatch)
    raw = {
        "job_id": "job-1",
        "status": "completed",
        "results": _legacy_results(),
    }

    legacy = SearchResult(raw, client)
    assert legacy.grouping == {
        "requested": "cell_type",
        "applied": "cell_type",
        "axes": ["cell_type"],
        "annotation": None,
        "fallback_reason": None,
    }
    assert legacy.cluster_annotations.empty
    assert "cell_type" in legacy.cluster_annotations.columns
    assert "cluster_id" not in legacy.df.columns

    old_server = SearchResult(raw, client, requested_group_by="leiden")
    assert old_server.grouping == {
        "requested": "leiden",
        "applied": "cell_type",
        "axes": ["cell_type"],
        "annotation": None,
        "fallback_reason": "axis_unavailable",
    }
    assert "cluster_id" not in old_server.df.columns


def test_search_handles_an_old_server_without_grouping_block(monkeypatch):
    def responses(endpoint, kwargs):
        if endpoint == "/search":
            assert kwargs["json"]["group_by"] == "leiden"
            return {"job_id": "job-old", "status": "completed"}
        if endpoint == "/api/expression-data/job-old/results":
            return {"status": "completed", "results": _legacy_results()}
        raise AssertionError(endpoint)

    client, _ = _client(monkeypatch, responses)
    result = client.search("FOXP3")

    assert result.grouping["requested"] == "leiden"
    assert result.grouping["applied"] == "cell_type"
    assert result.grouping["fallback_reason"] == "axis_unavailable"
    assert "cluster_id" not in result.df.columns


def test_search_retries_without_group_by_when_an_old_server_rejects_it(monkeypatch):
    def responses(endpoint, kwargs):
        body = kwargs.get("json") or {}
        if "group_by" in body:
            raise MalvaAPIError(
                "API error: [{'type': 'extra_forbidden', 'loc': ['body', 'group_by']}]"
            )
        return {"job_id": "job-fallback", "status": "completed"}

    client, calls = _client(monkeypatch, responses)
    result = client.search("FOXP3")

    assert [call[2]["json"].get("group_by") for call in calls] == ["leiden", None]
    assert result.grouping["requested"] == "leiden"
    assert result.grouping["applied"] == "cell_type"
    assert result.grouping["fallback_reason"] == "axis_unavailable"

    client.search("FOXP3")
    assert "group_by" not in calls[-1][2]["json"]


def test_search_federated_defaults_to_leiden_and_resolves_clusters(monkeypatch):
    def responses(endpoint, kwargs):
        if endpoint == "/api/workspace":
            return {"provider_ids": ["p1"]}
        if endpoint == "/api/expression/submit":
            assert kwargs["json"]["group_by"] == "leiden"
            return {
                "job_id": "fed-1",
                "status": "completed",
                "shards": [
                    {
                        "provider_id": "p1",
                        "provider_name": "P1",
                        "search_job_id": "shard-1",
                        "status": "completed",
                        "error": None,
                    }
                ],
            }
        if endpoint == "/api/expression/results/shard-1":
            return {
                "status": "completed",
                "genes": _leiden_results(),
                "grouping": _leiden_grouping(),
                "cluster_annotations": _cluster_annotations(),
            }
        raise AssertionError(endpoint)

    client, calls = _client(monkeypatch, responses)
    frame = client.search_federated("FOXP3", provider_ids=["p1"])

    submit_calls = [call for call in calls if call[1] == "/api/expression/submit"]
    assert submit_calls[0][2]["json"]["group_by"] == "leiden"
    assert frame.attrs["grouping"]["applied"] == "leiden"
    assert frame.attrs["grouping"]["requested"] == "leiden"
    assert frame.attrs["cluster_annotations"]["p1"]["s1"]["0"]["cell_type"] == "T cell"
    assert frame.columns[:2].tolist() == ["provider", "provider_id"]
    assert frame["cluster_id"].tolist() == ["0", "1"]
    assert frame["cell_type"].astype(str).tolist() == ["T cell", "B cell"]


def test_search_federated_mixed_shards_collapse_to_cell_type(monkeypatch):
    shards = [
        {
            "provider_id": "p1",
            "provider_name": "P1",
            "search_job_id": "shard-1",
            "status": "completed",
            "error": None,
        },
        {
            "provider_id": "p2",
            "provider_name": "P2",
            "search_job_id": "shard-2",
            "status": "completed",
            "error": None,
        },
    ]

    def responses(endpoint, kwargs):
        if endpoint == "/api/workspace":
            return {"provider_ids": ["p1", "p2"]}
        if endpoint == "/api/expression/submit":
            return {"job_id": "fed-mixed", "status": "completed", "shards": shards}
        if endpoint == "/api/expression/results/shard-1":
            return {
                "status": "completed",
                "genes": _leiden_results(),
                "grouping": _leiden_grouping(),
                "cluster_annotations": _cluster_annotations(),
            }
        if endpoint == "/api/expression/results/shard-2":
            return {"status": "completed", "genes": _legacy_results()}
        raise AssertionError(endpoint)

    client, _ = _client(monkeypatch, responses)
    frame = client.search_federated("FOXP3", provider_ids=["p1", "p2"])

    assert frame.attrs["grouping"] == {
        "requested": "leiden",
        "applied": "cell_type",
        "axes": ["cell_type"],
        "annotation": {"version": "v1", "method": "marker"},
        "fallback_reason": "mixed_federation",
    }
    assert {"p1", "p2"} <= set(frame["provider_id"])


def test_search_federated_all_legacy_shards_report_axis_unavailable(monkeypatch):
    def responses(endpoint, kwargs):
        if endpoint == "/api/workspace":
            return {"provider_ids": ["p1"]}
        if endpoint == "/api/expression/submit":
            return {
                "job_id": "fed-old",
                "status": "completed",
                "shards": [
                    {
                        "provider_id": "p1",
                        "provider_name": "P1",
                        "search_job_id": "shard-1",
                        "status": "completed",
                        "error": None,
                    }
                ],
            }
        if endpoint == "/api/expression/results/shard-1":
            return {"status": "completed", "genes": _legacy_results()}
        raise AssertionError(endpoint)

    client, _ = _client(monkeypatch, responses)
    frame = client.search_federated("FOXP3", provider_ids=["p1"])

    assert frame.attrs["grouping"] == {
        "requested": "leiden",
        "applied": "cell_type",
        "axes": ["cell_type"],
        "annotation": None,
        "fallback_reason": "axis_unavailable",
    }


def test_search_federated_explicit_none_omits_group_by(monkeypatch):
    def responses(endpoint, kwargs):
        if endpoint == "/api/workspace":
            return {"provider_ids": ["p1"]}
        if endpoint == "/api/expression/submit":
            assert "group_by" not in kwargs["json"]
            return {"job_id": "fed-legacy", "status": "completed", "shards": []}
        raise AssertionError(endpoint)

    client, _ = _client(monkeypatch, responses)
    frame = client.search_federated("FOXP3", provider_ids=["p1"], group_by=None)

    assert frame.empty
    assert "grouping" not in frame.attrs


def test_search_federated_retries_without_group_by_on_validation_error(monkeypatch):
    submit_bodies = []

    def responses(endpoint, kwargs):
        if endpoint == "/api/workspace":
            return {"provider_ids": ["p1"]}
        if endpoint == "/api/expression/submit":
            body = kwargs["json"]
            submit_bodies.append(body)
            if "group_by" in body:
                raise MalvaAPIError(
                    "API error: [{'type': 'extra_forbidden', 'loc': ['body', 'group_by']}]"
                )
            return {"job_id": "fed-fallback", "status": "completed", "shards": []}
        raise AssertionError(endpoint)

    client, _ = _client(monkeypatch, responses)
    frame = client.search_federated("FOXP3", provider_ids=["p1"])

    assert [body.get("group_by") for body in submit_bodies] == ["leiden", None]
    assert frame.attrs["grouping"]["requested"] == "leiden"
    assert frame.attrs["grouping"]["applied"] == "cell_type"
    assert frame.attrs["grouping"]["fallback_reason"] == "axis_unavailable"


def test_to_anndata_uses_cluster_observations_for_leiden_results(monkeypatch):
    client, _ = _client(monkeypatch)
    raw = {
        "job_id": "job-1",
        "status": "completed",
        "results": _leiden_results(),
        "grouping": _leiden_grouping(),
        "cluster_annotations": _cluster_annotations(),
    }
    result = SearchResult(raw, client)
    adata = result.to_anndata()

    assert adata.obs_names.tolist() == ["s1:0", "s1:1"]
    assert adata.obs["cluster_id"].tolist() == ["0", "1"]
    assert adata.obs["cell_type"].astype(str).tolist() == ["T cell", "B cell"]
    assert adata.uns["malva"]["layout"] == "sample_x_cluster_by_gene"
    assert adata.uns["malva"]["obs_axis"] == "sample_id:cluster_id"
    assert adata.uns["malva"]["grouping"]["applied"] == "leiden"
