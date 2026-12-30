"""Persistent analysis group client methods."""

import json
from unittest.mock import patch

import pytest
import responses

from malva_client.client import MalvaClient

BASE = "https://test.malva.bio"


def _client():
    with patch.object(MalvaClient, "_test_connection"):
        client = MalvaClient(base_url=BASE, api_token="tok")
    client._endpoint_style = "legacy"
    return client


@responses.activate
def test_get_groups_returns_list():
    client = _client()
    responses.add(
        responses.GET,
        f"{BASE}/api/groups",
        json={
            "groups": [{"id": "g1", "name": "Neurons", "n_cells": 10}],
            "current_n_samples": 3,
        },
    )
    groups = client.get_groups()
    assert groups == [{"id": "g1", "name": "Neurons", "n_cells": 10}]


@responses.activate
def test_create_group_explicit_cells():
    client = _client()

    def callback(request):
        assert request.method == "POST"
        body = json.loads(request.body)
        assert body == {
            "name": "Neurons",
            "description": "CDR1as positive",
            "cell_ids": [101, 102],
            "sample_ids": [7, 7],
        }
        return (
            200,
            {},
            json.dumps(
                {
                    "group": {"id": "g1", "name": "Neurons"},
                    "url": "/analysis?group=g1",
                }
            ),
        )

    responses.add_callback(responses.POST, f"{BASE}/api/groups", callback=callback)
    response = client.create_group(
        "Neurons",
        description="CDR1as positive",
        cell_ids=[101, 102],
        sample_ids=[7, 7],
    )
    assert response["group"]["id"] == "g1"
    assert response["url"] == "/analysis?group=g1"


@responses.activate
def test_create_group_from_search_cells():
    client = _client()

    def callback(request):
        body = json.loads(request.body)
        assert body == {
            "name": "T cells",
            "search_job_id": "job-1",
            "use_search_cells": True,
            "dataset_id": "malva_public_index",
        }
        return 200, {}, json.dumps({"group": {"id": "g2"}, "url": "/analysis?group=g2"})

    responses.add_callback(responses.POST, f"{BASE}/api/groups", callback=callback)
    response = client.create_group(
        "T cells",
        search_job_id="job-1",
        use_search_cells=True,
        dataset_id="malva_public_index",
    )
    assert response["group"]["id"] == "g2"


def test_create_group_validation():
    client = _client()
    for kwargs in (
        {"name": ""},
        {"name": "bad", "cell_ids": [1], "sample_ids": [1, 2]},
        {"name": "bad", "cell_ids": [1]},
        {"name": "bad", "use_search_cells": True},
    ):
        try:
            client.create_group(**kwargs)
        except ValueError:
            continue
        raise AssertionError(f"expected ValueError for {kwargs}")


@responses.activate
def test_create_group_from_sample_ids_only():
    client = _client()

    def callback(request):
        body = json.loads(request.body)
        assert body == {
            "name": "Selected samples",
            "source": "samples",
            "filter_sample_ids": [1001, 1002],
        }
        return 200, {}, json.dumps({"group": {"id": "g-samples"}})

    responses.add_callback(responses.POST, f"{BASE}/api/groups", callback=callback)
    response = client.create_group("Selected samples", sample_ids=[1001, 1002])
    assert response["group"]["id"] == "g-samples"


@responses.activate
def test_create_group_from_publication_filters():
    client = _client()
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/datasets",
        json={
            "available": True,
            "datasets": [
                {
                    "id": "SRP100",
                    "title": "Nature study",
                    "journal": "Nature",
                    "year": 2023,
                    "doi": "10.1038/x",
                    "samples": ["1001", "1002"],
                },
                {
                    "id": "SRP200",
                    "title": "Cell study",
                    "journal": "Cell",
                    "year": 2022,
                    "doi": "10.1016/y",
                    "samples": ["1003"],
                },
            ],
        },
    )

    def callback(request):
        body = json.loads(request.body)
        assert body["filter_sample_ids"] == [1001, 1002]
        assert body["source"] == "publication_journal:Nature"
        assert body["filter_snapshot"] == {
            "n_samples": 2,
            "journal": "Nature",
        }
        assert "cell_ids" not in body
        return 200, {}, json.dumps({"group": {"id": "g-nature"}})

    responses.add_callback(responses.POST, f"{BASE}/api/groups", callback=callback)
    response = client.create_group("Nature samples", journal="Nature")
    assert response["group"]["id"] == "g-nature"

    with pytest.raises(ValueError, match="No samples matched"):
        client.create_group("Missing", journal="Missing")


@responses.activate
def test_create_group_from_cells_disallows_sample_only_alias():
    client = _client()
    with pytest.raises(ValueError, match="provided together"):
        # sample_ids alone is valid now, but cell_ids alone still fails.
        client.create_group("Cells", cell_ids=[1, 2])


@responses.activate
def test_update_delete_and_group_cell_ids():
    client = _client()
    responses.add(
        responses.PATCH,
        f"{BASE}/api/groups/g1",
        json={"group": {"id": "g1", "name": "Renamed"}},
    )
    responses.add(
        responses.GET,
        f"{BASE}/api/groups/g1/cell-ids",
        json={"cell_ids": [101, 102], "n": 2, "metacells": []},
    )
    responses.add(responses.DELETE, f"{BASE}/api/groups/g1", json={"success": True})

    updated = client.update_group("g1", name="Renamed")
    assert updated["group"]["name"] == "Renamed"
    ids = client.get_group_cell_ids("g1")
    assert ids["cell_ids"] == [101, 102]
    assert client.delete_group("g1") is True
