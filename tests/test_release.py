from typing import cast
from unittest.mock import patch

import pytest
import responses

from malva_client.client import MalvaClient, SearchResults
from malva_client.models import Release, SearchResult

BASE = "https://test.malva.bio"
RELEASE_ID = "a" * 64
LABEL = f"malva:atlas:2026-12-10:{'a' * 12}"
RELEASE = {"release_id": RELEASE_ID, "label": LABEL, "complete": True}
MANIFEST = {
    "release_id": RELEASE_ID,
    "label": LABEL,
    "index": "atlas",
    "index_hash": "b" * 64,
    "created_at": "2026-12-10T09:00:00Z",
    "serving_env_id": "c" * 64,
    "serving_components": [
        {"name": "malva-api", "kind": "code", "version": "0.1.0", "git_sha": "d" * 40}
    ],
    "petals": [],
}


def _client(monkeypatch):
    monkeypatch.setenv("MALVA_ENDPOINT_STYLE", "legacy")
    with patch.object(MalvaClient, "_test_connection"):
        return MalvaClient(base_url=BASE, api_token="tok")


def test_a_search_answer_names_the_release_it_came_from():
    results = SearchResults({"job_id": "job-1", "release": RELEASE, "results": {}})

    assert (results.release, results.cite()) == (
        Release(release_id=RELEASE_ID, label=LABEL, complete=True),
        LABEL,
    )


def test_a_partial_answer_says_so_when_cited():
    results = SearchResults(
        {"job_id": "job-1", "release": {**RELEASE, "complete": False}, "results": {}}
    )

    assert results.cite() == f"{LABEL} (partial: not every petal answered)"


def test_an_answer_from_a_server_without_releases_cannot_be_cited():
    results = SearchResults({"job_id": "job-1", "results": {}})

    with pytest.raises(ValueError, match="names no release"):
        results.cite()
    assert results.release is None


def test_a_loaded_search_result_names_its_release_too():
    result = SearchResult({"release": RELEASE, "results": {}}, client=cast(MalvaClient, None))

    assert (result.release, result.cite()) == (
        Release(release_id=RELEASE_ID, label=LABEL, complete=True),
        LABEL,
    )


@responses.activate
def test_a_release_resolves_to_its_manifest(monkeypatch):
    responses.get(f"{BASE}/releases/{RELEASE_ID}", json=MANIFEST)

    assert _client(monkeypatch).release(RELEASE_ID) == MANIFEST


PROVENANCE = {"release": MANIFEST, "petals": []}


@responses.activate
@pytest.mark.parametrize(
    "release",
    [
        RELEASE_ID,
        Release(release_id=RELEASE_ID, label=LABEL, complete=True),
        SearchResults({"job_id": "job-1", "release": RELEASE, "results": {}}),
    ],
)
def test_a_releases_provenance_resolves_from_an_id_a_release_or_an_answer(monkeypatch, release):
    responses.get(f"{BASE}/releases/{RELEASE_ID}/provenance", json=PROVENANCE)

    assert _client(monkeypatch).release_provenance(release) == PROVENANCE


def test_an_answer_without_a_release_has_no_provenance(monkeypatch):
    with pytest.raises(ValueError, match="names no release"):
        _client(monkeypatch).release_provenance(SearchResults({"job_id": "job-1", "results": {}}))
