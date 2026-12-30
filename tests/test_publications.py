"""Publication and study-catalog client methods."""

import json
from typing import Any
from unittest.mock import patch
from urllib.parse import parse_qs, urlparse

import pandas as pd
import responses

from malva_client.client import MalvaClient

BASE = "https://test.malva.bio"

DATASETS = [
    {
        "id": "SRP100",
        "title": "Melanoma study with normal skin",
        "journal": "Nature",
        "year": 2023,
        "doi": "10.1038/s41586-023-00001-1",
        "cells": 1786,
        "organisms": ["Homo sapiens"],
        "organs": ["skin"],
        "diseases": ["melanoma"],
        "samples": ["1001"],
    },
    {
        "id": "SRP200",
        "title": "Healthy control study",
        "journal": "Cell",
        "year": 2022,
        "doi": "10.1016/j.cell.2022.00002-2",
        "cells": 500,
        "organisms": ["Homo sapiens"],
        "organs": ["blood"],
        "diseases": ["healthy"],
        "samples": ["1002"],
    },
    {
        "id": "SRP101",
        "title": "Acral melanoma study",
        "journal": "Nature Medicine",
        "year": 2024,
        "doi": "10.1038/s41591-024-00003-3",
        "cells": 900,
        "organisms": ["Homo sapiens"],
        "organs": ["skin"],
        "diseases": ["acral melanoma"],
        "samples": ["1003"],
    },
]

PUBLICATIONS = [
    {
        "study_key": "SRP100",
        "study_title": "Melanoma study with normal skin",
        "journal": "Nature",
        "year": 2023,
        "doi": "10.1038/s41586-023-00001-1",
        "n_samples": 1,
        "n_cells": 1786,
        "authors": ["Alice Author", "Bob Writer"],
        "abstract": "Melanoma atlas.",
    },
    {
        "study_key": "SRP200",
        "study_title": "Healthy control study",
        "journal": "Cell",
        "year": 2022,
        "doi": "10.1016/j.cell.2022.00002-2",
        "n_samples": 1,
        "n_cells": 500,
        "authors": ["Carol Editor"],
        "abstract": "Healthy control.",
    },
    {
        "study_key": "SRP101",
        "study_title": "Acral melanoma study",
        "journal": "Nature Medicine",
        "year": 2024,
        "doi": "10.1038/s41591-024-00003-3",
        "n_samples": 1,
        "n_cells": 900,
        "authors": ["Dave Reviewer"],
        "abstract": "Acral melanoma.",
    },
]


def _client():
    with patch.object(MalvaClient, "_test_connection"):
        client = MalvaClient(base_url=BASE, api_token="tok")
    client._endpoint_style = "legacy"
    return client


def _query(request):
    return parse_qs(urlparse(request.url).query)


@responses.activate
def test_get_publications_filters_and_facets():
    client = _client()

    def callback(request):
        q = _query(request)
        assert q["journal"] == ["Nature"]
        assert q["year_from"] == ["2023"]
        assert q["year_to"] == ["2023"]
        assert q["compact"] == ["false"]
        assert q["limit"] == ["5000"]
        return (
            200,
            {},
            json.dumps(
                {
                    "publications": [PUBLICATIONS[0]],
                    "facets": {
                        "years": [{"year": 2023, "count": 1}],
                        "journals": [{"name": "Nature", "count": 1}],
                    },
                    "total_count": 1,
                    "query_time_ms": 1.0,
                }
            ),
        )

    responses.add_callback(responses.GET, f"{BASE}/api/metadata/publications", callback=callback)
    frame = client.get_publications(journal="Nature", year=2023)
    assert isinstance(frame, pd.DataFrame)
    assert frame.to_dict("records")[0]["study_key"] == "SRP100"
    assert frame.attrs["facets"]["journals"][0]["name"] == "Nature"
    assert frame.attrs["total_count"] == 1


@responses.activate
def test_get_publications_local_author_query_doi_filters():
    client = _client()

    def callback(request):
        assert _query(request)["compact"] == ["false"]
        return 200, {}, json.dumps({"publications": PUBLICATIONS, "total_count": 3})

    responses.add_callback(responses.GET, f"{BASE}/api/metadata/publications", callback=callback)
    by_author = client.get_publications(author="Alice Author")
    assert by_author["study_key"].tolist() == ["SRP100"]
    assert by_author.attrs["total_count"] == 1

    by_doi = client.get_publications(doi="10.1038/s41591-024-00003-3")
    assert by_doi["study_key"].tolist() == ["SRP101"]

    by_query = client.get_publications(query="Acral")
    assert by_query["study_key"].tolist() == ["SRP101"]


@responses.activate
def test_search_publications_posts_query():
    client = _client()

    def callback(request):
        assert request.method == "POST"
        assert json.loads(request.body) == {"q": "placenta", "limit": 5, "offset": 2}
        return (
            200,
            {},
            json.dumps(
                {
                    "publications": [{"title": "Placenta atlas", "journal": "Nature"}],
                    "total": 11,
                    "engine": "meilisearch",
                    "query_variants": [],
                }
            ),
        )

    responses.add_callback(
        responses.POST,
        f"{BASE}/api/metadata/publications/search",
        callback=callback,
    )
    frame = client.search_publications("placenta", limit=5, offset=2)
    assert frame.to_dict("records")[0]["title"] == "Placenta atlas"
    assert frame.attrs["total"] == 11
    assert frame.attrs["engine"] == "meilisearch"


@responses.activate
def test_study_columns_and_catalog_filters():
    client = _client()
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/study-columns",
        json={"columns": [{"key": "study_journal", "label": "Journal"}]},
    )
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/datasets",
        json={"available": True, "datasets": DATASETS},
    )

    columns = client.get_study_columns()
    assert columns[0]["key"] == "study_journal"

    nature = client.get_study_catalog(journal="Nature")
    assert nature["id"].tolist() == ["SRP100"]
    assert nature["samples"].tolist() == [["1001"]]

    skin = client.get_study_catalog(organ="skin")
    assert set(skin["id"]) == {"SRP100", "SRP101"}

    year = client.get_study_catalog(year=2024)
    assert year["id"].tolist() == ["SRP101"]

    query = client.get_study_catalog(query="melanoma skin")
    assert set(query["id"]) == {"SRP100", "SRP101"}


@responses.activate
def test_get_publication_samples_with_metadata():
    client = _client()
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/datasets",
        json={"available": True, "datasets": DATASETS},
    )
    responses.add(
        responses.POST,
        f"{BASE}/api/sample-metadata",
        json={"metadata": {"1001": {"disease": "melanoma", "organ": "skin"}}},
    )
    frame = client.get_publication_samples(journal="Nature")
    record = frame.to_dict("records")[0]
    assert record["sample_id"] == "1001"
    assert record["dataset_id"] == "SRP100"
    assert record["study_key"] == "SRP100"
    assert record["journal"] == "Nature"
    assert record["year"] == 2023
    assert record["doi"] == "10.1038/s41586-023-00001-1"
    assert record["disease"] == "melanoma"
    assert record["organ"] == "skin"
    assert frame.attrs["total_samples"] == 1

    no_meta = client.get_publication_samples(
        doi="10.1038/s41591-024-00003-3", include_metadata=False
    )
    assert no_meta["sample_id"].tolist() == ["1003"]
    assert "disease" not in no_meta.columns


@responses.activate
def test_filter_values_support_study_columns():
    client = _client()
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/datasets",
        json={"available": True, "datasets": DATASETS},
    )
    assert client.get_filter_values("journal") == ["Cell", "Nature", "Nature Medicine"]
    assert client.get_filter_values("study_journal", search="nat") == ["Nature", "Nature Medicine"]
    assert client.get_filter_values("year") == ["2024", "2023", "2022"]
    assert client.get_filter_values("publication_year") == ["2024", "2023", "2022"]


@responses.activate
def test_filter_values_normalise_float_years():
    client = _client()
    datasets: list[dict[str, Any]] = [dict(row) for row in DATASETS]
    datasets[0]["year"] = 2023.0
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/datasets",
        json={"available": True, "datasets": datasets},
    )
    assert client.get_filter_values("study_publication_year") == ["2024", "2023", "2022"]


@responses.activate
def test_search_samples_publication_filters_forwarded_to_server():
    client = _client()
    seen: list[dict[str, list[str]]] = []

    def callback(request):
        query = parse_qs(urlparse(request.url).query)
        seen.append(query)
        if query.get("journal") == ["Missing Journal"]:
            return 200, {}, json.dumps({"samples": [], "has_more": False})
        return (
            200,
            {},
            json.dumps(
                {
                    "samples": [
                        {
                            "sample_id": 1001,
                            "disease": "melanoma",
                            "journal": "Nature",
                            "year": 2023,
                        }
                    ],
                    "has_more": False,
                }
            ),
        )

    responses.add_callback(responses.GET, f"{BASE}/samples/api/search", callback=callback)
    empty = client.search_samples(journal="Missing Journal")
    assert empty.empty
    assert seen[0]["journal"] == ["Missing Journal"]

    frame = client.search_samples(
        query="x",
        disease="melanoma",
        journal="Nature",
        publication_year=2023,
        year_from=2020,
        year_to=2024,
        publication_doi="10.1/x",
    )
    assert frame["sample_id"].tolist() == [1001]
    params = seen[-1]
    assert params["journal"] == ["Nature"]
    assert params["disease"] == ["melanoma"]
    assert params["year"] == ["2023"]
    assert params["year_from"] == ["2020"]
    assert params["year_to"] == ["2024"]
    assert params["publication_doi"] == ["10.1/x"]
    assert params["q"] == ["x"]


@responses.activate
def test_get_samples_forwards_publication_filter_parameters():
    client = _client()

    def callback(request):
        query = parse_qs(urlparse(request.url).query)
        assert query["journal"] == ["Nature", "Cell"]
        assert query["year"] == ["2023"]
        assert query["year_from"] == ["2020"]
        assert query["year_to"] == ["2024"]
        assert query["publication_doi"] == ["10.1/x"]
        assert query["page"] == ["2"]
        assert query["page_size"] == ["10"]
        return 200, {}, json.dumps({"samples": [{"sample_id": 1001}], "has_more": False})

    responses.add_callback(responses.GET, f"{BASE}/samples/api/search", callback=callback)
    result = client.get_samples(
        page=2,
        page_size=10,
        journal=["Nature", "Cell"],
        publication_year=2023,
        year_from=2020,
        year_to=2024,
        publication_doi="10.1/x",
    )
    assert result["samples"] == [{"sample_id": 1001}]


@responses.activate
def test_get_studies_with_publication_filters():
    client = _client()
    responses.add(
        responses.GET,
        f"{BASE}/samples/api/studies",
        json={
            "studies": [
                {"study_name": "SRP100", "study_title": "Melanoma study with normal skin"},
                {"study_name": "SRP200", "study_title": "Healthy control study"},
            ]
        },
    )
    responses.add(
        responses.GET,
        f"{BASE}/api/metadata/publications",
        json={"publications": PUBLICATIONS, "total_count": 3},
    )
    frame = client.get_studies(journal="Nature")
    assert frame["study_name"].tolist() == ["SRP100"]
    assert frame["journal"].tolist() == ["Nature"]
    assert frame["year"].tolist() == [2023]
    assert frame["doi"].tolist() == ["10.1038/s41586-023-00001-1"]

    all_studies = client.get_studies(include_publications=True)
    assert set(all_studies["study_name"]) == {"SRP100", "SRP200"}
    assert all_studies["journal"].tolist() == ["Nature", "Cell"]
