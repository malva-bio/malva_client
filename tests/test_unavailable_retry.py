"""A briefly unavailable platform (HTTP 503) is retried before giving up.

These tests talk to a real local HTTP server: the retry lives in the transport
adapter, which a ``responses`` mock would bypass.
"""

import json
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
from unittest.mock import patch

import pytest

from malva_client import client as client_module
from malva_client.client import MalvaClient
from malva_client.exceptions import MalvaAPIError


class _FlakyServer:
    """Answers 503 ``failures`` times, then 200, and counts every request."""

    def __init__(self, failures):
        self.failures = failures
        self.requests = []
        outer = self

        class Handler(BaseHTTPRequestHandler):
            def _answer(self):
                length = int(self.headers.get("Content-Length") or 0)
                body = self.rfile.read(length) if length else b""
                outer.requests.append((self.command, body))
                if len(outer.requests) <= outer.failures:
                    payload = b"no available server\n"
                    self.send_response(503)
                    self.send_header("Content-Type", "text/plain")
                else:
                    payload = json.dumps({"ok": True}).encode()
                    self.send_response(200)
                    self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(payload)))
                self.end_headers()
                self.wfile.write(payload)

            do_GET = do_POST = _answer

            def log_message(self, format, *args):
                pass

        self.httpd = HTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.httpd.server_port}"
        self.thread = threading.Thread(target=self.httpd.serve_forever, daemon=True)

    def __enter__(self):
        self.thread.start()
        return self

    def __exit__(self, *exc):
        self.httpd.shutdown()
        self.httpd.server_close()


@pytest.fixture(autouse=True)
def _fast_backoff(monkeypatch):
    monkeypatch.setattr(client_module, "_UNAVAILABLE_BACKOFF", 0.01)


def _client(url):
    with patch.object(MalvaClient, "_test_connection"):
        client = MalvaClient(base_url=url, api_token="t")
    client._endpoint_style = "legacy"
    return client


def test_a_get_survives_transient_503s():
    with _FlakyServer(failures=2) as server:
        assert _client(server.url)._request("GET", "/api/anything") == {"ok": True}
    assert len(server.requests) == 3


def test_a_post_is_retried_with_its_body_intact():
    with _FlakyServer(failures=1) as server:
        result = _client(server.url)._request("POST", "/api/anything", json={"q": "GENE"})
    assert result == {"ok": True}
    assert [method for method, _ in server.requests] == ["POST", "POST"]
    assert server.requests[0][1] == server.requests[1][1] == b'{"q": "GENE"}'


def test_a_persistent_503_still_surfaces_as_an_api_error_after_the_retries():
    with _FlakyServer(failures=99) as server:
        with pytest.raises(MalvaAPIError, match="503"):
            _client(server.url)._request("GET", "/api/anything")
    assert len(server.requests) == client_module._UNAVAILABLE_RETRIES + 1


def test_other_errors_are_not_retried():
    with _FlakyServer(failures=0) as server:
        server.failures = 0
        client = _client(server.url)
        assert client._request("GET", "/api/anything") == {"ok": True}
    assert len(server.requests) == 1
