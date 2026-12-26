"""Downloads: temporary failures are retried, final ones are not."""

import io
import socket
import urllib.error

import pytest

from mdbuddy import fetch


def server(monkeypatch, *answers):
    """urlopen that gives these answers one after the other; returns the list of waits between attempts."""
    waits, left = [], list(answers)

    def urlopen(req, timeout):
        a = left.pop(0)
        if isinstance(a, Exception):
            raise a
        return io.BytesIO(a)
    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(fetch.time, "sleep", waits.append)
    return waits


def http(code):
    return urllib.error.HTTPError("http://x", code, "?", {}, io.BytesIO())  # Python 3.9 needs a body


def test_temporary_errors_are_retried(tmp_path, monkeypatch):
    errors = [http(503), urllib.error.URLError(ConnectionResetError()), TimeoutError()]
    errors += [http(504)] * (len(fetch.RETRY_AFTER) - len(errors))  # every attempt the schedule allows
    waits = server(monkeypatch, *errors, b"data")
    fetch.download("http://x", tmp_path / "f")
    assert (tmp_path / "f").read_bytes() == b"data" and waits == list(fetch.RETRY_AFTER)


def test_gives_up_in_the_end(tmp_path, monkeypatch):
    waits = server(monkeypatch, *[http(503)] * (len(fetch.RETRY_AFTER) + 1))
    with pytest.raises(fetch.FetchError, match="HTTP 503"):
        fetch.download("http://x", tmp_path / "f")
    assert waits == list(fetch.RETRY_AFTER) and not (tmp_path / "f").exists()


@pytest.mark.parametrize("error", [http(404), http(403), urllib.error.URLError(socket.gaierror("no such host"))],
                         ids=["missing", "refused", "unknown host"])
def test_final_errors_are_reported_at_once(tmp_path, monkeypatch, error):
    waits = server(monkeypatch, error)
    with pytest.raises(fetch.FetchError):
        fetch.download("http://x", tmp_path / "f")
    assert waits == []
