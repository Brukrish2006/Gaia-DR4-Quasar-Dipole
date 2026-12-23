"""Plain-HTTP client for the Gaia archive TAP service, written to survive a busy server.

Why not pyvo: pyvo gives each job-status check only 10 seconds and reuses connections,
so a slow or dropped reply from the archive kills the whole query. Here every request
opens a fresh connection, reads have long timeouts, a failed status check just waits
and asks again (the job keeps running on the server), and results come back as CSV
(UTF-8, so accented characters in descriptions are fine).

Set the environment variable GAIA_TAP to use another TAP server (used for testing).
"""
import gzip
import io
import os
import re
import time
from urllib.parse import urljoin

import pandas as pd
import requests
from safeio import emit

TAP = os.environ.get("GAIA_TAP", "https://gea.esac.esa.int/tap-server/tap")
HDR = {"Connection": "close", "User-Agent": "quasar-dipole-week1"}
RETRY_ERRORS = (requests.ConnectionError, requests.Timeout, requests.HTTPError)


class JobAborted(RuntimeError):
    """The archive stopped the job itself, usually because it hit the execution-time
    limit (60 s for anonymous users). Callers should split the query, not repeat it."""


def _job_reason(job):
    """Best-effort (message, time limit) from a job's error document and description."""
    msgs, limit = [], ""
    for path in ("/error", ""):
        try:
            t = requests.get(job + path, headers=HDR, timeout=(30, 60)).text
        except Exception:  # noqa: BLE001
            continue
        for pat in (r'<INFO[^>]*name="QUERY_STATUS"[^>]*>(.*?)</INFO>',
                    r"<uws:message>(.*?)</uws:message>"):
            for m in re.findall(pat, t, re.S):
                m = " ".join(m.split())
                if m and m not in msgs:
                    msgs.append(m)
        lim = re.search(r"<uws:executionDuration>\s*(\d+)", t)
        limit = limit or (lim.group(1) if lim else "")
    return ("; ".join(msgs)[:400] or "no message"), limit


def _short(e):
    return (str(e).splitlines() or [type(e).__name__])[0][:120]


def _req(method, url, tries=6, wait=15, **kw):
    """One HTTP request on a fresh connection; retry dropped connections, timeouts and
    5xx answers with growing waits."""
    kw.setdefault("timeout", (30, 600))   # (connect, read) seconds
    for i in range(1, tries + 1):
        try:
            r = requests.request(method, url, headers=HDR, **kw)
            if r.status_code in (500, 502, 503, 504):
                raise requests.HTTPError(f"HTTP {r.status_code}")
            return r
        except RETRY_ERRORS as e:
            if i == tries:
                raise
            emit(f"  archive: {_short(e)}; retry {i}/{tries - 1} in {wait * i}s")
            time.sleep(wait * i)


def _to_frame(content):
    if content[:2] == b"\x1f\x8b":          # gzip-compressed result
        content = gzip.decompress(content)
    return pd.read_csv(io.BytesIO(content), low_memory=False)


def _query(adql, extra=None):
    d = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    d.update(extra or {})
    return d


def sync_csv(adql):
    """Small queries (table lists, counts): one request, answer straight back."""
    r = _req("POST", f"{TAP}/sync", data=_query(adql))
    if r.status_code != 200:
        raise RuntimeError(f"sync query: HTTP {r.status_code}: {r.text[:300]}")
    return _to_frame(r.content)


def columns(table):
    df = sync_csv(f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name = '{table}'")
    return sorted(str(c) for c in df["column_name"])


def async_csv(adql, timeout=3600, poll=10):
    """Large queries: submit a job, poll its phase patiently, download the CSV result.
    Raises TimeoutError if the job is still running after `timeout` seconds."""
    r = _req("POST", f"{TAP}/async", data=_query(adql, {"PHASE": "RUN"}),
             allow_redirects=False)
    if r.status_code not in (200, 201, 303):
        raise RuntimeError(f"job submit: HTTP {r.status_code}: {r.text[:300]}")
    job = urljoin(f"{TAP}/async/", r.headers.get("Location", r.url)).rstrip("/")
    t0, last, misses = time.time(), 0.0, 0
    while True:
        try:
            phase = requests.get(f"{job}/phase", headers=HDR, timeout=(30, 120)).text.strip()
            misses = 0
        except (requests.ConnectionError, requests.Timeout):
            phase, misses = "UNKNOWN", misses + 1
            if misses % 5 == 0:
                emit(f"  ...status checks failing ({misses} in a row); job keeps running, still waiting")
        if phase == "COMPLETED":
            break
        if phase in ("ABORTED", "ERROR"):
            msg, limit = _job_reason(job)
            text = f"TAP job {phase}: {msg}" + (f" (time limit {limit} s)" if limit else "")
            if phase == "ABORTED" or re.search(r"abort|cancel|exceed|timeout|timed out|execution time",
                                                msg, re.I):
                raise JobAborted(text)
            raise RuntimeError(text)
        waited = time.time() - t0
        if waited > timeout:
            try:
                requests.post(f"{job}/phase", data={"PHASE": "ABORT"}, headers=HDR, timeout=30)
            except Exception:  # noqa: BLE001
                pass
            raise TimeoutError(f"TAP job still {phase} after {int(waited)} s")
        if waited - last >= 120:
            emit(f"  ...job {phase}, {int(waited)} s elapsed")
            last = waited
        time.sleep(poll)
    r = _req("GET", f"{job}/results/result")
    if r.status_code != 200:
        raise RuntimeError(f"result download: HTTP {r.status_code}: {r.text[:300]}")
    return _to_frame(r.content)
