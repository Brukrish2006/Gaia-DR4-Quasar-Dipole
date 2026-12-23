"""Small helpers: line-by-line printing (kind to flaky VPN links) and retries for
an overloaded archive (HTTP 503 etc.)."""
import sys
import time


def emit(text, delay=0.02):
    """Print one short line at a time."""
    for line in str(text).splitlines():
        print(line[:200], flush=True)
        time.sleep(delay)


def retry(fn, what="query", tries=8, wait=20):
    """Call fn(); on failure wait wait*i seconds and try again (up to `tries`)."""
    for i in range(1, tries + 1):
        try:
            return fn()
        except Exception as e:  # noqa: BLE001 - archive errors come in many types
            first = (str(e).splitlines() or [type(e).__name__])[0][:150]
            if i == tries:
                emit(f"{what}: giving up after {tries} tries: {first}")
                raise
            emit(f"{what} failed ({first}); retry {i}/{tries - 1} in {wait * i}s")
            time.sleep(wait * i)


def tap_async(service, adql, timeout=3600, poll=5):
    """Submit an async TAP job, poll its phase until it finishes (own loop, so it does
    not depend on pyvo's wait() semantics), return a pandas DataFrame."""
    job = service.submit_job(adql)
    job.run()
    t0, last = time.time(), 0
    while True:
        phase = job.phase
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            job.raise_if_error()
            raise RuntimeError(f"TAP job ended in phase {phase}")
        waited = time.time() - t0
        if waited > timeout:
            try:
                job.abort()
            except Exception:  # noqa: BLE001
                pass
            raise TimeoutError(f"TAP job still {phase} after {int(waited)} s")
        if waited - last >= 120:
            emit(f"  ...job {phase}, {int(waited)} s elapsed")
            last = waited
        time.sleep(poll)
    return job.fetch_result().to_table().to_pandas()


def tap_columns(service, table, is_async=True):
    q = f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name = '{table}'"
    if is_async:
        df = tap_async(service, q, timeout=600)
    else:
        df = service.search(q).to_table().to_pandas()
    return sorted(str(c) for c in df["column_name"])


def pick(cols, preferred, patterns, what):
    """Choose a column: first preferred name present, else a unique regex match."""
    import re
    low = {c.lower(): c for c in cols}
    for p in preferred:
        if p.lower() in low:
            return low[p.lower()]
    bad = r"error|fap|segments|outlier|num_|_err|time"
    cand = [c for c in cols if any(re.search(p, c, re.I) for p in patterns)
            and not re.search(bad, c, re.I)]
    if len(cand) == 1:
        return cand[0]
    emit(f"Cannot choose the {what} column automatically. Candidates: {cand}")
    emit("Set PERIOD_COL / AMP_COL by hand in CONFIG at the top of 01_fetch.py.")
    sys.exit(1)
