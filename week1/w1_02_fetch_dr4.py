"""WEEK 1, STEP 2 - download the Gaia DR4 quasar candidates (G < 20.5) with the columns
we need: position, magnitudes, motion, scan coverage, and every channel flag/score.

The archive gives anonymous users 60 s of computing per job, so the sky is cut into
192 equal pieces (source_id ranges = HEALPix level-2 cells), one job each; a piece that
still runs out of time is split in halves automatically. A dropped connection only loses
one piece, and re-running skips pieces already saved.
Output: data/dr4/chunk_000.csv.gz ... chunk_191.csv.gz and data/dr4/columns_used.txt.

Run in the BACKGROUND so a dropped SSH session cannot kill it:
    python3 w1_02_fetch_dr4.py --test          # one piece only, ~1 min: check it works
    nohup sh -c 'until python3 w1_02_fetch_dr4.py; do echo "stopped, retrying in 5 min"; sleep 300; done' > fetch_dr4.log 2>&1 &
    tail -n 5 fetch_dr4.log                    # progress (Ctrl+C leaves tail, not the job)
"""
import os
import re
import sys
import time
import pandas as pd
from safeio import emit, retry
from gaiatap import JobAborted, async_csv, columns

QSO = "gaiadr4.qso_candidates"
SRC = "gaiadr4.gaia_source"
GMAX = 20.5                 # keep both the 20.0 and 20.5 samples; cut later
N_CHUNK = 192               # HEALPix level-2 cells; source_id = hpx12 * 2^35 + n
STEP = 2 ** 55              # 4^10 level-12 cells * 2^35
OUT = os.path.join("data", "dr4")
os.makedirs(OUT, exist_ok=True)

# gaia_source columns we want, if DR4 has them (absent ones are skipped, and listed)
WANT_SRC = ["ra", "dec", "l", "b", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
            "bp_rp", "pmra", "pmdec", "pmra_error", "pmdec_error", "parallax",
            "parallax_error", "ruwe", "astrometric_params_solved", "visibility_periods_used",
            "astrometric_matched_transits", "phot_g_n_obs", "ecl_lat"]
# qso_candidates columns matching the three selection channels (+ redshift)
QSO_PAT = r"crf|astrometric_selection|classlabel|classprob_dsc|vari_agn|vari_best_class|" \
          r"qso_variability|agn_membership|redshift_qsoc|host_galaxy"

src_cols = retry(lambda: columns(SRC), "gaia_source columns", tries=4, wait=60)
qso_cols = retry(lambda: columns(QSO), "qso_candidates columns", tries=4, wait=60)
use_src = [c for c in WANT_SRC if c in src_cols]
use_qso = [c for c in qso_cols if re.search(QSO_PAT, c, re.I)
           and not re.search(r"error|_err|_lower|_upper", c, re.I)]
missing = [c for c in WANT_SRC if c not in src_cols]
with open(os.path.join(OUT, "columns_used.txt"), "w") as f:
    f.write("gaia_source: " + ", ".join(use_src) + "\n")
    f.write("qso_candidates: " + ", ".join(use_qso) + "\n")
    f.write("not in DR4 gaia_source: " + ", ".join(missing) + "\n")
emit(f"gaia_source columns: {len(use_src)} (missing: {missing or 'none'})")
emit(f"channel columns: {use_qso}")
if not use_qso:
    emit("No channel columns matched. Run w1_00_schema.py and check schema_dr4.txt.")
    sys.exit(1)

select = ", ".join(["q.source_id"] + [f"g.{c}" for c in use_src] + [f"q.{c}" for c in use_qso])


def adql(lo, hi):
    return (f"SELECT {select} FROM {QSO} AS q JOIN {SRC} AS g ON q.source_id = g.source_id "
            f"WHERE q.source_id >= {lo} AND q.source_id < {hi} "
            f"AND g.source_id >= {lo} AND g.source_id < {hi} "
            f"AND g.phot_g_mean_mag < {GMAX}")


def run_job(lo, hi, tries=4, wait=30):
    """Retry archive errors (e.g. HTTP 503), but pass a timeout or an archive abort
    (time limit) straight up so the range gets split instead of re-run."""
    for i in range(1, tries + 1):
        try:
            return async_csv(adql(lo, hi), timeout=1800)
        except (TimeoutError, JobAborted):
            raise
        except Exception as e:  # noqa: BLE001
            first = (str(e).splitlines() or [type(e).__name__])[0][:150]
            if i == tries:
                raise
            emit(f"  archive error ({first}); retry {i}/{tries - 1} in {wait * i}s")
            time.sleep(wait * i)


def get_range(lo, hi, depth=0):
    """Fetch one source_id range; if the job runs out of time, split it in two and recurse."""
    try:
        return [run_job(lo, hi)]
    except (TimeoutError, JobAborted) as e:
        if depth >= 5:
            raise
        mid = lo + (hi - lo) // 2
        emit(f"  {str(e)[:120]}; splitting (depth {depth + 1})")
        return get_range(lo, mid, depth + 1) + get_range(mid, hi, depth + 1)


chunks = [0] if "--test" in sys.argv else range(N_CHUNK)
total = 0
for k in chunks:
    path = os.path.join(OUT, f"chunk_{k:03d}.csv.gz")
    if os.path.exists(path):
        emit(f"chunk {k:03d}: already saved, skipping")
        continue
    parts = get_range(k * STEP, (k + 1) * STEP)
    df = pd.concat(parts, ignore_index=True)
    df.to_csv(path + ".part", index=False, compression="gzip")
    os.replace(path + ".part", path)
    total += len(df)
    emit(f"chunk {k:03d}/{N_CHUNK - 1}: {len(df):,} rows (this run: {total:,})")

if "--test" in sys.argv:
    emit("Test chunk saved. Now start the full download in the background (see top of file).")
else:
    n = sum(1 for k in range(N_CHUNK) if os.path.exists(os.path.join(OUT, f"chunk_{k:03d}.csv.gz")))
    emit(f"Finished: {n}/{N_CHUNK} chunks on disk.")
