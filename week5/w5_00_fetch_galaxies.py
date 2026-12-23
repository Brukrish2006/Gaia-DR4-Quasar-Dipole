"""WEEK 5, STEP 0 - Gaia DR4 galaxy candidates for the local-structure test (PREREG C).

(a) Counts of galaxy candidates with classprob_dsc_combmod_galaxy > 0.9 per NSIDE 16
    equatorial cell (level-4 nested HEALPix taken straight from source_id).
(b) The CRF candidates that also appear in galaxy_candidates: source_id, redshift_ugc,
    classprob_dsc_combmod_galaxy (to remove them from the tracer, and for test C1).
Out: data/galaxy_counts_nside16_nest.npy, data/crf_in_galaxy_candidates.csv.gz
"""
import os
import sys
import time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join("..", "week1"))
from safeio import emit                      # noqa: E402
from gaiatap import async_csv, JobAborted    # noqa: E402

os.makedirs("data", exist_ok=True)
TOP = 12 * 4 ** 12 * 2 ** 35                 # source_id upper bound
LV4 = 2 ** 35 * 4 ** 8                       # source_id per level-4 cell
PROB = 0.9


def run(adql_fn, lo, hi, depth=0):
    for i in range(1, 5):
        try:
            return [async_csv(adql_fn(lo, hi), timeout=1800)]
        except JobAborted as e:
            if depth >= 6:
                raise
            mid = lo + (hi - lo) // 2
            emit(f"  {str(e)[:90]}; splitting (depth {depth + 1})")
            return run(adql_fn, lo, mid, depth + 1) + run(adql_fn, mid, hi, depth + 1)
        except TimeoutError:
            raise
        except Exception as e:  # noqa: BLE001
            if i == 4:
                raise
            emit(f"  archive error ({str(e)[:100]}); retry {i}/3 in {30 * i}s")
            time.sleep(30 * i)


def dens_q(lo, hi):
    return (f"SELECT gaia_healpix_index(4, source_id) AS hpx, COUNT(*) AS n FROM gaiadr4.galaxy_candidates "
            f"WHERE source_id >= {lo} AND source_id < {hi} AND classprob_dsc_combmod_galaxy > {PROB} "
            f"GROUP BY hpx")


def overlap_q(lo, hi):
    return ("SELECT g.source_id, g.redshift_ugc, g.classprob_dsc_combmod_galaxy "
            "FROM gaiadr4.galaxy_candidates AS g JOIN gaiadr4.qso_candidates AS q ON g.source_id = q.source_id "
            f"WHERE q.gaia_crf_source = 'true' AND g.source_id >= {lo} AND g.source_id < {hi} "
            f"AND q.source_id >= {lo} AND q.source_id < {hi}")


out_d = os.path.join("data", "galaxy_counts_nside16_nest.npy")
if not os.path.exists(out_d):
    counts = np.zeros(12 * 16 ** 2)
    n_piece = 16
    step = TOP // n_piece + 1
    for k in range(n_piece):
        for df in run(dens_q, k * step, min((k + 1) * step, TOP)):
            np.add.at(counts, df["hpx"].astype(int).values, df["n"].astype(float).values)
        emit(f"density piece {k + 1}/{n_piece}: total so far {int(counts.sum()):,}")
    np.save(out_d, counts)

out_o = os.path.join("data", "crf_in_galaxy_candidates.csv.gz")
if not os.path.exists(out_o):
    parts = []
    n_piece = 48
    step = TOP // n_piece + 1
    for k in range(n_piece):
        parts += run(overlap_q, k * step, min((k + 1) * step, TOP))
        emit(f"overlap piece {k + 1}/{n_piece}: rows so far {sum(len(p) for p in parts):,}")
    pd.concat(parts, ignore_index=True).to_csv(out_o, index=False, compression="gzip")
emit("galaxy data ready")
