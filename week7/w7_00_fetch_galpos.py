"""WEEK 7, STEP 0 - positions of Gaia DR4 galaxy candidates (PREREG_week7.md C4).

galaxy_candidates has no positions, so it is joined to gaia_source on source_id, piece by piece
in source_id ranges (60 s archive limit; pieces split in two when the archive aborts).
Kept: classprob_dsc_combmod_galaxy > 0.5 and |b| > 25.
Out: data/galaxy_candidates_pos.csv.gz (source_id, ra, dec, p_gal, z_ugc)
"""
import os
import sys
import time
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "week1"))
from safeio import emit                      # noqa: E402
from gaiatap import async_csv, JobAborted    # noqa: E402

os.makedirs(os.path.join(HERE, "data", "galpos"), exist_ok=True)
TOP = 12 * 4 ** 12 * 2 ** 35
N_PIECE = 96


def q(lo, hi):
    return ("SELECT s.source_id, s.ra, s.dec, c.classprob_dsc_combmod_galaxy AS p_gal, c.redshift_ugc AS z_ugc "
            "FROM gaiadr4.galaxy_candidates AS c JOIN gaiadr4.gaia_source AS s ON s.source_id = c.source_id "
            f"WHERE c.source_id >= {lo} AND c.source_id < {hi} AND s.source_id >= {lo} AND s.source_id < {hi} "
            "AND c.classprob_dsc_combmod_galaxy > 0.5 AND ABS(s.b) > 25")


def run(lo, hi, depth=0):
    for i in range(1, 5):
        try:
            return [async_csv(q(lo, hi), timeout=1800)]
        except JobAborted as e:
            if depth >= 6:
                raise
            mid = lo + (hi - lo) // 2
            emit(f"  {str(e)[:90]}; splitting (depth {depth + 1})")
            return run(lo, mid, depth + 1) + run(mid, hi, depth + 1)
        except Exception as e:  # noqa: BLE001
            if i == 4:
                raise
            emit(f"  archive error ({str(e)[:100]}); retry {i}/3 in {30 * i}s")
            time.sleep(30 * i)


step = TOP // N_PIECE + 1
total = 0
for k in range(N_PIECE):
    fn = os.path.join(HERE, "data", "galpos", f"piece_{k:03d}.csv.gz")
    if not os.path.exists(fn):
        df = pd.concat(run(k * step, min((k + 1) * step, TOP)), ignore_index=True)
        df.to_csv(fn + ".part", index=False, compression="gzip")
        os.replace(fn + ".part", fn)
    total += len(pd.read_csv(fn, usecols=["source_id"]))
    emit(f"piece {k + 1}/{N_PIECE}: rows so far {total:,}")
out = pd.concat([pd.read_csv(os.path.join(HERE, "data", "galpos", f"piece_{k:03d}.csv.gz")) for k in range(N_PIECE)],
                ignore_index=True).drop_duplicates("source_id")
out.to_csv(os.path.join(HERE, "data", "galaxy_candidates_pos.csv.gz"), index=False, compression="gzip")
emit(f"galaxy candidate positions ready: {len(out):,} rows")
