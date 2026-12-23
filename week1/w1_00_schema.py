"""WEEK 1, STEP 0 - find out what the DR4 quasar table actually contains.

Our plan relies on three ways of picking quasars (astrometry / Gaia-CRF, colour / DSC,
variability / Vari-AGN). This script lists the real DR4 column names so nothing later
depends on a guessed name. It writes:
    schema_dr4.txt      every column of gaiadr4.qso_candidates (name, type, description)
    channels_dr4.txt    the columns that look like channel flags/scores

Run:  python3 w1_00_schema.py        (takes ~1 minute)
"""
import re
from safeio import emit, retry
from gaiatap import sync_csv

QSO = "gaiadr4.qso_candidates"

# what each selection channel's column is likely to be called (DR3 names + patterns)
CHANNEL_PATTERNS = {
    "astrometry (CRF)": r"crf|astrometric_selection",
    "colour (DSC/OA)": r"classlabel|classprob_dsc|dsc_|_oa$",
    "variability (Vari-AGN)": r"vari_agn|vari_best_class|qso_variability|agn_membership",
    "redshift / other": r"redshift|host_galaxy",
}

q = ("SELECT column_name, datatype, description FROM TAP_SCHEMA.columns "
     f"WHERE table_name = '{QSO}'")
df = retry(lambda: sync_csv(q), "schema query", tries=3, wait=60)
df = df.sort_values("column_name")

with open("schema_dr4.txt", "w", encoding="utf-8") as f:
    for _, r in df.iterrows():
        f.write(f"{r.column_name}\t{r.datatype}\t{str(r.description)[:300]}\n")
emit(f"{len(df)} columns in {QSO}; full list in schema_dr4.txt")

with open("channels_dr4.txt", "w", encoding="utf-8") as f:
    for name, pat in CHANNEL_PATTERNS.items():
        hits = [c for c in df.column_name if re.search(pat, c, re.I)
                and not re.search(r"error|_err", c, re.I)]
        line = f"{name}: {', '.join(hits) if hits else 'NONE FOUND - check schema_dr4.txt'}"
        emit(line)
        f.write(line + "\n")
emit("Done. If a channel says NONE FOUND, read schema_dr4.txt and tell Claude the right column.")
