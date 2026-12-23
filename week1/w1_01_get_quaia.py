"""WEEK 1, STEP 1 - download the Gaia DR3 quasar catalogue Quaia (Storey-Fisher et al. 2024).

Quaia is our "old data" reference: two groups measured its dipole and disagreed, so
reproducing their numbers with OUR code is the first validity gate (G1 in the plan).
Downloads (~100 MB) into data/quaia/:
    quaia_G20.0.fits                        755,850 quasars, G < 20.0
    selection_function_NSIDE64_G20.0.fits   where Quaia is more/less complete (relative)
    selection_function_template_maps.zip    dust, star density, unWISE depth, ... templates
Source: Zenodo record 10403370 (v1.0.0).

Run:  python3 w1_01_get_quaia.py      (safe to re-run: finished files are skipped)
"""
import os
import time
import urllib.request
from safeio import emit, retry

RECORD = "https://zenodo.org/records/10403370/files"
FILES = [
    "quaia_G20.0.fits",
    "selection_function_NSIDE64_G20.0.fits",
    "selection_function_template_maps.zip",
]
OUT = os.path.join("data", "quaia")
os.makedirs(OUT, exist_ok=True)


def fetch(name):
    dest = os.path.join(OUT, name)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        emit(f"have {name} ({os.path.getsize(dest) / 1e6:.1f} MB), skipping")
        return
    tmp = dest + ".part"
    url = f"{RECORD}/{name}?download=1"
    emit(f"downloading {name} ...")
    t0 = time.time()
    with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    os.replace(tmp, dest)
    emit(f"  done: {os.path.getsize(dest) / 1e6:.1f} MB in {time.time() - t0:.0f} s")


for name in FILES:
    retry(lambda: fetch(name), f"download {name}", tries=5, wait=15)

zipped = os.path.join(OUT, "selection_function_template_maps.zip")
if os.path.exists(zipped):
    import zipfile
    with zipfile.ZipFile(zipped) as z:
        z.extractall(os.path.join(OUT, "templates"))
    emit("templates unpacked into data/quaia/templates/")
emit("Quaia ready.")
