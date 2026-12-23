"""Step 024. Line widths and velocities passage by passage, for the flagged candidates and for as many quiet ones of Gaia's gold sample.

If the lines of a pair separate and merge, the width follows the orbit. Step 025 looks for that.
"""
import csv, gzip, pathlib, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

OUT = pathlib.Path("planet_data/raw/gaia_dr4_passages")
URL = "https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA"
OUT.mkdir(exist_ok=True)
with gzip.open("data/020_line_width.tsv.gz", "rt", encoding="utf8", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
best = [r for r in rows if "gold" in r["kind"] or "above 0.5" in r["kind"] or "rejected" in r["kind"]]
flagged = [r["source_id"] for r in best if r["verdict"] in ("width varies", "velocity varies")]
quiet = [r["source_id"] for r in sorted(best, key=lambda r: float(r["dist_pc"] or 1e9)) if r["verdict"] == "quiet" and "gold" in r["kind"]][:len(flagged)]


def fetch(star):
    out = OUT / f"{star}.csv"
    for attempt in range(3):
        if out.exists():
            return True
        try:
            with urllib.request.urlopen(URL.format(star), timeout=90) as reply:
                data = reply.read()
            if data.startswith(b"solution_id"):
                out.write_bytes(data)
        except Exception as error:
            print(star, "attempt", attempt + 1, str(error)[:100], flush=True); time.sleep(5)
    return out.exists()


with ThreadPoolExecutor(4) as pool:
    done = list(pool.map(fetch, flagged + quiet))
print(f"flagged {len(flagged)}, quiet {len(quiet)}, received {sum(done)}")
sys.exit(not all(done))
