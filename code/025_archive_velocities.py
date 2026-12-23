"""Step 025. Archived precise velocities of the Gaia candidates, one file per star, from the VizieR tables of the surveys (mirror at Harvard)."""
import csv, pathlib, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

DIR = pathlib.Path("planet_data/raw/velocities"); (DIR / "series").mkdir(exist_ok=True)
URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
TABLES = {"HARPS": ("J/A+A/683/A125/table4", "Target", "BJD,DRVmlcnzp,e_DRVmlcnzp"), "HARPS (2020)": ("J/A+A/636/A74/rvbank", "Name", "BJD,DRVmlcnzp,e_DRVmlcnzp"),
          "HIRES": ("J/AJ/153/208/table1", "Name", "BJD,RV,e_RV"), "CLS": ("J/ApJS/255/8/table6", "CPS", "BJD,RVel,e_RVel,Inst"), "Lick": ("J/ApJS/210/5/table2", "Name", "JD,RVel,e_RVel")}


def fetch(item):
    archive, name = item
    out = DIR / "series" / f"{archive.split()[0]}{'2020' if '2020' in archive else ''}__{name.replace(' ', '_').replace('/', '_')}.tsv"
    table, column, columns = TABLES[archive]
    query = urllib.parse.urlencode([("-source", table), (column, "=" + name), ("-out", columns), ("-out.max", "unlimited")])
    for attempt in range(3):
        if out.exists():
            break
        try:
            with urllib.request.urlopen(URL + query, timeout=60) as reply:
                text = reply.read().decode("utf8", "replace")
            rows = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
            out.write_text("\n".join([rows[0]] + rows[3:]) + "\n" if len(rows) > 3 else "\n", encoding="utf8")
        except Exception as error:
            print(out.name, attempt + 1, str(error)[:100], flush=True); time.sleep(4)
    return archive, name, sum(1 for _ in open(out, encoding="utf8")) - 1 if out.exists() else -1


with open(DIR / "matches.tsv", newline="", encoding="utf8") as handle:
    stars = sorted({(r["archive"], r["name"]) for r in csv.DictReader(handle, delimiter="\t")})
with ThreadPoolExecutor(6) as pool:
    done = list(pool.map(fetch, stars))
for archive in TABLES:
    got = [n for a, _, n in done if a == archive]
    print(archive, "stars", len(got), "empty", sum(n == 0 for n in got), "failed", sum(n < 0 for n in got), "velocities", sum(max(n, 0) for n in got))
sys.exit(any(n < 0 for _, _, n in done))
