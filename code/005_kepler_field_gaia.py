"""Step 005. Gaia DR4 parameters for every dwarf star in the Kepler field, hosts and non-hosts alike.

One source of temperatures, gravities and metallicities for all stars, so that stellar features
cannot reveal which stars were followed up. The archive cuts answers at 50,000 rows without
warning, so the field is taken in groups of sky pixels, and the rows of each pixel are checked against
a separate count. Safe to rerun: finished groups are kept.
"""
import csv, pathlib, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

OUT = pathlib.Path("planet_data/raw/gaia_dr4_kepler_field")
HOSTS = pathlib.Path("planet_data/raw/nasa_stellarhosts/stellarhosts.csv")
JOBS = "https://gea.esac.esa.int/tap-server/tap/async"
CUTS = "phot_g_mean_mag < 16.3 and logg > 3.9 and teff between 3000 and 7000"
COLUMNS = "source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,teff,logg,mh,ruwe"
PIXEL = 4 ** 7 * 2 ** 35   # a Gaia identifier divided by this gives the sky pixel (HEALPix level 5, 3.4 square degrees)
GROUP = 2                  # pixels per request, to stay below the limit


def ask(query):
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query}).encode()
    with urllib.request.urlopen(urllib.request.Request(JOBS, data=body), timeout=60) as reply:
        job = reply.geturl()
    for _ in range(80):
        time.sleep(3)
        with urllib.request.urlopen(job + "/phase", timeout=60) as reply:
            phase = reply.read().decode().strip()
        if phase == "COMPLETED":
            with urllib.request.urlopen(job + "/results/result", timeout=120) as reply:
                return reply.read()
        if phase in ("ERROR", "ABORTED"):
            break
    raise RuntimeError("job " + phase)


def where(pixels):
    ranges = " or ".join(f"source_id between {p * PIXEL} and {(p + 1) * PIXEL - 1}" for p in pixels)
    return f"from gaiadr4.gaia_source where ({ranges}) and {CUTS}"


def kepler_pixels():
    """Sky pixels that hold at least one known planet host in the Kepler field."""
    found = set()
    with open(HOSTS, newline="", encoding="utf8") as handle:
        for star in csv.DictReader(handle):
            name = star["gaia_dr3_id"].split()
            if name and star["ra"] and star["dec"] and 279 < float(star["ra"]) < 302 and 36 < float(star["dec"]) < 53:
                found.add(int(name[-1]) // PIXEL)
    return sorted(found)


def fetch(pixels):
    out = OUT / f"pixels_{pixels[0]}_{pixels[-1]}.csv"
    if not out.exists():
        for attempt in range(3):
            try:
                data = ask(f"select {COLUMNS} {where(pixels)}")
                if data.count(b"\n") - 1 >= 50000:
                    raise RuntimeError("answer cut at the limit, use a smaller GROUP")
                out.write_bytes(data); break
            except Exception as exc:
                print(out.name, "attempt", attempt + 1, exc); time.sleep(5)
    if not out.exists():
        return {}
    with open(out, newline="") as handle:
        got = {}
        for star in csv.DictReader(handle):
            p = int(star["source_id"]) // PIXEL; got[p] = got.get(p, 0) + 1
    return got


OUT.mkdir(parents=True, exist_ok=True)
pixels = kepler_pixels(); groups = [pixels[i:i + GROUP] for i in range(0, len(pixels), GROUP)]
with ThreadPoolExecutor(3) as pool:
    count = pool.submit(ask, f"select floor(source_id / {PIXEL}) as pixel, count(*) as n {where(pixels)} group by pixel")
    got = {}
    for part in pool.map(fetch, groups):
        got.update(part)
expected = {int(float(r["pixel"])): int(r["n"]) for r in csv.DictReader(count.result().decode().splitlines())}
bad = [p for p in pixels if got.get(p, 0) != expected.get(p, 0)]
print(len(pixels), "pixels;", sum(got.values()), "stars received,", sum(expected.values()), "expected; pixels that differ:", bad)
sys.exit(bool(bad))
