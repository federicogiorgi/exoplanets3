"""Step 009. Gaia DR4 parameters for every dwarf star in the K2 fields, hosts and non-hosts alike.

Same source and same cuts as step 005 for Kepler. The sky pixels are those that hold at least one star of the K2
star list (Hardegree-Ullman 2020). Stars per pixel are counted first; requests are then sized to stay below the
50,000 rows at which the archive cuts answers, and every pixel is checked against its count. Safe to rerun.
"""
import csv, importlib.util, json, pathlib, sys, time
from concurrent.futures import ThreadPoolExecutor

spec = importlib.util.spec_from_loader("kepler", loader=None)
kepler = importlib.util.module_from_spec(spec)
source = (pathlib.Path(__file__).parent / "005_kepler_field_gaia.py").read_text(encoding="utf8")
exec(source.split("OUT.mkdir(")[0], kepler.__dict__)          # the functions of step 005, without running it
ask, PIXEL, CUTS, COLUMNS = kepler.ask, kepler.PIXEL, kepler.CUTS, kepler.COLUMNS

RAW = pathlib.Path("planet_data/raw/k2")
OUT = pathlib.Path("planet_data/raw/gaia_dr4_k2_fields")
TARGET = 40000            # planned rows per request
SLOTS = 3


def where(pixels):
    """Neighbouring pixels are joined into one range of identifiers."""
    ranges, start = [], pixels[0]
    for a, b in zip(pixels, pixels[1:] + [None]):
        if b != a + 1:
            ranges.append(f"source_id between {start * PIXEL} and {(a + 1) * PIXEL - 1}"); start = b
    return f"from gaiadr4.gaia_source where ({' or '.join(ranges)}) and {CUTS}"


def patient(query, label):
    for attempt in range(5):
        try:
            return ask(query)
        except Exception as error:
            print(f"{label}, attempt {attempt + 1}: {error}", flush=True); time.sleep(6 * (attempt + 1))
    raise RuntimeError(label + " failed")


def count(pixels):
    answer = patient(f"select floor(source_id / {PIXEL}) as pixel, count(*) as n {where(pixels)} group by pixel", f"count from {pixels[0]}")
    return {int(float(r["pixel"])): int(r["n"]) for r in csv.DictReader(answer.decode().splitlines())}


def fetch(pixels):
    out = OUT / f"pixels_{pixels[0]}_{pixels[-1]}_{len(pixels)}.csv"
    start = time.time()
    if not out.exists():
        data = patient(f"select {COLUMNS} {where(pixels)}", out.name)
        if data.count(b"\n") - 1 >= 50000:
            raise RuntimeError(out.name + ": answer cut at the limit")
        out.write_bytes(data)
    got = {}
    with open(out, newline="") as handle:
        for star in csv.DictReader(handle):
            p = int(star["source_id"]) // PIXEL; got[p] = got.get(p, 0) + 1
    print(f"{out.name}: {sum(got.values())} stars, {time.time() - start:.0f} s", flush=True)
    return got


OUT.mkdir(exist_ok=True)
found = set()
with open(RAW / "hardegree2020_stars.tsv", encoding="utf8") as handle:
    for line in handle:
        cells = line.split("\t")
        if len(cells) > 3 and cells[2].strip().isdigit():
            found.add(int(cells[2]) // PIXEL)
pixels = sorted(found); saved = OUT / "expected_counts.json"
with ThreadPoolExecutor(SLOTS) as pool:
    if saved.exists():
        expected = {int(k): v for k, v in json.loads(saved.read_text()).items()}
    else:
        expected = {}
        for part in pool.map(count, [pixels[i:i + 150] for i in range(0, len(pixels), 150)]):
            expected.update(part)
        saved.write_text(json.dumps(expected))
    print(f"{len(pixels)} pixels, {sum(expected.values())} dwarfs expected, largest pixel {max(expected.values())}", flush=True)
    groups, size = [[]], 0
    for p in pixels:
        n = expected.get(p, 0)
        if groups[-1] and size + n > TARGET:
            groups.append([]); size = 0
        groups[-1].append(p); size += n
    got = {}
    for part in pool.map(fetch, groups):
        got.update(part)
bad = [p for p in pixels if got.get(p, 0) != expected.get(p, 0)]
print(f"{len(groups)} requests; {sum(got.values())} stars received, {sum(expected.values())} expected; pixels that differ: {bad}")
sys.exit(bool(bad))
