"""Step 012. Gaia DR4 parameters for every star with a confirmed planet or a public candidate that has a Gaia DR3 identifier.

Identifiers are uploaded in blocks and followed from release 3 to release 4 with the archive's own table of neighbours.
"""
import csv, pathlib, sys, time, urllib.parse, urllib.request, uuid
from concurrent.futures import ThreadPoolExecutor

RAW = pathlib.Path("planet_data/raw")
OUT = RAW / "gaia_dr4_hosts"
JOBS = "https://gea.esac.esa.int/tap-server/tap/async"
QUERY = ("select u.dr3, n.source_id as dr4_source_id, n.angular_distance, n.magnitude_difference, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.radial_velocity, "
         "g.phot_g_mean_mag, g.bp_rp, g.teff, g.logg, g.mh, g.ruwe from tap_upload.stars as u join gaiadr4.dr3_neighbourhood as n on n.dr3_source_id = u.dr3 "
         "join gaiadr4.gaia_source as g on g.source_id = n.source_id")
BLOCK = 1500


def ask(ids):
    table = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="stars"><FIELD name="dr3" datatype="long"/><DATA><TABLEDATA>'
             + "".join(f"<TR><TD>{i}</TD></TR>" for i in ids) + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
    edge = uuid.uuid4().hex
    fields = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": QUERY, "UPLOAD": "stars,param:up"}
    body = "".join(f'--{edge}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in fields.items())
    body += f'--{edge}\r\nContent-Disposition: form-data; name="up"; filename="up.vot"\r\nContent-Type: application/x-votable+xml\r\n\r\n{table}\r\n--{edge}--\r\n'
    request = urllib.request.Request(JOBS, data=body.encode(), headers={"Content-Type": "multipart/form-data; boundary=" + edge})
    with urllib.request.urlopen(request, timeout=100) as reply:
        job = reply.geturl()
    for _ in range(80):
        time.sleep(4)
        with urllib.request.urlopen(job + "/phase", timeout=60) as reply:
            phase = reply.read().decode().strip()
        if phase == "COMPLETED":
            with urllib.request.urlopen(job + "/results/result", timeout=120) as reply:
                return reply.read()
        if phase in ("ERROR", "ABORTED"):
            with urllib.request.urlopen(job + "/error", timeout=60) as reply:
                raise RuntimeError(phase + " " + reply.read().decode(errors="ignore")[-300:])
    raise RuntimeError("no answer in time")


OUT.mkdir(exist_ok=True)
with open(RAW / "nasa_stellarhosts/stellarhosts.csv", newline="", encoding="utf8") as handle:
    ids = sorted({r["gaia_dr3_id"].split()[-1] for r in csv.DictReader(handle) if r["gaia_dr3_id"].strip()})


def fetch(number):
    out, block = OUT / f"block_{number // BLOCK:02d}.csv", ids[number:number + BLOCK]
    for attempt in range(4):
        if out.exists():
            break
        try:
            start = time.time(); data = ask(block)
            if not data.startswith(b"dr3"):
                raise RuntimeError("unusable answer")
            out.write_bytes(data); got = {line.split(b",")[0] for line in data.splitlines()[1:]}
            print(f"{out.name}: {len(block)} identifiers sent, {len(got)} followed, {time.time() - start:.0f} s", flush=True)
        except Exception as error:
            print(out.name, "attempt", attempt + 1, error, flush=True); time.sleep(8)
    return out.exists()


with ThreadPoolExecutor(3) as pool:
    done = list(pool.map(fetch, range(0, len(ids), BLOCK)))
print(len(ids), "identifiers; blocks missing:", done.count(False))
sys.exit(not all(done))
