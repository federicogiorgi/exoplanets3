"""Step 018. Gaia DR4 tables for Phase 2: the candidates' line widths and quality measures, comparison stars, and more features of the searched stars.

Jobs are followed on the archive's asynchronous service, three at a time. Safe to rerun: files that exist are kept.
"""
import pathlib, random, sys, time, urllib.request, uuid
from concurrent.futures import ThreadPoolExecutor

RAW = pathlib.Path("planet_data/raw/gaia_dr4_phase2")
JOBS = "https://gea.esac.esa.int/tap-server/tap/async"
BLOCK = 4000
RVS = ("r.source_id, r.grvs_mag, r.rv_nb_transits, r.rv_std_dev, r.rv_mean_of_errors, r.rv_amplitude_robust, r.rv_chisq_pvalue, r.rv_renormalised_gof, r.rv_time_duration, r.rv_skewness, r.fraction_double_lined, "
       "r.vbroad, r.vbroad_error, r.vbroad_is_valid, r.vbroad_nb_transits, r.vbroad_mean, r.vbroad_std_dev, r.vbroad_mad, r.vbroad_pc05, r.vbroad_pc95")
SOURCE = ("g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error, g.ruwe, g.teff, g.logg, g.mh, g.radial_velocity, "
          "g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.ipd_frac_odd_win")
CRITERIA = "select c.* from gaiadr4.nss_orbital_alternative_validation_criteria_{} as c join gaiadr4.gaia_exoplanet_candidates as x on x.source_id = c.source_id"
plain = {
    "criteria_k1_a0": CRITERIA.format("k1_a0"),
    "criteria_k1_a23": CRITERIA.format("k1_a23"),
    "criteria_k2_a0": CRITERIA.format("k2_a0"),
    "candidates_rvs": f"select {RVS}, {SOURCE} from gaiadr4.gaia_exoplanet_candidates as x join gaiadr4.gaia_source as g on g.source_id = x.source_id join gaiadr4.all_source_rvs as r on r.source_id = x.source_id",
    "candidates_source": f"select g.source_id, {SOURCE}, a.mass_flame, a.age_flame from gaiadr4.gaia_exoplanet_candidates as x join gaiadr4.gaia_source as g on g.source_id = x.source_id left join gaiadr4.ap_xp as a on a.source_id = g.source_id",
    # double stars with two sets of lines and orbits like those of the candidates: what a real pair looks like
    "sb2": f"select o.period, o.eccentricity, o.solution_type, o.subtype, {RVS}, {SOURCE} from gaiadr4.nss_two_body_orbit as o join gaiadr4.gaia_source as g on g.source_id = o.source_id "
           "join gaiadr4.all_source_rvs as r on r.source_id = o.source_id where (o.solution_type like '%SB2%' or o.subtype like '%SB2%') and o.period > 100",
}
# pairs whose two stars have a measured brightness ratio, on orbits like those of the candidates: the known answer for the line-width test
for i in range(12):
    plain[f"pairs_{i:02d}"] = (f"select m.combination_method, m.m1, m.m2, m.fluxratio, m.fluxratio_lower, m.fluxratio_upper, o.period, o.eccentricity, o.inclination, o.solution_type, {RVS}, {SOURCE} from gaiadr4.nss_masses as m "
                      "join gaiadr4.nss_two_body_orbit as o on o.source_id = m.source_id join gaiadr4.gaia_source as g on g.source_id = m.source_id join gaiadr4.all_source_rvs as r on r.source_id = m.source_id "
                      f"where m.source_id between {i * 1024 * 2 ** 49} and {(i + 1) * 1024 * 2 ** 49 - 1} and m.fluxratio > 0.2 and o.period between 300 and 2500 and r.grvs_mag < 11 and r.vbroad_nb_transits > 7")
# comparison stars: all those near and bright enough for a valid line width, in 600 of the 12,288 equal patches of the sky, drawn at random
PATCH = 2 ** 49
patches = sorted(random.Random(1).sample(range(12288), 600))
for i in range(30):
    sky = " or ".join(f"g.source_id between {p * PATCH} and {(p + 1) * PATCH - 1}" for p in patches[i * 20:(i + 1) * 20])
    plain[f"control_{i:02d}"] = (f"select {RVS}, {SOURCE} from gaiadr4.gaia_source as g join gaiadr4.all_source_rvs as r on r.source_id = g.source_id "
                                 f"where ({sky}) and g.parallax > 2 and g.grvs_mag < 11.2 and r.vbroad_nb_transits > 7")


def ask(query):
    edge, fields = uuid.uuid4().hex, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query}
    body = "".join(f'--{edge}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in fields.items())
    request = urllib.request.Request(JOBS, data=(body + f"--{edge}--\r\n").encode(), headers={"Content-Type": "multipart/form-data; boundary=" + edge})
    with urllib.request.urlopen(request, timeout=100) as reply:
        job = reply.geturl()
    for _ in range(300):
        time.sleep(2)
        with urllib.request.urlopen(job + "/phase", timeout=60) as reply:
            phase = reply.read().decode().strip()
        if phase == "COMPLETED":
            with urllib.request.urlopen(job + "/results/result", timeout=300) as reply:
                return reply.read()
        if phase in ("ERROR", "ABORTED"):
            with urllib.request.urlopen(job + "/error", timeout=60) as reply:
                raise RuntimeError(phase + " " + reply.read().decode(errors="ignore")[-400:])
    raise RuntimeError("no answer in time")


def fetch(item):
    name, query = item
    out = RAW / f"{name}.csv"
    for attempt in range(3):
        if out.exists():
            break
        try:
            start = time.time(); data = ask(query)
            if b"," not in data[:200] or data.startswith(b"<"):
                raise RuntimeError("unusable answer")
            out.write_bytes(data)
            print(f"{name}: {data.count(b'\n') - 1} rows, {time.time() - start:.0f} s", flush=True)
        except Exception as error:
            print(name, "attempt", attempt + 1, " ".join(str(error).split())[-160:], flush=True); time.sleep(8)
    return out.exists()


RAW.mkdir(exist_ok=True)
work = list(plain.items())
listing = RAW / "searched_ids.txt"
if listing.exists():
    ids = sorted(listing.read_text().split(), key=int)
    # identifiers written into the request: the archive then goes straight to each star; uploaded lists exceed its limit of 60 seconds
    query = "select source_id, mass_flame, age_flame, age_flame_lower, age_flame_upper, evolstage_flame from gaiadr4.ap_xp where source_id in ({})"
    first = [w for w in work if not w[0].startswith("control")]
    second = [(f"searched_{i // BLOCK:03d}", query.format(",".join(ids[i:i + BLOCK]))) for i in range(0, len(ids), BLOCK)]
    third = [w for w in work if w[0].startswith("control")]
    work = first + [w for k in range(max(len(second), len(third))) for w in second[k:k + 1] + third[k:k + 1]]      # taken in turns, so both advance
with ThreadPoolExecutor(3) as pool:
    done = list(pool.map(fetch, work))
print("missing:", [w[0] for w, ok in zip(work, done) if not ok])
sys.exit(not all(done))
