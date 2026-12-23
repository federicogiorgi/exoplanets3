"""Step 001. Download the public catalogues of known planets, planet candidates and searched stars.

Sources: NASA Exoplanet Archive (TAP), Extrasolar Planets Encyclopaedia, Gaia DR4 archive (TAP).
Each table is written to its own folder under RAW. A manifest with date, size, row count,
SHA-256 and query is written to results/001_manifest.tsv. Standard library only.

Usage: python 001_download_known.py [--only NAME ...] [--raw FOLDER]
"""
import argparse, contextlib, csv, datetime, hashlib, os, pathlib, re, sys, threading, time
import urllib.error
import urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = pathlib.Path("planet_data/raw")
NASA = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"

PS_COLS = ("pl_name,hostname,default_flag,soltype,pl_controv_flag,discoverymethod,disc_year,disc_facility,"
           "disc_telescope,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbsmax,pl_rade,pl_radeerr1,pl_radeerr2,"
           "pl_bmasse,pl_bmasseerr1,pl_bmasseerr2,pl_bmassprov,pl_orbeccen,pl_insol,pl_eqt,ttv_flag,pl_refname,"
           "rowupdate,releasedate")
HOST_COLS = ("sy_name,hostname,gaia_dr3_id,tic_id,hip_name,st_refname,sy_snum,sy_pnum,st_teff,st_tefferr1,"
             "st_tefferr2,st_logg,st_met,st_meterr1,st_meterr2,st_metratio,st_mass,st_rad,st_lum,st_age,st_rotp,"
             "ra,dec,sy_dist,sy_plx,sy_pmra,sy_pmdec,st_radv")
KS_COLS = ("kepid,ra,dec,teff,logg,feh,mass,radius,dens,kepmag,dist,nconfp,nkoi,ntce,dutycycle,dataspan,"
           "rrmscdpp03p0,rrmscdpp06p0,rrmscdpp12p0,teff_prov,logg_prov,feh_prov")
G_COLS = ("source_id,ra,dec,l,b,parallax,parallax_error,pmra,pmdec,radial_velocity,radial_velocity_error,"
          "phot_g_mean_mag,bp_rp,grvs_mag,ruwe,ag,ebpminrp,teff,logg,mh,distance_gspphot,visibility_periods_used")
RV_COLS = ("source_id,rv_nb_transits,rv_std_dev,rv_mean_of_errors,rv_amplitude_robust,rv_chisq_pvalue,"
           "rv_renormalised_gof,rv_time_duration,fraction_double_lined,rv_assumed_sb2,vbroad,grvs_mag,rv_template_logg,rv_template_teff")
ORB_COLS = ("source_id,solution_type,subtype,period,period_error,eccentricity,eccentricity_error,inclination,"
            "semi_major_axis,semi_major_axis_error,significance,gof,parallax,semi_amplitude_primary,flags")
MASS_COLS = ("source_id,combination_method,flag,m1,m1_ref,m2,m2_lower,m2_upper,fluxratio,"
             "exoplanet_candidate_hrd_proba,lowmass_candidate_hrd_proba")


def gaia_for_candidates(cols, table):
    picked = ",".join("t." + c for c in cols.split(","))
    return (f"select distinct {picked} from gaiadr4.{table} t "
            "join gaiadr4.gaia_exoplanet_candidates c on c.source_id=t.source_id")


# name: (folder, service, query)
TABLES = {
    "pscomppars":        ("nasa_pscomppars", NASA, "select * from pscomppars"),
    "ps":                ("nasa_ps", NASA, f"select {PS_COLS} from ps"),
    "stellarhosts":      ("nasa_stellarhosts", NASA, f"select {HOST_COLS} from stellarhosts"),
    "toi":               ("nasa_toi", NASA, "select * from toi"),
    "koi_cumulative":    ("nasa_koi", NASA, "select * from cumulative"),
    # the planet list made by a program alone (Robovetter), the one whose completeness is known; steps 004, 007 and 019 use it
    "koi_dr25_auto":     ("nasa_koi_dr25_auto", NASA, "select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_score,koi_period,koi_ror,koi_prad,koi_model_snr from q1_q17_dr25_koi"),
    "kepler_dr25_stars": ("nasa_kepler_stellar", NASA, f"select {KS_COLS} from Q1_Q17_DR25_KS"),
    "exoplanet_eu":      ("exoplanet_eu", None, "https://exoplanet.eu/catalog/csv/"),
    "gaia_candidates":   ("gaia_dr4", GAIA, "select * from gaiadr4.gaia_exoplanet_candidates"),
    "gaia_cand_source":  ("gaia_dr4", GAIA, gaia_for_candidates(G_COLS, "gaia_source")),
    "gaia_cand_rvs":     ("gaia_dr4", GAIA, gaia_for_candidates(RV_COLS, "all_source_rvs")),
    "gaia_cand_orbits":  ("gaia_dr4", GAIA, gaia_for_candidates(ORB_COLS, "nss_two_body_orbit")),
    # comparison stars: a random draw of nearby bright stars, whatever their companions
    "gaia_control_rvs":  ("gaia_dr4", GAIA, f"select {RV_COLS} from "
                          "gaiadr4.all_source_rvs where random_index_as < 3000000 and grvs_mag < 12.5"),
    "gaia_cand_masses":  ("gaia_dr4", GAIA, gaia_for_candidates(MASS_COLS, "nss_masses")),
}


def request(service, query):
    if service is None:
        return urllib.request.Request(query, headers={"User-Agent": "catalogue-download/1.0"})
    if service == NASA:
        body = {"query": query, "format": "csv"}
    else:
        body = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}
    return urllib.request.Request(service, data=urllib.parse.urlencode(body).encode(),
                                  headers={"User-Agent": "catalogue-download/1.0"})


GAIA_SLOTS = threading.Semaphore(2)  # the Gaia archive refuses more simultaneous queries


def fetch(name, raw):
    folder, service, query = TABLES[name]
    out = raw / folder / f"{name}.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    error = ""
    for attempt in range(3):
        try:
            slot = GAIA_SLOTS if service == GAIA else contextlib.nullcontext()
            with slot, urllib.request.urlopen(request(service, query), timeout=120) as reply:
                data = reply.read()
            head = data[:300].lower()
            if b"<html" in head or b"<votable" in head or b"error" in head[:20]:
                raise RuntimeError("the service answered with an error page: " + data[:200].decode("utf8", "replace"))
            expected = None
            if service == GAIA:  # this service can cut a long answer without warning: compare with a separate count
                with GAIA_SLOTS, urllib.request.urlopen(request(GAIA, f"select count(*) as n from ({query}) q"), timeout=120) as reply:
                    expected = int(reply.read().split()[-1])
            part = out.with_suffix(".part")
            part.write_bytes(data)
            with open(part, newline="", encoding="utf8", errors="replace") as handle:
                rows = sum(1 for _ in csv.reader(handle)) - 1
            if expected is not None and rows != expected:
                raise RuntimeError(f"incomplete answer: {rows} rows received, {expected} expected")
            os.replace(part, out)
            stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
            return [name, "ok", stamp, rows, len(data), hashlib.sha256(data).hexdigest(), out.as_posix(), query]
        except Exception as exc:  # network and service errors are retried, then reported
            detail = exc.read().decode("utf8", "replace") if isinstance(exc, urllib.error.HTTPError) else ""
            error = f"{type(exc).__name__}: {exc} {re.sub('<[^>]*>', ' ', detail)}"[:600].replace("\n", " ").replace("\t", " ")
            time.sleep(4)
    return [name, "FAILED " + error, "", "", "", "", out.as_posix(), query]


def main():
    csv.field_size_limit(10**8)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="*", choices=list(TABLES))
    parser.add_argument("--raw", type=pathlib.Path, default=RAW)
    args = parser.parse_args()
    names = args.only or list(TABLES)
    with ThreadPoolExecutor(6) as pool:
        rows = list(pool.map(lambda n: fetch(n, args.raw), names))
    manifest = ROOT / "results" / "001_manifest.tsv"
    old = {}
    if manifest.exists():
        with open(manifest, encoding="utf8") as handle:
            for line in list(csv.reader(handle, delimiter="\t"))[1:]:
                old[line[0]] = line
    for row in rows:
        if row[1] == "ok" or row[0] not in old:
            old[row[0]] = row
        print(row[0], row[1], row[3], "rows", row[4], "bytes")
    with open(manifest, "w", newline="", encoding="utf8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["table", "status", "retrieved_utc", "rows", "bytes", "sha256", "file", "query"])
        writer.writerows(old[n] for n in TABLES if n in old)
    return 0 if all(r[1] == "ok" for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
