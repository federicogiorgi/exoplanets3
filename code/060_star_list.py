# Step 060. The stars to verify, the controls, and their Gaia surroundings (84 arcsec, positions only). Out: results/060_star_list.tsv, planet_data/raw/gaia_dr4_verify/
import csv, os, sys, time, uuid, hashlib, urllib.request, numpy as np
from concurrent.futures import ThreadPoolExecutor
RES = 'results/'; GD = 'planet_data/raw/gaia_dr4_verify/'; os.makedirs(GD, exist_ok=True); rd = lambda f: list(csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t'))
L = {r['tic']: r for r in rd('044_labels.tsv')}; FL = {r['tic']: r['first_look'] for r in rd('045_first_look.tsv')}; FIVE = ['278825347', '267803729', '2340085', '165630007', '27654301']; rng = np.random.default_rng(60); out = []
def add(t, group, most): r = L[t]; tm, sc = r['times'].split(), r['in_sectors'].split(); i = np.unique(np.round(np.linspace(0, len(tm) - 1, min(most, len(tm)))).astype(int)); out.append(dict(tic=t, group=group, ra=r['ra'], dec=r['dec'], tmag=r['tmag'], g_mag=r['g_mag'], hours=r['hours'], depth=r['depth'], crowding=r['crowding'], times=' '.join(tm[k] for k in i), sectors=' '.join(sc[k] for k in i)))
for t in FL: add(t, 'five' if t in FIVE else FL[t], 6 if t in FIVE or FL[t] == 'planet-like' else 4)
q = sorted(t for t, r in L.items() if r['known_kind'] == 'planet' and 'NASA' in r['known'] and float(r['depth']) < .02); [add(t, 'control planet', 3) for t in rng.choice(q, 45, replace=False)]
q = sorted(t for t, r in L.items() if r['known_kind'] == 'neighbour eclipsing' and float(r['depth']) < .02); print(len(q), 'joined stars with a known eclipsing neighbour'); [add(t, 'control neighbour', 3) for t in rng.choice(q, min(25, len(q)), replace=False)]
[add(t, 'gaia orbit', 4) for t, r in L.items() if r['label'] == 'double star likely' and r['reason'].startswith('Gaia orbit agrees')]      # the stars that only the rule on Gaia orbits made double (step 069)
for r in out:                        # sector 22 of the best star: its dip lies too close to the end of the data for the search (step 068)
    if r['tic'] == '233236594' and '1926.1455' not in r['times']: r['times'], r['sectors'] = '1926.1455 ' + r['times'], '22 ' + r['sectors']
w = csv.DictWriter(open(RES + '060_star_list.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out); print(len(out), 'stars,', sum(len(r['times'].split()) for r in out), 'dips')
def ask(name, query):
    f = f'{GD}{name}_{hashlib.md5(query.encode()).hexdigest()[:10]}.csv'
    if not os.path.exists(f):
        edge = uuid.uuid4().hex; body = ''.join(f'--{edge}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=query).items()) + f'--{edge}--\r\n'
        job = urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/async', data=body.encode(), headers={'Content-Type': 'multipart/form-data; boundary=' + edge}), timeout=100).geturl(); ph = ''
        while ph not in ('COMPLETED', 'ERROR', 'ABORTED'): time.sleep(2); ph = urllib.request.urlopen(job + '/phase', timeout=60).read().decode().strip()
        if ph != 'COMPLETED': raise RuntimeError(ph + urllib.request.urlopen(job + '/error', timeout=60).read().decode()[:300])
        open(f, 'wb').write(urllib.request.urlopen(job + '/results/result', timeout=100).read())
    return f
cone = lambda r, a: f"1=contains(point(g.ra, g.dec), circle({float(r['ra']):.6f}, {float(r['dec']):.6f}, {a}))"
B = [out[i:i + 15] for i in range(0, len(out), 15)]; jobs = [('around', 'select g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.phot_g_mean_mag, g.phot_rp_mean_mag, g.bp_rp, g.ruwe from gaiadr4.gaia_source as g where g.phot_g_mean_mag < 20 and (' + ' or '.join(cone(r, .0234) for r in b) + ')') for b in B]
def safe(j):
    for k in range(3):
        try: return ask(*j)
        except Exception as e: err = repr(e)[:200]; time.sleep(3)
    return 'FAILED ' + err
with ThreadPoolExecutor(8) as ex: r = list(ex.map(safe, jobs)); print(sum(not v.startswith('FAILED') for v in r), 'of', len(jobs), 'blocks answered', [v for v in r if v.startswith('FAILED')][:2])
