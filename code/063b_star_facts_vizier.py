# Step 063b. Properties of the open stars from the TESS input catalogue (TIC 8.2), Gaia DR3 (astrophysical parameters) and published spectral types (Skiff), asked by position at the Harvard mirror of VizieR (the main site was offline on 24 Dec 2026).
# Out: planet_data/raw/gaia_dr4_verify/vizier_stars.json (one answer per star)
import csv, json, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
L = [r for r in csv.DictReader(open('results/060_star_list.tsv'), delimiter='\t') if not r['group'].startswith('control')]
def ask(r):
    q = urllib.parse.urlencode({'-source': 'IV/39/tic82,I/355/paramp,B/mk/mktypes', '-out.max': 50, '-c': f"{r['ra']} {float(r['dec']):+.6f}", '-c.rs': 15, '-out.all': 1})
    for a in range(4):
        try: x = urllib.request.urlopen('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?' + q, timeout=40).read().decode('utf8', 'replace'); break
        except Exception as e: x = None; time.sleep(1 + a)
    if x is None: return r['tic'], None
    out = {}; name = None; head = None
    for l in x.split('\n'):
        if l.startswith('#RESOURCE') or l.startswith('#Table'): name = l.split('\t')[1].split(':')[0] if l.startswith('#Table') and '\t' in l else name; head = None
        elif l.startswith('#') or not l.strip(): continue
        elif head is None: head = l.split('\t'); skip = 2
        elif skip: skip -= 1
        else: out.setdefault(name, []).append({k: v.strip() for k, v in zip(head, l.split('\t')) if v.strip()})
    return r['tic'], out
T = time.time()
with ThreadPoolExecutor(12) as ex: A = dict(ex.map(ask, L))
json.dump(A, open('planet_data/raw/gaia_dr4_verify/vizier_stars.json', 'w')); print(len(A), 'stars asked,', sum(v is None for v in A.values()), 'without answer,', round(time.time() - T), 's'); import collections; print(collections.Counter(k for v in A.values() if v for k in v))
