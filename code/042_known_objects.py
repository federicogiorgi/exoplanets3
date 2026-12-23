# Step 042. One table of everything already known: planets, candidates, false positives, published dip candidates, eclipsing stars, Gaia candidates.
# Out: planet_data/processed/known_objects.tsv
import csv, glob, re, collections, numpy as np
R = 'planet_data/raw/'; A = R + 'known_lists/arxiv/'; out = []; F = lambda v: float(v) if v not in (None, '') else np.nan
def add(kind, source, name, tic='', ra=np.nan, dec=np.nan, period=np.nan, epoch=np.nan, depth=np.nan, note=''): out.append((kind, source, name, str(tic), ra, dec, period, epoch, depth, note))
def table(f, sep=','): return csv.DictReader((l for l in open(f, encoding='utf8', errors='replace') if l[0] != '#'), delimiter=sep)
for r in table(R + 'nasa_toi/toi.csv'): add({'CP': 'planet', 'KP': 'planet', 'PC': 'candidate', 'APC': 'candidate', 'FP': 'false positive', 'FA': 'false positive'}.get(r['tfopwg_disp'], 'candidate'), 'TOI', 'TOI-' + r['toidisplay'].replace('TOI-', ''), r['tid'], F(r['ra']), F(r['dec']), F(r['pl_orbper']), F(r['pl_tranmid']), F(r['pl_trandep']) / 1e6, r['tfopwg_disp'])
for r in table(R + 'nasa_pscomppars/pscomppars.csv'): add('planet', 'NASA', r['pl_name'], (r.get('tic_id') or '').replace('TIC', '').strip(), F(r['ra']), F(r['dec']), F(r.get('pl_orbper')), F(r.get('pl_tranmid')))
for r in table(R + 'exoplanet_eu/exoplanet.eu_catalog.csv'):
    try: add('planet' if r.get('planet_status', 'Confirmed') == 'Confirmed' else 'candidate', 'exoplanet.eu', r['name'], '', F(r['ra']), F(r['dec']), F(r['orbital_period']))
    except ValueError: pass
for r in table(R + 'nasa_koi/koi_cumulative.csv'): add({'CONFIRMED': 'planet', 'CANDIDATE': 'candidate'}.get(r['koi_disposition'], 'false positive'), 'Kepler', r['kepoi_name'], '', F(r['ra']), F(r['dec']), F(r['koi_period']), np.nan, F(r.get('koi_depth')) / 1e6)
for r in table(R + 'known_lists/exofop_ctoi.csv'): add('candidate', 'CTOI', 'CTOI-' + r['CTOI'], r['TIC ID'], F(r['RA']), F(r['Dec']), F(r['Period (days)']) or np.nan, F(r['Transit Epoch (BJD)']), F(r['Depth ppm']) / 1e6)
for f in ('periodictransitcandidatepart1', 'periodictransitcandidatepart2', 'singletransitercandidatepart1d', 'singletransitercandidatepart2d'):
    for r in table(f'{A}2502.07542/candidates/{f}.csv'): add('candidate', 'Salinas 2025', ('single ' if 'single' in f else 'periodic ') + r['TICID'], r['TICID'], F(r['RA']), F(r['DEC']), F(r.get('orbitalperiod')), F(r['epoch']) + 2457000, F(r['tdepth']) / 1e6)
for f in ('single', 'multi_transit', 'multi_planet'):
    for r in table(f'{A}2610.24882/data/candidates_{f}.csv'): add('candidate', 'arXiv:2610.24882', f'{f} {r["tic_id"]}', r['tic_id'], np.nan, np.nan, F(r.get('period')), F(r['t0_pred']) + 2457000, F(r['depth_pred']) / 1e6)
for r in table(A + '2611.03019/anc/table2_full.csv'): add('candidate', 'arXiv:2611.03019', 'TOI-' + r['TOI'], r['TIC'], np.nan, np.nan, F(r['P_best_A_d']), np.nan, np.nan, r['Catalogue_type'] + ' ' + r['State'])
t = open(A + '2310.17268/3.Results/table_1.tex', encoding='utf8').read()
for m in re.finditer(r'\}\{(\d+)\}\s*&\s*([^&]*?)\s*&\s*([-\d.]+)\s*&\s*([-\d.]+)', t): add('candidate', 'Hawthorn 2024', 'duotransit ' + m[1], m[1], float(m[3]), float(m[4]))
L = [l.rstrip('\n').split('\t') for l in open(R + 'known_lists/tess_eb.tsv', encoding='utf8') if l[0] != '#' and l.strip()]; h = L[0]
for r in L[3:]: r = dict(zip(h, r)); add('eclipsing', 'TESS EB', 'TESS-EB ' + r['TIC'].strip().lstrip('0'), r['TIC'].strip().lstrip('0'), F(r['RAJ2000'].strip()), F(r['DEJ2000'].strip()), F(r['Per'].strip()), F(r['BJD0'].strip()) + 2457000)
try:
    for r in table(R + 'known_lists/vsx_eclipsing.tsv', '\t'): add('eclipsing', 'VSX', r['Name'], '', F(r['ra']), F(r['dec']), F(r['period']), F(r['epoch']), np.nan, r['Type'])
except FileNotFoundError: print('VSX not there yet')
cand = {r['source_id']: r for r in table(R + 'gaia_dr4/gaia_exoplanet_candidates.csv')}
for r in table(R + 'gaia_dr4/gaia_cand_source.csv'): q = cand.get(r['source_id'], {}); add('gaia candidate', 'Gaia DR4', q.get('gaia_candidate_id') or r['source_id'], '', F(r['ra']), F(r['dec']), np.nan, np.nan, np.nan, q.get('solution_type', ''))
with open('planet_data/processed/known_objects.tsv', 'w', encoding='utf8', newline='') as g: w = csv.writer(g, delimiter='\t'); w.writerow(['kind', 'source', 'name', 'tic', 'ra', 'dec', 'period', 'epoch', 'depth', 'note']); w.writerows(out)
bad = collections.Counter(r[1] for r in out if not np.isfinite(r[4]) and not r[3]); print('rows with neither position nor TIC number:', dict(bad))
print(len(out), dict(collections.Counter(r[1] for r in out)))
