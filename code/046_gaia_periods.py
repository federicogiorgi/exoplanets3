# Step 046. Joined dips against Gaia orbits, two independent surveys: is Gaia's period one of the periods that the dips allow, more often than by luck?
# Luck: the same Gaia periods moved by 1 to 10% at random. Out: results/046_gaia_periods.tsv
import csv, glob, os, collections, numpy as np
TAG = ''.join('_' + s for s in os.environ.get('DIP_SECTORS', '').split(',') if s)                  # as in step 041
RES = 'results/'; L = {r['tic']: r for r in csv.DictReader(open(RES + f'044_labels{TAG}.tsv', encoding='utf8'), delimiter='\t')}; src = {}; orb = {}; pos = np.array([(float(r['ra']), float(r['dec'])) for r in L.values()]); tic = list(L); D = 'planet_data/raw/gaia_dr4_joined/'
for f in glob.glob(D + 'sources_*.csv'):
    for r in csv.DictReader(open(f)):
        d = np.hypot((pos[:, 0] - float(r['ra'])) * np.cos(np.radians(pos[:, 1])), pos[:, 1] - float(r['dec'])) * 3600; i = int(d.argmin())
        if d[i] < 4: src[r['source_id']] = tic[i]
for f in glob.glob(D + 'orbits_*.csv'):
    for r in csv.DictReader(open(f)):
        if r['source_id'] in src and r['period']: orb.setdefault(src[r['source_id']], []).append((float(r['period']), r['solution_type'], r['semi_amplitude_primary']))
rng = np.random.default_rng(46); out = []; luck = []
for t, q in orb.items():
    p = np.array([float(v) for v in L[t]['list'].split()]); hit = lambda P: bool((np.abs(P / p - 1) < .002).any()); g = [v for v in q if 5 <= v[0] <= 1000]
    if not g: continue
    b = min(g, key=lambda v: np.abs(v[0] / p - 1).min()); sh = 1 + rng.uniform(.01, .1, 400) * rng.choice([-1, 1], 400); lk = float(np.mean([any(hit(v[0] * s) for v in g) for s in sh])); luck.append(lk); out.append(dict(tic=t, label=L[t]['label'], size=L[t]['size'], gaia_period=b[0], solution=b[1], half_velocity=b[2], nearest_allowed=round(float(p[np.abs(b[0] / p - 1).argmin()]), 4), allowed=len(p), agrees=int(hit(b[0])), by_luck=round(lk, 3)))
w = csv.DictWriter(open(RES + f'046_gaia_periods{TAG}.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out); n = sum(r['agrees'] for r in out); print(f'{len(out)} joined stars with a Gaia orbit of 5 to 1,000 days: {n} agree with an allowed period ({100 * n / len(out):.0f}%), {sum(luck):.1f} expected by luck')
D3 = {t: int(L[t]['explained']) for t in L}      # the same, by the number of dips that one period explains, and for stars with one period left
for nm, k in (('two dips', lambda r: D3[r['tic']] == 2), ('three or more dips', lambda r: D3[r['tic']] >= 3), ('one period left', lambda r: r['allowed'] == 1)):
    q = [r for r in out if k(r)]; print(f'  {nm}: {sum(r["agrees"] for r in q)} of {len(q)} agree, {sum(r["by_luck"] for r in q):.1f} by luck') if q else None
