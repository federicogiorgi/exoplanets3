# Step 034. Join one dip of sector 14 with one dip of sector 40 of the same star: same depth, same length, and an orbit that no gap-free stretch contradicts.
# Chance: dips of sector 14 joined with sector 40 of another star of the same chips and similar brightness. Usage: 034_link_dips.py <tune | test>
# Out: results/034_links_<part>.tsv
import csv, os, sys, importlib.util, numpy as np
def mod(n, p): sp = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
C = mod('c', 'code/032_check_dips.py'); SRC = 'planet_data/raw/tess_spoc/compact/'; STEP = {3: 0, 5: 1, 8: 2, 12: 3, 18: 4, 26: 5}
def sector(S):
    d, s = C.load('real', S); d['common'] = C.common(d, s); d['neighbour'] = C.neighbour(d, s); ok, why, _ = C.judge(d, s, C.LIM); tic = s['meta'][:, 0].astype(np.int64); per = np.bincount(d['star'][ok], minlength=len(tic)); return d, s, ok, tic, per
def single(E):                       # stars with one or two dips that passed: more would be a short period, visible inside one sector
    d, s, ok, tic, per = E; q = np.where(ok & (per[d['star']] <= 2) & (d['ndips'] <= 3))[0]; return q
def match(x, i, y, j, tol=.15):      # same depth within 3 errors plus 15%, lengths at most one step apart
    d1, d2 = x['depth'][i], y['depth'][j]; e = np.sqrt(x['edepth'][i]**2 + y['edepth'][j]**2 + (tol * (d1 + d2) / 2)**2); return abs(d1 - d2) < 3 * e and abs(STEP[x['len'][i]] - STEP[y['len'][j]]) <= 1
CACHE = {}
def flux(S, E, star):
    c = CACHE.setdefault((S, 'n'), np.cumsum([0] + [len(np.load(C.R + 'real/' + f)['meta']) for f in sorted(x for x in os.listdir(C.R + 'real') if x.startswith(f's{S:04d}_') and 'tmp' not in x)])); fs = sorted(x for x in os.listdir(C.R + 'real') if x.startswith(f's{S:04d}_') and 'tmp' not in x); k = int(np.searchsorted(c, star, 'right') - 1); key = (S, k)
    if key not in CACHE: CACHE[key] = np.load(f'{SRC}s{S:04d}/{fs[k][6:9]}.npz')['flux']
    return CACHE[key][star - c[k]]
def orbits(t1, t2, D, f1, f2, T1, T2, depth, noise):
    """Periods (t2 - t1) / n of 5 days or more that no measured stretch contradicts: at every other predicted dip the star must lack data or be dimmed."""
    out = []; g1, g2 = T1[0] + np.arange(1420) * T1[1], T2[0] + np.arange(1420) * T2[1]; h = D / 48 / 2
    for n in range(1, int((t2 - t1) / 5) + 1):
        P = (t2 - t1) / n; bad = False
        for t0, g, f in ((t1, g1, f1), (t2, g2, f2)):
            for m in range(int(np.ceil((g[0] - t0) / P)), int(np.floor((g[-1] - t0) / P)) + 1):
                if m == 0: continue
                c = t0 + m * P; a = (np.abs(g - c) < h * .8) & np.isfinite(f); b = (np.abs(g - c) > h * 1.3) & (np.abs(g - c) < h * 1.3 + .6) & np.isfinite(f)
                if a.sum() >= max(2, .5 * D * .8) and b.sum() >= 8 and np.median(f[b]) - f[a].mean() < .5 * depth: bad = True; break
            if bad: break
        if not bad: out.append(P)
    return out
def run(pairs, name, A, B_, flux):
    rows = []; da, sa = A[0], A[1]; db, sb = B_[0], B_[1]
    for i, j in pairs:
        t1 = sa['time'][da['star'][i], 0] + da['k'][i] * sa['time'][da['star'][i], 1]; t2 = sb['time'][db['star'][j], 0] + db['k'][j] * sb['time'][db['star'][j], 1]; dep = min(da['depth'][i], db['depth'][j])
        P = orbits(t1, t2, max(da['len'][i], db['len'][j]), flux(14, A, da['star'][i]), flux(40, B_, db['star'][j]), sa['time'][da['star'][i]], sb['time'][db['star'][j]], dep, None)
        m = sa['meta'][da['star'][i]]; rows.append(dict(kind=name, tic=int(A[3][da['star'][i]]), tic2=int(B_[3][db['star'][j]]), tmag=round(m[5], 2), teff=round(m[6]) if np.isfinite(m[6]) else '', radius=round(m[8], 2) if np.isfinite(m[8]) else '', t1=round(t1, 3), t2=round(t2, 3), depth1=round(da['depth'][i], 5), depth2=round(db['depth'][j], 5), signal1=round(da['signal'][i], 1), signal2=round(db['signal'][j], 1), hours1=da['len'][i] / 2, hours2=db['len'][j] / 2, periods=len(P), shortest=round(min(P), 2) if P else '', longest=round(max(P), 2) if P else ''))
    return rows
if __name__ == '__main__':
    which = sys.argv[1]; A, B_ = sector(14), sector(40)
    qa, qb = single(A), single(B_); tune = lambda t: (t % 10 == 0) == (which == 'tune'); byb = {}
    for j in qb: byb.setdefault(int(B_[3][B_[0]['star'][j]]), []).append(j)
    da, db = A[0], B_[0]; qa = [i for i in qa if tune(int(A[3][da['star'][i]]))]; common_stars = set(A[3].tolist()) & set(B_[3].tolist()); ina = [i for i in qa if int(A[3][da['star'][i]]) in common_stars]
    same = [(i, j) for i in ina for j in byb.get(int(A[3][da['star'][i]]), [])]; real = [p for p in same if match(da, p[0], db, p[1])]
    rng = np.random.default_rng(34); mA, mB = A[1]['meta'], B_[1]['meta']; rowb = {int(t): r for r, t in enumerate(B_[3])}; bs = [j for j in qb if int(B_[3][db['star'][j]]) in common_stars and tune(int(B_[3][db['star'][j]]))]; bm = mB[db['star'][bs]] if bs else np.zeros((0, 12)); perb = {}
    chipstars = {}; cm = np.array([r for t, r in rowb.items() if t in common_stars and tune(t)]); cmeta = mB[cm]; null = []; tries = 200
    for i in ina:                        # every dip of sector 14 gets 200 other stars, dips or no dips, so the chance rate is per star searched
        r = rowb[int(A[3][da['star'][i]])]; q = cm[(cmeta[:, 1] == mB[r, 1]) & (cmeta[:, 2] == mB[r, 2]) & (np.abs(cmeta[:, 5] - mB[r, 5]) < .5) & (cm != r)]
        if len(q) == 0: continue
        for u in rng.choice(q, tries):
            for j in byb.get(int(B_[3][u]), []):
                if match(da, i, db, j): null.append((i, j))
    R1 = run(real, 'same star', A, B_, flux); keep = null if len(null) <= 400 else [null[x] for x in rng.choice(len(null), 400, False)]; R2 = run(keep, 'other star', A, B_, flux); f = f'results/034_links_{which}.tsv'
    with open(f, 'w', newline='') as h: w = csv.DictWriter(h, ['kind', 'tic', 'tic2', 'tmag', 'teff', 'radius', 't1', 't2', 'depth1', 'depth2', 'signal1', 'signal2', 'hours1', 'hours2', 'periods', 'shortest', 'longest'], delimiter='\t'); w.writeheader(); w.writerows(R1 + R2)
    frac = np.mean([r['periods'] > 0 for r in R2]) if R2 else 0; n1 = sum(r['periods'] > 0 for r in R1); fa = len(null) / tries * frac
    st = len({r['tic'] for r in R1 if r['periods'] > 0}); sn = {(r['tic'], r['tic2']) for r in R2 if r['periods'] > 0}; print(f'stars with a link: {st}')
    print(f'{which}: dips of sector 14 on stars seen twice {len(ina)}; pairs of dips on the same star {len(same)}; matching {len(real)}; with an allowed orbit {n1}'); print(f'by chance (sectors exchanged between similar stars): {fa:.2f} links expected, {100 * fa / max(n1, 1):.1f}% of the real ones'); print('allowed periods per link, median:', np.median([r['periods'] for r in R1 if r['periods']]) if n1 else '-')
