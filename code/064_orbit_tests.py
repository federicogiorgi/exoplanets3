# Step 064. Tests of the orbit, written anew (not the code of the search): which periods survive in all sectors, do the other moments of the orbit show the dip, is the dip as long as the orbit asks,
# is there a second dip, do odd and even dips agree, are there other dips. Light: TESS-SPOC on the 30-minute grid, all sectors. Out: results/064_orbit_tests.tsv
import csv, glob, collections, numpy as np
from multiprocessing import Pool
R = 'planet_data/'; RES = 'results/'; F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan; rd = lambda f: list(csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t'))
def local(x, y, tc, T):              # depth at one moment: line through both sides, 60% of the dip needed
    a = np.abs(x - tc) < .4 * T; b = (np.abs(x - tc) > .6 * T) & (np.abs(x - tc) < .6 * T + max(.8 * T, .35)); L, U = b & (x < tc), b & (x > tc)
    if a.sum() < max(2, .55 * .8 * T * 48) or min(L.sum(), U.sum()) < 5: return None
    p = np.polyfit(x[b] - tc, y[b], 1); r = y[b] - np.polyval(p, x[b] - tc); s = max(1.4826 * np.median(np.abs(r - np.median(r))), 1e-6); return np.polyval(p, 0) - (y[a] - p[0] * (x[a] - tc)).mean(), s * np.sqrt(1 / a.sum() + 1 / b.sum())
def star(a):
    r, dips, light, rho, other = a; t = r['tic']; D = np.median([d[1] for d in dips]); T = np.median([d[2] for d in dips]); tm = np.array([d[0] for d in dips]); al = np.array([float(v) for v in r['times'].split()]); LC = [(t0 + np.arange(1420) * dt, f - 1.) for _, t0, dt, f in light]; LC = [(x[np.isfinite(y)], y[np.isfinite(y)]) for x, y in LC]; res = []
    mid = np.array([tm[np.argmin(np.abs(tm - v))] if len(tm) and np.min(np.abs(tm - v)) < .3 else v for v in al])
    for P0 in [float(p) for p in r['list'].split()]:
        n = np.round((mid - mid[0]) / P0); fit = np.abs(mid - mid[0] - n * P0) < max(.12, .5 * T); P, c = np.polyfit(n[fit], mid[fit], 1) if len(set(n[fit])) > 1 else (P0, mid[0]); oc = np.abs(mid[fit] - c - n[fit] * P).max() * 24; seen = []; no = 0; half = [[], []]
        for x, y in LC:
            if len(x) < 50: continue
            for k in range(int(np.ceil((x[0] - c) / P)), int(np.floor((x[-1] - c) / P)) + 1):
                q = local(x, y, c + k * P, T)
                if q is None: continue
                new = np.min(np.abs(mid - c - k * P)) > .3; half[k % 2].append(q); seen.append((q[0], q[1], new)); no += q[0] < .45 * D and D - q[0] > 3.5 * q[1]
        nw = [q for q in seen if q[2]]; st = (sum(q[0] / q[1]**2 for q in nw) / sum(1 / q[1]**2 for q in nw), 1 / np.sqrt(sum(1 / q[1]**2 for q in nw))) if nw else (np.nan, np.nan); w = [(sum(q[0] / q[1]**2 for q in h) / sum(1 / q[1]**2 for q in h), 1 / np.sqrt(sum(1 / q[1]**2 for q in h))) if h else (np.nan, np.nan) for h in half]; k = np.sqrt(D); Tm = P / np.pi * np.arcsin(min(1, (1 + k) / (4.2 * (P * P * rho)**(1 / 3)))) if np.isfinite(rho) else np.nan; res.append(dict(P=P, c=c, oc=oc, fit=int(fit.sum()), tested=len(nw), no=no, more=st[0], e_more=st[1], length=T / Tm if np.isfinite(Tm) else np.nan, odd_even=abs(w[0][0] - w[1][0]) / np.sqrt(w[0][1]**2 + w[1][1]**2 + (.05 * D)**2) if np.isfinite(w[0][0] + w[1][0]) else np.nan))
    good = [q for q in res if not q['no']] or res; good.sort(key=lambda q: (-q['fit'], q['length'] if np.isfinite(q['length']) else 9)); b = min(good, key=lambda q: q['length'] if np.isfinite(q['length']) else 9); m = max(good, key=lambda q: (q['more'] / q['e_more']) if q['tested'] else -9); one = m if len(good) == 1 else None; sec = (np.nan,) * 3
    for q in ([one] if one else [m] if m['tested'] and m['more'] / m['e_more'] > 6 else []):      # a second dip anywhere on the orbit
        X, Y, S = [], [], []
        for x, y in LC:
            for tc in np.arange(x[0] + T, x[-1] - T, T / 3) if len(x) > 50 else ():
                ph = (tc - q['c']) / q['P'] % 1
                if min(ph, 1 - ph) * q['P'] < 1.7 * T: continue
                v = local(x, y, tc, T)
                if v: X.append(ph); Y.append(v[0]); S.append(v[1])
        if len(X) > 30:
            X, Y, S = map(np.array, (X, Y, S)); nb = int(q['P'] / (T / 3)); i = (X * nb).astype(int); W = np.bincount(i, 1 / S**2, nb + 1); V = np.bincount(i, Y / S**2, nb + 1); ok = W > 0; z = np.where(ok, V / np.maximum(W, 1e-9), np.nan); e = np.where(ok, 1 / np.sqrt(np.maximum(W, 1e-9)), np.nan); s = z / e; s = s / max(1, 1.4826 * np.nanmedian(np.abs(s))); j = int(np.nanargmax(s)); sec = z[j] / D, s[j], (j + .5) / nb
    return dict(tic=t, dips_measured=len(dips), hours=round(T * 24, 2), density=round(rho, 3), listed=len(res), survive=sum(not q['no'] for q in res), survive_length=sum(not q['no'] and not q['length'] > 1.3 for q in res), survive_length2=sum(not q['no'] and not q['length'] > 2 for q in res), best_period=round(b['P'], 5), length_ratio=round(b['length'], 2), shift_hours=round(b['oc'], 2), dips_on_it=b['fit'], supported_period=round(m['P'], 5), other_moments=m['tested'], depth_there=round(m['more'] / D, 2) if m['tested'] else '', strength_there=round(m['more'] / m['e_more'], 1) if m['tested'] else '', odd_even=round((one or m)['odd_even'], 1), second_depth=round(sec[0], 2), second_strength=round(sec[1], 1), second_phase=round(sec[2], 3), other_dips=len(other), other_list='; '.join(f'S{o[0]} {o[1]:.2f} {100 * o[2]:.2f}% str {o[3]:.0f} ({o[4]})' for o in other[:8]))
if __name__ == '__main__':
    L = {r['tic']: r for r in rd('044_labels.tsv') if r['label'] == 'open'}; M = collections.defaultdict(list)
    for r in rd('062_dips_measured.tsv'):
        if r['tic'] in L and F(r['strength']) > 4: M[r['tic']].append((F(r['middle']), F(r['depth']), F(r['hours']) / 24))
    z = np.load(R + 'processed/joined/real_light.npz'); z = {k: z[k] for k in z.files}; per = collections.defaultdict(list)
    for i, t in enumerate(z['tic'].tolist()):
        if str(t) in L: per[str(t)].append((int(z['sector'][i]), float(z['t0'][i]), float(z['dt'][i]), z['flux'][i].astype(float)))
    for t, r in L.items():
        if not M[t]: M[t] = [(float(v), float(r['depth']), float(r['hours']) / 24) for v in r['times'].split()]
    lg = {}; want = np.array([int(t) for t in L]); oth = collections.defaultdict(list)
    for S in sorted({int(s) for s in z['sector']}):
        q = np.load(f'{R}processed/dips/all/{S}_stars.npz'); w = np.isin(q['tic'], want); lg.update({str(int(t)): (m[7], m[8]) for t, m in zip(q['tic'][w], q['meta'][w])}); q = np.load(f'{R}processed/dips/all/{S}_real.npz'); tc = q['tic']; w = np.where(np.isin(tc, want))[0]; tt, sg, dp, wh = q['t'][w], q['signal'][w], q['depth'][w], q['why'][w]
        for a, b, c, d, e in zip(tc[w], tt, sg, dp, wh):
            t = str(int(a)); 
            if c >= 8 and np.min(np.abs(np.array([float(v) for v in L[t]['times'].split()]) - b)) > .4: oth[t].append((S, b, d, c, str(e)))
    rho = {t: 10**g / 27400 / r if np.isfinite(g) and np.isfinite(r) else np.nan for t, (g, r) in lg.items()}
    with Pool(20) as p: O = p.map(star, [(r, M[t], per[t], rho.get(t, np.nan), sorted(oth[t], key=lambda o: -o[3])) for t, r in L.items()], chunksize=2)
    w = csv.DictWriter(open(RES + '064_orbit_tests.tsv', 'w', newline=''), O[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(O); print(len(O), 'stars tested')
