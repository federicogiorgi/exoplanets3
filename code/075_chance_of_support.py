# Step 075. A period "supported" at other moments: how often would random moments of the same star do as well? Out: results/075_chance.tsv
import csv, numpy as np
from multiprocessing import Pool
RES = 'results/'; F = lambda v: float(v) if v not in ('', None, 'nan') else np.nan; rd = lambda f: {r['tic']: r for r in csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t')}
def run(a):
    t, tm, per, T, D, light = a; rng = np.random.default_rng(int(t) % 10**6); LC = [(x[np.isfinite(y)], y[np.isfinite(y)]) for x, y in light]
    def one(tc):
        for x, y in LC:
            if len(x) > 50 and x[0] < tc < x[-1]:
                a = np.abs(x - tc) < .35 * T; b = (np.abs(x - tc) > .62 * T) & (np.abs(x - tc) < .62 * T + .6)
                if a.sum() < 2 or (b & (x < tc)).sum() < 5 or (b & (x > tc)).sum() < 5: return None
                p = np.polyfit(x[b] - tc, y[b], 3); d = np.polyval(p, x[a] - tc) - y[a]; e = np.abs(np.abs(x - tc) - .8 * T) < .18 * T; q = np.polyval(p, x[e] - tc) - y[e]; return min(d.mean(), d.mean() - q.mean()) if len(q) else d.mean()      # curve of the star (cubic) removed; the light must be back right beside the dip
    best = None
    for P0 in per:
        n = np.round((tm - tm[0]) / P0); ok = np.abs(tm - tm[0] - n * P0) < .15; P, c = np.polyfit(n[ok], tm[ok], 1) if len(set(n[ok])) > 1 else (P0, tm[0]); v = []
        for x, y in LC:
            if len(x) > 50: v += [one(c + k * P) for k in range(int(np.ceil((x[0] - c) / P)), int(np.floor((x[-1] - c) / P)) + 1) if np.min(np.abs(tm - c - k * P)) > .3]
        v = [q for q in v if q is not None]; hit = sum(q > .5 * D for q in v)
        if v and (best is None or (hit == len(v), hit) > (best[2] == best[1], best[2])): best = (P, len(v), hit, np.mean(v) / D)
    r = [one(x[int(rng.integers(len(x)))]) for x, y in LC if len(x) > 50 for _ in range(1200 // len(LC) + 1)]; r = np.array([q for q in r if q is not None]); f = max((r > .5 * D).mean(), 1 / max(len(r), 1)); from math import comb
    return (t, len(per), *(best or (np.nan, 0, 0, np.nan)), f, min(1, len(per) * sum(comb(best[1], k) * f**k * (1 - f)**(best[1] - k) for k in range(best[2], best[1] + 1))) if best else 1)
if __name__ == '__main__':
    L, O, C = rd('044_labels.tsv'), rd('064_orbit_tests.tsv'), rd('066_checks.tsv'); z = np.load('planet_data/processed/joined/real_light.npz'); z = {k: z[k] for k in z.files}; J = []
    for t, r in C.items():
        if r['group'] == 'gaia orbit': continue
        k = np.where(z['tic'] == int(t))[0]; J.append((t, np.array([float(v) for v in L[t]['times'].split()]), [float(p) for p in L[t]['list'].split()], F(O[t]['hours']) / 24, F(L[t]['depth']), [(z['t0'][j] + np.arange(1420) * z['dt'][j], z['flux'][j].astype(float) - 1) for j in k]))
    with Pool(20) as p: R = p.map(run, J, chunksize=2)
    open(RES + '075_chance.tsv', 'w').write('tic\tperiods_tried\tperiod\tother_moments\tdips_there\tmean_share_of_depth\trandom_moment_looks_like_a_dip\tchance\n' + ''.join('\t'.join(f'{v:.6g}' if isinstance(v, float) else str(v) for v in r) + '\n' for r in R)); G = {t: C[t]['group'] for t in C}; [print(r[0], G[r[0]], 'of', r[1], 'periods', f'P {r[2]:.4f}: {r[4]} of {r[3]} other moments, mean {r[5]:.2f} of the depth; random {r[6]:.4f}; chance {r[7]:.1e}') for r in R if G[r[0]] in ('planet-like', 'unsure') and r[4] > 0]
