# Step 071. The moments of the orbit that the search did not use, stacked: does the dip show there too? Out: results/071_other_moments.tsv, planet_data/processed/verify_plots/other_moments.png
import csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RES = 'results/'; O = {r['tic']: r for r in csv.DictReader(open(RES + '064_orbit_tests.tsv'), delimiter='\t')}; L = {r['tic']: r for r in csv.DictReader(open(RES + '044_labels.tsv', encoding='utf8'), delimiter='\t')}; F = lambda v: float(v) if v not in ('', 'nan') else np.nan
C = {r['tic']: r for r in csv.DictReader(open(RES + '066_checks.tsv', encoding='utf8'), delimiter='\t')}; W = [t for t, r in C.items() if r['group'] in ('planet-like', 'unsure', 'five', 'not real') and int(r['other_moments'] or 0) > 0]; z = np.load('planet_data/processed/joined/real_light.npz'); z = {k: z[k] for k in z.files}; out = []; fig, ax = plt.subplots(7, 6, figsize=(24, 21)); ax = ax.ravel(); [a.axis('off') for a in ax]
for a, t in zip(ax, W):
    P = F(C[t]['supported_period']); T = F(O[t]['hours']) / 24; D = F(C[t]['depth_percent']); tm = np.array([float(v) for v in L[t]['times'].split()]); k = np.where(z['tic'] == int(t))[0]; c = tm[0]; n = np.round((tm - c) / P); p = np.polyfit(n, tm, 1) if len(set(n)) > 1 and np.abs(tm - c - n * P).max() < .5 else (P, c); P, c = p; X, Y, m = [], [], 0
    for j in k:
        x = z['t0'][j] + np.arange(1420) * z['dt'][j]; y = z['flux'][j] * 100. - 100; g = np.isfinite(y); x, y = x[g], y[g]
        for q in range(int(np.ceil((x[0] - c) / P)), int(np.floor((x[-1] - c) / P)) + 1):
            tc = c + q * P; w = np.abs(x - tc) < max(2.5 * T, .5); b = w & (np.abs(x - tc) > .62 * T); i = np.abs(x - tc) < .4 * T
            if np.min(np.abs(tm - tc)) < .3 or i.sum() < 2 or b.sum() < 12 or min((b & (x < tc)).sum(), (b & (x > tc)).sum()) < 4: continue
            f = np.polyfit(x[b] - tc, y[b], 1); X.append((x[w] - tc) * 24); Y.append(y[w] - np.polyval(f, x[w] - tc)); m += 1
    if not m: continue
    x, y = np.concatenate(X), np.concatenate(Y); a.axis('on'); a.plot(x, y, '.', ms=3, color='#9cc3ea'); s = T * 24 / 5; b = np.round(x / s); u = np.unique(b); a.plot(u * s, [y[b == v].mean() for v in u], 'o', ms=5, color='#1c5fa8'); a.axhline(-D, color='#d9482b', lw=1, ls=':'); a.axvspan(-T * 12, T * 12, color='#d9482b', alpha=.07); a.set_ylim(-2 * D, D); a.set_title(f'TIC {t}  P {P:.4f} d  {m} other moments', fontsize=10); i = np.abs(x) < .4 * T * 24; o = np.abs(x) > .62 * T * 24; e = 1.4826 * np.median(np.abs(y[o] - np.median(y[o]))) / np.sqrt(i.sum()); out.append((t, round(P, 5), m, round(-y[i].mean(), 4), round(-y[i].mean() / D, 2), round(-y[i].mean() / e, 1)))
plt.tight_layout(); plt.savefig('planet_data/processed/verify_plots/other_moments.png', dpi=62); open(RES + '071_other_moments.tsv', 'w').write('tic\tperiod\tother_moments\tdepth_percent\tshare_of_depth\tstrength\n' + ''.join('\t'.join(map(str, o)) + '\n' for o in out)); [print(*o) for o in out]
