# Step 033. Does the search find the dips of the known TESS objects, without knowing them? Usage: 033_known_planets.py <tune | test>
# Uses the expected dips of step 029 and the checked dips of step 032. Out: results/033_known_dips_<part>.tsv
import csv, os, sys, importlib.util, numpy as np
sp = importlib.util.spec_from_file_location('c', 'code/032_check_dips.py'); C = importlib.util.module_from_spec(sp); sp.loader.exec_module(C)
sp = importlib.util.spec_from_file_location('s', 'code/031_dip_search.py'); B = importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
which = sys.argv[1]; K = list(csv.DictReader(open('results/029_expected_dips.tsv'), delimiter='\t')); F = lambda v: float(v) if v not in ('', 'NA') else np.nan; out = []
for S in (14, 40):
    d, s = C.load('real', S); d['common'] = C.common(d, s); d['neighbour'] = C.neighbour(d, s); ok, why, _ = C.judge(d, s, C.LIM); tic = s['meta'][:, 0].astype(np.int64); row = {t: i for i, t in enumerate(tic)}; by = {}
    for i, j in enumerate(d['star']): by.setdefault(j, []).append(i)
    W = {}; src = f'planet_data/raw/tess_spoc/compact/s{S:04d}/'; n0 = 0; want = {row[int(q['tic'])] for q in K if int(q['sector']) == S and int(q['tic']) in row}
    for f in sorted(x for x in os.listdir(C.R + 'real') if x.startswith(f's{S:04d}_') and 'tmp' not in x):
        n = len(np.load(C.R + 'real/' + f)['meta']); w = [j for j in want if n0 <= j < n0 + n]
        if w: fl = np.load(src + f[6:9] + '.npz')['flux']; W.update({j: np.isfinite(fl[j - n0]) for j in w})
        n0 += n
    for q in K:
        if int(q['sector']) != S or int(q['tic']) not in row or (int(q['tic']) % 10 == 0) != (which == 'tune'): continue
        j = row[int(q['tic'])]; t0, dt = s['time'][j]; D = F(q['dur']) * 2; et = F(q['et']); k = (F(q['t']) - t0) / dt
        if not D > 0 or not np.isfinite(k): continue
        l = int(np.argmin(np.abs(np.log(np.array(B.LEN) / D)))); x = np.arange(1420); a = np.abs(x - k) <= max(D / 2, .5); side = max(20, int(1.6 * B.LEN[l])); w = W[j]; cov = w[a].mean() if a.any() else 0; L = w[(x < k - D / 2 - 1) & (x >= k - D / 2 - 1 - side)]; Rr = w[(x > k + D / 2 + 1) & (x <= k + D / 2 + 1 + side)]
        sides = min(L.sum(), Rr.sum()) / side; tol = max(D / 2, 2, 3 * et * 48); hit = [i for i in by.get(j, []) if abs(d['k'][i] - k) <= tol]; b = max(hit, key=lambda i: d['signal'][i]) if hit else None; good = [i for i in hit if ok[i]]
        out.append(dict(sector=S, tic=q['tic'], name=q['name'], disp=q['disp'], P=F(q['P']), hours=F(q['dur']), depth=F(q['depth']), tmag=F(q['tmag']), t=round(F(q['t']), 4), et=round(et, 4), data=round(float(cov), 2), sides=round(float(sides), 2), expected=round(F(q['depth']) / s['per'][j, l] / C.SIDE[l], 1), found=int(bool(hit)), passed=int(bool(good)), signal=round(float(d['signal'][b]), 1) if hit else '', reason=why[good[0] if good else b] if hit else ('nothing found'), found_depth=round(float(d['depth'][b]), 5) if hit else ''))
with open(f'results/033_known_dips_{which}.tsv', 'w', newline='') as h: w = csv.DictWriter(h, out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out)
A = lambda k: np.array([o[k] for o in out]); P, e, dis, f, p, gd = A('P').astype(float), A('expected').astype(float), A('disp'), A('found'), A('passed'), (A('data').astype(float) >= .8) & (A('sides').astype(float) >= .6) & (A('et').astype(float) < .5)
for nm, g in (('known planets', np.isin(dis, ['CP', 'KP'])), ('candidates', np.isin(dis, ['PC', 'APC'])), ('false positives', np.isin(dis, ['FP', 'FA']))):
    for pn, h in (('period over 5 days', P > 5), ('5 days or less', (P > 0) & (P <= 5)), ('one dip only', P == 0)):
        line = []
        for a, b in ((0, 5), (5, 7), (7, 10), (10, 15), (15, 30), (30, 1e9)):
            q = g & h & gd & (e >= a) & (e < b); line.append(f'{a}-{b if b < 1e9 else ""}: {q.sum()} dips {f[q].mean():.2f}/{p[q].mean():.2f}' if q.sum() else f'{a}-: 0')
        print(f'{nm}, {pn} | seen/passed by expected signal |', ' | '.join(line))
q = np.isin(dis, ['CP', 'KP']) & (P > 5) & gd & (e >= 10); print('MAIN: known planets, period over 5 days, expected signal over 10:', q.sum(), f'dips, seen {f[q].mean():.3f}, passed {p[q].mean():.3f}'); u, c = np.unique(A('reason')[q & (p == 0)], return_counts=True); print('lost to', sorted(zip(c.tolist(), u.tolist()), reverse=True)); print('dips on good data', gd.sum(), 'of', len(gd))
