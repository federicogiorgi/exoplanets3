# Step 043. Artificial planets through the whole chain: put into every sector of a star, searched, checked, joined as the real ones.
# Usage: 043_artificial_planets.py <worker>/<workers> <planets per worker> ; 043_artificial_planets.py collect
# Periods 20 to 750 days, sizes 2 to 16 Earth radii, circular orbits, random height of the path. Out: results/043_parts/<worker>.tsv
import csv, glob, os, sys, importlib.util, numpy as np
def mod(n, p): sp = importlib.util.spec_from_file_location(n, 'code/' + p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
RES = 'results/'; OUT = RES + '043_parts/'; os.makedirs(OUT, exist_ok=True); G = lambda r, k: np.array([float(q[k]) for q in r])
if sys.argv[1] == 'collect':
    r = [q for f in sorted(glob.glob(OUT + '*.tsv')) for q in csv.DictReader(open(f), delimiter='\t')]; P, sz, ns, two, jo, tr, n, s2 = (G(r, k) for k in ('P', 'size', 'dip_sectors', 'two_strong', 'joined', 'true', 'n', 'second')); print(len(r), 'artificial planets;', f'dipping in at least two sectors on good data: {(ns >= 2).mean():.3f}')
    q = two > 0; print(f'expected strength over 10 in at least two sectors: {q.sum()} planets, joined {jo[q].mean():.3f}, true period among the allowed {tr[q].mean():.3f}')
    for a, b in ((5, 8), (8, 10), (10, 13), (13, 18), (18, 1e9)): q = (ns >= 2) & (s2 >= a) & (s2 < b); print(f'  second strongest dip {a}-{b if b < 1e9 else ""}: {q.sum()} planets, joined {jo[q].mean():.2f}, true period allowed {tr[q].mean():.2f}, periods left (median) {np.median(n[q & (jo > 0)]) if (q & (jo > 0)).any() else 0:.0f}')
    tab = []
    for a, b in ((2, 4), (4, 6), (6, 8), (8, 11), (11, 16)):
        for c, d in ((20, 40), (40, 80), (80, 160), (160, 320), (320, 750)): q = (sz >= a) & (sz < b) & (P >= c) & (P < d); tab.append((a, b, c, d, int(q.sum()), int((q & (ns >= 2)).sum()), int((q & (tr > 0)).sum()), int((q & (tr > 0) & (n == 1)).sum())))
    open(RES + '043_completeness.tsv', 'w').write('size_from\tsize_to\tperiod_from\tperiod_to\tplanets\tdip_in_two_sectors\tfound\tfound_with_one_period\n' + ''.join('\t'.join(map(str, t)) + '\n' for t in tab)); print('share of transiting planets found, by size (rows) and period (columns)'); [print(f'{a}-{b}', *(f'{t[6] / max(t[4], 1):.3f}' for t in tab if t[0] == a)) for a, b in ((2, 4), (4, 6), (6, 8), (8, 11), (11, 16))]; sys.exit()
C, B, K = mod('c', '032_check_dips.py'), mod('b', '031_dip_search.py'), mod('j', '041_join_all.py'); w, W = map(int, sys.argv[1].split('/')); want = int(sys.argv[2]); rng = np.random.default_rng(4300 + w); x = np.arange(1420); LEN = np.array(B.LEN); ST = {S: np.load(f'{K.ALL}{S}_stars.npz') for S in K.SECT}; TIC = {S: ST[S]['tic'] for S in ST}; META = {S: ST[S]['meta'] for S in ST}
allt, cnt = np.unique(np.concatenate(list(TIC.values())), return_counts=True); two = allt[cnt >= 2]; pick = np.sort(np.concatenate([two[a:a + 25] for a in rng.integers(0, len(two) - 25, want // 25)])); pick = np.unique(pick); info = {}; m0 = {}
for S in ST:
    i = np.where(np.isin(TIC[S], pick))[0]
    for k in i: m0.setdefault(int(TIC[S][k]), META[S][k])
for t in pick.tolist():                                       # the planet
    R_, lg = m0[t][8], m0[t][7]
    if not (np.isfinite(R_) and .1 < R_ < 4 and np.isfinite(lg)): continue
    P = np.exp(rng.uniform(np.log(20), np.log(750))); size = np.exp(rng.uniform(np.log(2), np.log(16))); k = size / (R_ * 109.1); rho = 10**lg / 27400 / R_; a = 4.2 * (P**2 * rho)**(1 / 3); b = rng.uniform(0, .95); T = P / np.pi * 24 * np.arcsin(min(1, np.sqrt(max((1 + k)**2 - b * b, 1e-6)) / a)); info[t] = dict(tic=t, P=P, T0=1300 + rng.uniform(0, P), D=T * 2, depth=k * k, size=size, radius=R_, tmag=m0[t][5])
D_ = {t: [] for t in info}; LIGHT = {t: [] for t in info}; per_s = {t: {} for t in info}; ref = {}
for S in ST:
    idx = np.where(np.isin(TIC[S], np.array(list(info))))[0]
    if not len(idx): continue
    ch, rw = ST[S]['chunk'][idx], ST[S]['row'][idx]; F = {k: np.empty((len(idx), 1420)) for k in ('flux', 'bkg', 'cx', 'cy')}
    for c in np.unique(ch):
        z = np.load(f'{K.COMP}s{S:04d}/{c:03d}.npz')
        for k in F: F[k][ch == c] = z[k][rw[ch == c]]
    tm, noise = ST[S]['time'][idx], ST[S]['per'][idx]; has = np.zeros(len(idx), bool)
    for j, i in enumerate(idx):
        q = info[int(TIC[S][i])]; l = int(np.argmin(np.abs(np.log(LEN / q['D'])))); g = np.isfinite(F['flux'][j]); side = max(20, int(1.6 * LEN[l]))
        for m in range(int(np.ceil((tm[j, 0] - 1 - q['T0']) / q['P'])), int(np.floor((tm[j, 0] + 1421 * tm[j, 1] - q['T0']) / q['P'])) + 1):
            u = x - (q['T0'] + m * q['P'] - tm[j, 0]) / tm[j, 1]; F['flux'][j] *= 1 - q['depth'] * np.stack([B.shape(u + o, q['D']) for o in (-.4, -.2, 0, .2, .4)]).mean(0); has[j] = True; hit = np.abs(u) < q['D'] / 2
            if hit.any() and g[hit].mean() >= .8 and min(g[(u < -q['D'] / 2 - 1) & (u >= -q['D'] / 2 - 1 - side)].sum(), g[(u > q['D'] / 2 + 1) & (u <= q['D'] / 2 + 1 + side)].sum()) >= .6 * side: e = q['depth'] / (noise[j, l] * C.SIDE[l]); per_s[q['tic']][S] = max(per_s[q['tic']].get(S, 0), e)
        LIGHT[q['tic']].append((S, tm[j, 0], tm[j, 1], F['flux'][j]))
    j = np.where(has)[0]
    if not len(j): continue
    z = np.load(f'{K.ALL}{S}_real.npz'); real = {k: z[k] for k in B.COLS}; real['star'] = real['star'].astype(int); real['k'] = real['k'].astype(int); s0 = dict(meta=META[S], counts=ST[S]['counts'], time=ST[S]['time'], per=ST[S]['per']); rows, *_ = B.search(F['flux'][j], F['bkg'][j], F['cx'][j], F['cy'][j]); d = {k: rows[:, n] for n, k in enumerate(B.COLS)}
    if not len(rows): continue
    for k in ('star', 'k', 'len'): d[k] = d[k].astype(int)
    s = {k: v[idx[j]] for k, v in s0.items()}; d['common'] = C.common(d, s, (real, s0)); d['neighbour'] = C.neighbour(d, s, (real, s0)); ok, *_ = C.judge(d, s, C.LIM); n = np.bincount(d['star'][ok], minlength=len(j)); good = ok & (n[d['star']] <= 2) & (d['ndips'] <= 3)
    for i in np.where(good)[0]: t = int(s['meta'][d['star'][i], 0]); D_[t].append(dict(t=s['time'][d['star'][i], 0] + d['k'][i] * s['time'][d['star'][i], 1], sector=S, tmag=s['meta'][d['star'][i], 5], teff=s['meta'][d['star'][i], 6], radius=s['meta'][d['star'][i], 8], **{k: d[k][i] for k in ('len', 'depth', 'edepth', 'signal')}))
out = []
for t, q in info.items():
    e = sorted(per_s[t].values(), reverse=True); r = dict(tic=t, tmag=round(q['tmag'], 2), radius=round(q['radius'], 2), P=round(q['P'], 4), size=round(q['size'], 2), hours=round(q['D'] / 2, 2), depth=round(q['depth'], 6), sectors=len(LIGHT[t]), dip_sectors=len(e), second=round(e[1], 1) if len(e) > 1 else 0, two_strong=int(len(e) > 1 and e[1] >= 10), joined=0, true=0, n=0); L = D_[t]
    if len({v['sector'] for v in L}) >= 2:
        D = {k: np.array([v[k] for v in L]) for k in L[0]}; i = np.arange(len(L)); D['m2'] = np.array([K.match(D, np.full(len(L), a), D, i) for a in i]); D['m'] = D['m2'] & (D['sector'][:, None] != D['sector'][None])
        if D['m'].any(): o = K.orbit((t, D, LIGHT[t], 1)); r['joined'] = int(o['periods'] > 0); r['n'] = o['periods']; r['true'] = int(any(abs(float(p) / q['P'] - 1) < .002 for p in o['list'].split()))
    out.append(r)
h = csv.DictWriter(open(f'{OUT}{w}.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); h.writeheader(); h.writerows(out); print(w, len(out), 'planets')
