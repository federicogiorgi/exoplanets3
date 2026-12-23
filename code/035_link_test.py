# Step 035. Artificial planets that dip in both sectors: how many are seen twice, joined, and keep their true period among the allowed ones?
# Usage: 035_link_test.py <worker>/<workers> <stars per worker>. Out: results/035_parts/<worker>.tsv; 035_link_test.py collect
import csv, glob, os, sys, importlib.util, numpy as np
def mod(n, p): sp = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
P0 = ''; OUT = P0 + 'results/035_parts/'
if sys.argv[1] == 'collect':
    r = [q for f in sorted(glob.glob(OUT + '*.tsv')) for q in csv.DictReader(open(f), delimiter='\t')]; g = lambda k: np.array([float(q[k]) for q in r]); e, P = np.minimum(g('expected1'), g('expected2')), g('P'); print(len(r), 'artificial planets, each dipping in both sectors on good data')
    for a, b in ((5, 8), (8, 10), (10, 13), (13, 18), (18, 30)):
        for c, d in ((20, 100), (100, 750)):
            q = (e >= a) & (e < b) & (P >= c) & (P < d)
            if q.sum(): print(f'weaker signal {a}-{b}, period {c}-{d} days: {q.sum():4d} planets | dip passed in both {g("both")[q].mean():.2f} | joined {g("joined")[q].mean():.2f} | true period allowed {g("true")[q].mean():.2f} | allowed periods, median {np.median(g("n")[q & (g("joined") > 0)]) if (q & (g("joined") > 0)).any() else 0:.0f}')
    q = e >= 10; j = q & (g('both') > 0); print(f'signal over 10 in both: {q.sum()} planets, joined with the true period allowed {g("true")[q].mean():.3f}; once both dips are found, {g("true")[j].mean():.3f}'); sys.exit()
C, B, K, J = mod('c', P0 + 'code/032_check_dips.py'), mod('b', P0 + 'code/031_dip_search.py'), mod('k', P0 + 'code/034_link_dips.py'), mod('j', P0 + 'code/041_join_all.py'); w, W = map(int, sys.argv[1].split('/')); per = int(sys.argv[2]); rng = np.random.default_rng(3500 + w); src = K.SRC
E = {S: C.load('real', S) for S in (14, 40)}; ref = {S: E[S] for S in E}
for S in E: E[S][0]['common'] = C.common(*E[S])
names = {S: sorted(f for f in os.listdir(C.R + 'real') if f.startswith(f's{S:04d}_') and 'tmp' not in f) for S in E}; tic = {S: E[S][1]['meta'][:, 0].astype(np.int64) for S in E}; both = np.intersect1d(tic[14], tic[40]); both = both[both % 10 != 0]
start = int((w + .5) / W * len(both)); pick = both[start:start + per]; FL = {}                         # neighbouring TIC numbers sit in the same files
for S in E:
    row = {t: i for i, t in enumerate(tic[S])}; c = np.cumsum([0] + [len(np.load(C.R + 'real/' + f)['meta']) for f in names[S]]); idx = np.array([row[t] for t in pick]); F = {k: np.full((len(pick), 1420), np.nan) for k in ('flux', 'bkg', 'cx', 'cy')}
    for f in np.unique(np.searchsorted(c, idx, 'right') - 1):
        z = np.load(f'{src}s{S:04d}/{names[S][f][6:9]}.npz'); q = np.where(np.searchsorted(c, idx, 'right') - 1 == f)[0]
        for k in F: F[k][q] = z[k][idx[q] - c[f]]
    FL[S] = (F, idx)
out, x = [], np.arange(1420); LEN = np.array(B.LEN); info = []
for j in range(len(pick)):
    T = {S: E[S][1]['time'][FL[S][1][j]] for S in E}; D = np.exp(rng.uniform(np.log(4), np.log(26))); l = int(np.argmin(np.abs(np.log(LEN / D)))); n = {S: E[S][1]['per'][FL[S][1][j], l] * C.SIDE[l] for S in E}; depth = np.exp(rng.uniform(np.log(6), np.log(28))) * max(n.values()); done = None
    if not np.isfinite(depth) or depth > .03 or np.nan_to_num(C.size(depth, E[14][1]['meta'][FL[14][1][j], 8])) > 22: info.append(None); continue
    for _ in range(40):
        t1 = T[14][0] + rng.uniform(25, 1300) * T[14][1]; t2 = T[40][0] + rng.uniform(25, 1370) * T[40][1]; m = max(1, int(round((t2 - t1) / np.exp(rng.uniform(np.log(20), np.log(750)))))); P = (t2 - t1) / m; good = True
        for S, t in ((14, t1), (40, t2)):
            g = np.isfinite(FL[S][0]['flux'][j]); u = x - (t - T[S][0]) / T[S][1]; s = max(20, int(1.6 * LEN[l])); good &= g[np.abs(u) < D / 2].mean() >= .8 and min(g[(u < -D / 2 - 1) & (u >= -D / 2 - 1 - s)].sum(), g[(u > D / 2 + 1) & (u <= D / 2 + 1 + s)].sum()) >= .6 * s
        if good: done = (t1, t2, P); break
    if not done: info.append(None); continue
    for S, t in ((14, t1), (40, t2)):
        for q in range(-40, 41):
            u = x - (t + q * P - T[S][0]) / T[S][1]
            if u[-1] < -D or u[0] > D: continue
            FL[S][0]['flux'][j] *= 1 - depth * np.stack([B.shape(u + o, D) for o in (-.4, -.2, 0, .2, .4)]).mean(0)
    info.append((t1, t2, P, D, depth, depth / n[14], depth / n[40]))
R = {}
for S in E:
    F, idx = FL[S]; rows, p_, g_, _ = B.search(F['flux'], F['bkg'], F['cx'], F['cy']); d = {k: rows[:, i] for i, k in enumerate(B.COLS)}
    for k in ('star', 'k', 'len'): d[k] = d[k].astype(int)
    s = {k: (v[idx] if len(v) == len(tic[S]) else v) for k, v in E[S][1].items()}; d['common'] = C.common(d, s, ref[S]); d['neighbour'] = C.neighbour(d, s, ref[S]); ok, why, _ = C.judge(d, s, C.LIM); R[S] = (d, s, ok, pick, np.bincount(d['star'][ok], minlength=len(pick)))
# joined by the final code of step 041, the one that joins the real dips
LIGHT = lambda j: [(S, *R[S][1]['time'][j][:2], FL[S][0]['flux'][j]) for S in (14, 40)]
for j, v in enumerate(info):
    if v is None: continue
    t1, t2, P, D, depth, e1, e2 = v; at = {}; L = []
    for S, t in ((14, t1), (40, t2)):
        d, s, ok, _, n = R[S]; k = (d['k'] * s['time'][d['star'], 1] + s['time'][d['star'], 0] - t) / P; at[S] = ok & (d['star'] == j) & (np.abs(k - np.rint(k)) * P * 48 < max(D / 2, 2))
        for i in np.where(ok & (d['star'] == j) & (d['signal'] >= J.LIMIT) & (n[d['star']] <= 2) & (d['ndips'] <= 3))[0]: L.append(dict(t=s['time'][j, 0] + d['k'][i] * s['time'][j, 1], sector=S, tmag=s['meta'][j, 5], teff=s['meta'][j, 6], radius=s['meta'][j, 8], **{q: d[q][i] for q in ('len', 'depth', 'edepth', 'signal')}))
    n = 0; true = False
    if len({q['sector'] for q in L}) == 2:
        Q = {q: np.array([x_[q] for x_ in L]) for q in L[0]}; i = np.arange(len(L)); Q['m2'] = np.array([J.match(Q, np.full(len(L), a), Q, i) for a in i]); Q['m'] = Q['m2'] & (Q['sector'][:, None] != Q['sector'][None])
        if Q['m'].any(): o = J.orbit((int(pick[j]), Q, LIGHT(j), 1)); n = o['periods']; true = any(abs(float(p) / P - 1) < .002 for p in o['list'].split())
    out.append(dict(tic=int(pick[j]), P=round(P, 3), hours=round(D / 2, 1), depth=round(depth, 5), expected1=round(e1, 1), expected2=round(e2, 1), both=int(at[14].any() and at[40].any()), joined=int(n > 0), n=n, true=int(true)))
os.makedirs(OUT, exist_ok=True)
with open(f'{OUT}{w}.tsv', 'w', newline='') as h: q = csv.DictWriter(h, out[0].keys(), delimiter='\t'); q.writeheader(); q.writerows(out)
print(w, len(out), 'planets')
