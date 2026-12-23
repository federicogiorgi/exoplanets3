# Step 032. The automatic checks on the dips of step 031. Usage: 032_check_dips.py <tune | test> [limits as name=value ...]
# 'tune' uses the stars whose TIC number ends in 0, 'test' the other 90%. The limits below are the frozen ones.
# Out: planet_data/processed/dips/checked_<sector>_<mode>.npz (all stars, with the reason a dip was refused)
import sys, os, re, numpy as np
R = 'planet_data/processed/dips/'
LIM = dict(signal=8.0, white=0.0, drop=.85, step=.1, bkg=12.0, shift=5.0, offset=.4, common=5.0, up=1.5, side=.6, depth=.06, depth_unknown=.03, size=25.0, vshape=.4, crowd=.5)
SIDE = np.array([1.095, 1.163, 1.271, 1.426, 1.434, 1.427])          # extra noise of the side curves, by length of the box: expected signal = depth / (noise x SIDE), as the search itself computes it

def size(depth, r): return np.sqrt(np.maximum(depth, 0)) * r * 109.1       # size of the companion in Earth radii

def load(mode, S):
    P = [];
    for f in sorted(os.listdir(R + mode)):
        if re.fullmatch(rf's{S:04d}_\d{{3}}\.npz', f):
            z = np.load(R + mode + '/' + f); q = {k: z[k] for k in z.files}; q['chunk'] = int(f[6:9]); P.append(q)
    c = list(P[0]['cols']); n0 = 0; rows = []; meta = []; T = []; per = []; info = []; cnt = []; good = []
    for q in P:
        r = q['rows'].copy(); r[:, 0] += n0; n0 += len(q['meta']); rows.append(r); meta.append(q['meta']); T.append(q['time']); per.append(q['per']); cnt.append(q['counts']); good.append(q['good']); info.append(q.get('info', np.zeros((0, 6))))
    r = np.concatenate(rows); d = {k: r[:, i] for i, k in enumerate(c)}; d['star'] = d['star'].astype(int); d['k'] = d['k'].astype(int); d['len'] = d['len'].astype(int)
    s = dict(meta=np.concatenate(meta), time=np.concatenate(T), per=np.concatenate(per), counts=np.concatenate(cnt), good=np.concatenate(good), info=np.concatenate(info)); return d, s

def common(d, s, ref=None, base=6.0):
    """How many times more stars of the same chip dip at this moment than usual. The real search gives the moments, also for the other modes."""
    ref = ref or (d, s); D, Q = ref; chip = lambda q: (q['meta'][:, 1] * 10 + q['meta'][:, 2]).astype(int); N = 1420; out = np.zeros(len(d['k'])); cr, cd = chip(Q)[D['star']], chip(s)[d['star']]
    for c in np.unique(cd):
        # one count per star and moment; short and long dips apart, because a long disturbance moves the centre of the box
        a = cr == c; b = cd == c; k = D['k'][a]; h = np.bincount(k, minlength=N).astype(float); g = np.convolve(h, np.ones(5), 'same'); used = np.convolve(h, np.ones(97), 'same') > 0; m = max(np.median(g[used]) if used.any() else 0, 1.)
        out[b] = g[d['k'][b]] / m * (g[d['k'][b]] > m + 5 * np.sqrt(m))
    return out

def neighbour(d, s, ref=None):
    """A star within 3 arcmin that loses more light at the same time: the dip belongs to that star."""
    D, Q = ref or (d, s); from scipy.spatial import cKDTree
    m = s['meta']; M = Q['meta']; u = lambda q: np.stack([np.cos(np.radians(q[:, 4])) * np.cos(np.radians(q[:, 3])), np.cos(np.radians(q[:, 4])) * np.sin(np.radians(q[:, 3])), np.sin(np.radians(q[:, 4]))], 1)
    X = np.column_stack([u(M)[D['star']] / np.radians(3 / 60), D['k'] / 3.]); Y = np.column_stack([u(m)[d['star']] / np.radians(3 / 60), d['k'] / 3.]); L = D['depth'] * Q['counts'][D['star']]; l = d['depth'] * s['counts'][d['star']]; tic = M[D['star'], 0]; own = m[d['star'], 0]
    out = np.zeros(len(l), bool); near = cKDTree(X).query_ball_point(Y, 1.0)
    for i, q in enumerate(near):
        q = [j for j in q if tic[j] != own[i] and D['signal'][j] > 6]
        if q and max(L[q]) > l[i]: out[i] = True
    return out

def judge(d, s, L):
    m = s['meta'][d['star']]; shift = np.hypot(d['cx'] / d['ecx'], d['cy'] / d['ecy']); off = np.hypot(d['cx'], d['cy']) / np.maximum(np.abs(d['depth']), 1e-6)
    f = {'weak': (d['signal'] < L['signal']) | (d['white'] < L['white']), 'few points at a side': np.minimum(d['left'], d['right']) < L['side'], 'single point': d['drop_one'] < L['drop'], 'a step': d['step'] < L['step'] * np.maximum(d['white'], 1)**2, 'background': np.abs(d['bkg']) > L['bkg'],
         'image moves': (shift > L['shift']) & (off > L['offset']), 'common to the chip': d['common'] > L['common'], 'a neighbour': d['neighbour'], 'jumps up too': d['signal'] < L['up'] * d['up'], 'crowded': m[:, 9] < L['crowd'], 'too deep for a planet': (d['depth'] > np.where(np.isfinite(m[:, 8]), L['depth'], L['depth_unknown'])) | (np.nan_to_num(size(d['depth'], m[:, 8])) > L['size']), 'sides of another dip': (d['vshape'] > 1 / L['vshape'])}
    ok = np.ones(len(d['k']), bool); why = np.array(['passed'] * len(ok), dtype='U24')
    for k, v in f.items(): v = v | ~np.isfinite(v); why[ok & v] = k; ok &= ~v
    return ok, why, f

def prepare(S, modes=('real', 'upside', 'inject')):
    E = {}
    for m in modes: E[m] = load(m, S)
    for m in modes: d, s = E[m]; ref = E['real']; d['common'] = common(d, s, None if m == 'upside' else ref); d['neighbour'] = neighbour(d, s, None if m != 'inject' else ref)
    return E

def part(E, which):                  # the stars of the tuning tenth or of the test
    d, s = E; t = s['meta'][d['star'], 0].astype(np.int64) % 10 == 0; q = t if which == 'tune' else ~t; a = s['meta'][:, 0].astype(np.int64) % 10 == 0; return {k: v[q] for k, v in d.items()}, s, (a if which == 'tune' else ~a)

def injected(d, s, ok, stars):
    I = s['info']; k, D, dep, cov, l, sd = I.T; use = np.isfinite(k) & stars & (sd >= .6) & ~(np.nan_to_num(size(dep, s['meta'][:, 8])) > 22); li = np.nan_to_num(l).astype(int); exp = dep / s['per'][np.arange(len(k)), li] / SIDE[li]; hit = np.zeros(len(k), bool); passed = hit.copy(); q = np.abs(d['k'] - k[d['star']]) <= np.maximum(D[d['star']] / 2, 2); hit[d['star'][q]] = True; passed[d['star'][q & ok]] = True
    return use, exp, cov, D, dep, hit, passed

if __name__ == '__main__':
    which = sys.argv[1]; L = dict(LIM); L.update({a.split('=')[0]: float(a.split('=')[1]) for a in sys.argv[2:]})
    for S in (14, 40):
        E = prepare(S); print(f'== sector {S}, {which}')
        for m in ('real', 'upside'):
            d, s, stars = part(E[m], which); ok, why, f = judge(d, s, L); u, c = np.unique(why, return_counts=True); n = stars.sum(); print(f"{m}: {n} stars, {len(ok)} dips, passed {ok.sum()} in {len(set(d['star'][ok]))} stars, {1000 * ok.sum() / n:.2f} per 1,000 stars;", '; '.join(f'{a} {b}' for b, a in sorted(zip(c, u), reverse=True)))
        d, s, stars = part(E['inject'], which); ok, why, f = judge(d, s, L); use, exp, cov, D, dep, hit, passed = injected(d, s, ok, stars)
        if not use.any(): continue
        for a, b in ((5, 7), (7, 9), (9, 11), (11, 14), (14, 18), (18, 25)):
            q = use & (exp >= a) & (exp < b) & (cov > .8); print(f'  artificial, signal {a}-{b}: {q.sum()} dips on data, seen {hit[q].mean():.2f}, passed {passed[q].mean():.2f}')
        q = use & (exp > 11) & (cov > .8); hs = np.zeros(len(use), bool); lost = {}
        i = np.where(q[d['star']] & ~ok & (np.abs(d['k'] - s['info'][d['star'], 0]) <= np.maximum(s['info'][d['star'], 1] / 2, 2)))[0]; u, c = np.unique(why[i], return_counts=True); print('  artificial dips above 11 lost to:', dict(sorted(zip(u, c.tolist()), key=lambda z: -z[1])))
        ed = np.r_[np.arange(3, 16), 18, 21, 25]; tab = []
        for a, b in zip(ed[:-1], ed[1:]):
            for nm, h in (('1.5 to 5 hours', D < 10), ('5 to 13 hours', D >= 10)):
                q = use & (exp >= a) & (exp < b) & (cov > .8) & h; tab.append((S, nm, a, b, q.sum(), hit[q].sum(), passed[q].sum()))
        open(f'results/032_artificial_{S}_{which}.tsv', 'w').write('sector\tlength\tfrom\tto\tdips\tseen\tpassed\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in tab)); tab = []
        for sg in np.arange(6, 15.01, .5):
            r = [S, sg]
            for m in ('real', 'upside'): d, s, stars = part(E[m], which); ok, _, _ = judge(d, s, dict(L, signal=sg)); r += [int(stars.sum()), int(ok.sum()), len(set(d['star'][ok]))]
            tab.append(r)
        open(f'results/032_false_{S}_{which}.tsv', 'w').write('sector\tsignal\tstars\treal_dips\treal_stars\tstars_upside\tupside_dips\tupside_stars\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in tab))
        if which == 'test' or 'save' in sys.argv:
            for m in E: d, s = E[m]; ok, why, f = judge(d, s, L); np.savez(f'{R}checked_{S}_{m}.npz', ok=ok, why=why, tic=s['meta'][d['star'], 0].astype(np.int64), t=s['time'][d['star'], 0] + d['k'] * s['time'][d['star'], 1], **d)
