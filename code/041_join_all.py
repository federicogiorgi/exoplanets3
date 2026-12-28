# Step 041. Join the dips of one star over all sectors, and list the periods that no measurement contradicts. Rules: Text S1 of the paper
# Usage: 041_join_all.py <real | upside> [workers]     Out: processed/joined/<mode>_light.npz (light of the stars with matching dips), results/041_joined_<mode>.tsv
#        041_join_all.py exchange                      expected joins if every dip is compared with other, similar stars
# The environment variable DIP_SECTORS (for example 14,40) limits this step, and steps 035, 044 and 046, to those sectors; their outputs then end in _14_40.
# The paper uses DIP_SECTORS=14,40 throughout.
import csv, os, sys, importlib.util, collections, numpy as np
from multiprocessing import Pool
R = 'planet_data/'; ALL = R + 'processed/dips/all/'; J = R + 'processed/joined/'; RES = 'results/'; COMP = R + 'raw/tess_spoc/compact/'; STEP = np.full(30, -9); STEP[[3, 5, 8, 12, 18, 26]] = range(6); N = 1420; LIMIT = 8.0; os.makedirs(J, exist_ok=True)
ONLY = [int(s) for s in os.environ.get('DIP_SECTORS', '').split(',') if s]; TAG = ''.join(f'_{s}' for s in ONLY); SECT = sorted(int(f.split('_')[0]) for f in os.listdir(ALL) if f.endswith('_stars.npz') and (not ONLY or int(f.split('_')[0]) in ONLY)); KEEP = ('tic', 't', 'k', 'len', 'depth', 'edepth', 'signal', 'ndips', 'vshape', 'cx', 'cy', 'ecx', 'ecy', 'bkg', 'common', 'tmag', 'radius', 'teff', 'star')
def dips(mode):                      # dips that passed, at most two per star and sector
    P = []
    for S in SECT:
        z = np.load(f'{ALL}{S}_{mode}.npz'); ok = z['ok'] & (z['signal'] >= LIMIT); n = np.bincount(z['star'][ok], minlength=z['star'].max() + 1 if len(z['star']) else 1); q = ok & (n[z['star']] <= 2) & (z['ndips'] <= 3); d = {k: z[k][q] for k in KEEP}; d['sector'] = np.full(q.sum(), S); P.append(d)
    return {k: np.concatenate([p[k] for p in P]) for k in P[0]}
def match(a, i, b, j, tol=.15):      # as in step 034: depth within 3 errors plus 15%, length at most one step apart
    d1, d2 = a['depth'][i], b['depth'][j]; e = np.sqrt(a['edepth'][i]**2 + b['edepth'][j]**2 + (tol * (d1 + d2) / 2)**2); return (np.abs(d1 - d2) < 3 * e) & (np.abs(STEP[a['len'][i]] - STEP[b['len'][j]]) <= 1)
def groups(d):                       # stars with at least two matching dips in different sectors
    o = np.argsort(d['tic'], kind='stable'); t = d['tic'][o]; cut = np.where(np.diff(t))[0] + 1; G = {}
    for g in np.split(o, cut):
        if len(g) < 2 or len(set(d['sector'][g])) < 2: continue
        M = np.array([(match(d, np.full(len(g), i), d, g)) & (d['sector'][g] != d['sector'][i]) for i in g])
        if M.any(): G[int(d['tic'][g[0]])] = g
    return G
def gather(a):                       # light of the wanted stars in one sector
    S, want = a; z = np.load(f'{ALL}{S}_stars.npz'); q = np.where(np.isin(z['tic'], want))[0]; out = []
    for c in np.unique(z['chunk'][q]):
        i = q[z['chunk'][q] == c]; f = np.load(f'{COMP}s{S:04d}/{c:03d}.npz')['flux'][z['row'][i]]; out += [(int(z['tic'][k]), S, z['time'][k, 0], z['time'][k, 1], f[n]) for n, k in enumerate(i)]
    return out
def orbit(a):                        # allowed periods of one star
    tic, D, L, sign = a; n = len(D['t']); best = []; ref = max(range(n), key=lambda i: (sum(D['m'][i]), D['signal'][i])); mates = [j for j in range(n) if D['m'][ref][j]]; grp = [ref] + [j for j in range(n) if j != ref and D['m2'][ref][j]]; tr = D['t'][ref]; depth = np.median(D['depth'][grp]); H = max(D['len'][grp]) / 96; seen = []
    CV = [(S, t0, dt, sign * (f - 1.) if sign < 0 else f - 1.) for S, t0, dt, f in L]; CV = [(S, t0, dt, f, 1.4826 * np.nanmedian(np.abs(np.diff(f)[np.isfinite(np.diff(f))])) / 2**.5 if np.isfinite(np.diff(f)).any() else np.nan) for S, t0, dt, f in CV]; cand = {}
    for j in mates:
        for k in range(1, int(abs(D['t'][j] - tr) / 5) + 1): cand[round(abs(D['t'][j] - tr) / k, 4)] = abs(D['t'][j] - tr)
    for P, base in sorted(cand.items(), reverse=True):
        fit = [(ref, 0)]
        for j in grp[1:]:
            m = round((D['t'][j] - tr) / P); tol = 1.5 / 24 * (1 + abs(D['t'][j] - tr) / base)
            if m and abs(D['t'][j] - tr - m * P) <= max(tol, H): fit.append((j, m))
        if len(fit) < 2: continue
        x = np.array([m for _, m in fit], float); y = D['t'][[j for j, _ in fit]]; p, c = np.polyfit(x, y, 1) if len(fit) > 1 else (P, tr); span = max(np.ptp(y), 1.); mid = y.mean(); bad = False; tested = 0; shown = {j for j, _ in fit}
        if p < 5 or any(abs(p - q[0]) * (span / p) < .06 for q in seen): continue
        for S, t0, dt, f, sg in CV:
            for m in range(int(np.ceil((t0 - c) / p)), int(np.floor((t0 + N * dt - c) / p)) + 1):
                tc = c + m * p
                if any(abs(D['t'][j] - tc) < H + .06 for j in shown): continue
                err = 1 / 48 * (1 + 2 * abs(tc - mid) / span); k0 = (tc - t0) / dt; h = H / dt; look = []
                for s in np.arange(-err, err + .011, 1 / 48) / dt if err < .5 else ():
                    a = np.arange(max(0, int(np.ceil(k0 + s - h * .8))), min(N, int(np.floor(k0 + s + h * .8)) + 1)); b = np.r_[np.arange(max(0, int(k0 + s - h * 1.3 - 30)), max(0, int(k0 + s - h * 1.3))), np.arange(min(N, int(k0 + s + h * 1.3) + 1), min(N, int(k0 + s + h * 1.3) + 31))]; fa, fb = f[a], f[b]; na = np.isfinite(fa).sum(); nl, nr = np.isfinite(f[b[b < k0 + s]]).sum(), np.isfinite(f[b[b > k0 + s]]).sum()
                    if na < max(2, .5 * h * 1.6) or min(nl, nr) < 8: look = None; break      # next to a gap nothing is contradicted: measurements are needed on both sides, as in the search
                    look.append((np.nanmedian(fb) - np.nanmean(fa), sg / np.sqrt(na) * 1.3))
                if not look: continue
                tested += 1; dim, er = max(look)
                if dim < .5 * depth and depth - dim > 3 * er: bad = True; break
            if bad: break
        if not bad: seen.append((p, len(fit), tested, c))
    top = max((q[1] for q in seen), default=0); keep = [q for q in seen if q[1] == top]; two = [q[0] for q in keep]; other = [i for i in range(n) if i not in grp]
    r = dict(tic=tic, tmag=round(float(D['tmag'][ref]), 2), teff=float(D['teff'][ref]), radius=round(float(D['radius'][ref]), 3), sectors=len(L), dips=len(grp), dip_sectors=len(set(D['sector'][grp])), depth=round(float(depth), 6), signal_best=round(float(max(D['signal'][grp])), 1), signal_second=round(float(np.sort(D['signal'][grp])[-2]) if len(grp) > 1 else 0, 1), hours=round(2 * H * 24, 1), size=round(float(np.sqrt(depth) * D['radius'][ref] * 109.1), 2), other_dips=len(other), other_depth=round(float(max(D['depth'][other])), 6) if other else '', explained=top, periods=len(keep), all_periods=len(seen), shortest=round(min(two), 4) if two else '', longest=round(max(two), 4) if two else '', tested_at_shortest=min(keep)[2] if keep else '', list=' '.join(f'{p:.4f}' for p in sorted(two)), times=' '.join(f'{D["t"][i]:.3f}' for i in sorted(grp, key=lambda i: D['t'][i])), in_sectors=' '.join(str(D['sector'][i]) for i in sorted(grp, key=lambda i: D['t'][i])))
    return r
if __name__ == '__main__':
    mode = sys.argv[1]; nw = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    if mode == 'exchange':
        d = dips('real'); rng = np.random.default_rng(41); G = {}; one = {}; st = {}
        for i, (t, s) in enumerate(zip(d['tic'].tolist(), d['sector'].tolist())): one.setdefault((t, s), []).append(i); G.setdefault(t, []).append(i)
        for S in SECT: z = np.load(f'{ALL}{S}_stars.npz'); m = z['meta']; chip = m[:, 1] * 10 + m[:, 2]; o = np.lexsort((m[:, 5], chip)); st[S] = (z['tic'], {int(t): k for k, t in enumerate(z['tic'])}, chip[o] * 100 + m[o, 5], z['tic'][o], chip * 100 + m[:, 5])
        tries = 100; tot = 0
        for i in range(len(d['tic'])):
            t, s = int(d['tic'][i]), d['sector'][i]
            for S in SECT:
                if S <= s or t not in st[S][1]: continue
                v = st[S][4][st[S][1][t]]; a, b = np.searchsorted(st[S][2], (v - .5, v + .5))
                for u in st[S][3][rng.integers(a, b, tries)]:
                    if u != t and (int(u), S) in one: tot += any(match(d, i, d, j) for j in one[(int(u), S)])
        print(f'exchange between similar stars: {tot / tries:.2f} joined pairs expected by chance, {len(SECT)} sectors'); sys.exit()
    d = dips(mode); G = groups(d); want = np.array(sorted(G)); per = collections.defaultdict(list); print(f'{mode}: {len(SECT)} sectors, {len(d["tic"])} dips that pass in {len(set(d["tic"].tolist()))} stars; {len(G)} stars with matching dips in different sectors', flush=True)
    with Pool(nw) as pool:
        for out in pool.imap_unordered(gather, [(S, want) for S in SECT]):
            for t, S, a, b, f in out: per[t].append((S, a, b, f))
        jobs = []
        for t, g in G.items():
            D = {k: d[k][g] for k in KEEP + ('sector',)}; idx = np.arange(len(g)); D['m2'] = np.array([match(D, np.full(len(g), i), D, idx) for i in idx]); D['m'] = D['m2'] & (D['sector'][:, None] != D['sector'][None]); jobs.append((t, D, sorted(per[t], key=lambda q: q[0]), -1 if mode == 'upside' else 1))
        r = pool.map(orbit, jobs, chunksize=8)
    good = [q for q in r if q['periods']]; good.sort(key=lambda q: -q['signal_second']); w = csv.DictWriter(open(f'{RES}041_joined_{mode}{TAG}.tsv', 'w', newline=''), good[0].keys() if good else ['tic'], delimiter='\t'); w.writeheader(); w.writerows(good)
    np.savez(f'{J}{mode}{TAG}_light.npz', tic=np.array([t for t in per for _ in per[t]]), sector=np.array([q[0] for t in per for q in per[t]]), t0=np.array([q[1] for t in per for q in per[t]]), dt=np.array([q[2] for t in per for q in per[t]]), flux=np.array([q[3] for t in per for q in per[t]], 'f4')); print(f'{mode}: {len(good)} joined stars with at least one allowed period; {len(r) - len(good)} contradicted')
