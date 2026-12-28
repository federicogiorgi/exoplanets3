# Step 048. Known answers, not shown to the search: known planets and candidates with periods over 13.5 days whose dips should be strong (expected signal of 10 or more, on good data) in at least
# two sectors. How many are joined, with the true period among the allowed ones? Goal: 80%. Then the published lists of stars with one or two dips. Out: results/048_known_answers.tsv
import csv, sys, importlib.util, collections, numpy as np
from multiprocessing import Pool
def mod(n, p): sp = importlib.util.spec_from_file_location(n, 'code/' + p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
C, B, K = mod('c', '032_check_dips.py'), mod('b', '031_dip_search.py'), mod('j', '041_join_all.py'); RES = K.RES; F = lambda v: float(v) if v not in ('', None, 'NA', 'nan') else np.nan; x = np.arange(1420); LEN = np.array(B.LEN)
def sector(a):                       # expected and found dips of the known objects in one sector
    S, objs = a; z = np.load(f'{K.ALL}{S}_stars.npz'); at = {int(t): i for i, t in enumerate(z['tic'])}; objs = [o for o in objs if o['tic'] in at]; out = []
    if not objs: return out
    r = np.load(f'{K.ALL}{S}_real.npz'); tim, per, ch, rw = z['time'], z['per'], z['chunk'], z['row']; by = collections.defaultdict(list)
    for i, j in enumerate(r['star']): by[int(j)].append(i)
    rk, rs, ro, rn = r['k'], r['signal'], r['ok'], r['ndips']; rwhy = r['why']; objs.sort(key=lambda o: ch[at[o['tic']]]); have = None
    for o in objs:
        i = at[o['tic']]; t0, dt = tim[i]; D = o['hours'] * 2
        if ch[i] != have: fl = np.load(f'{K.COMP}s{S:04d}/{ch[i]:03d}.npz')['flux']; have = ch[i]
        w = np.isfinite(fl[rw[i]]); l = int(np.argmin(np.abs(np.log(LEN / D)))); side = max(20, int(1.6 * LEN[l]))
        for m in range(int(np.ceil((t0 - o['t0']) / o['P'])), int(np.floor((t0 + 1420 * dt - o['t0']) / o['P'])) + 1):
            k = (o['t0'] + m * o['P'] - t0) / dt; et = np.hypot(o['e0'], m * o['eP']); q = np.abs(x - k) <= max(D / 2, .5); cov = w[q].mean() if q.any() else 0; s = min(w[(x < k - D / 2 - 1) & (x >= k - D / 2 - 1 - side)].sum(), w[(x > k + D / 2 + 1) & (x <= k + D / 2 + 1 + side)].sum()) / side
            hit = [v for v in by.get(i, []) if abs(rk[v] - k) <= max(D / 2, 2, 3 * et * 48)]; b = max(hit, key=lambda v: rs[v]) if hit else None; out.append((o['name'], S, float(o['depth'] / per[i, l] / C.SIDE[l]), bool(cov >= .8 and s >= .6 and et < .5), bool(hit), bool(any(ro[v] and rs[v] >= K.LIMIT for v in hit)), str(rwhy[b]) if hit else 'nothing found'))
    return out
if __name__ == '__main__':
    T = [dict(tic=int(q['tid']), name='TOI ' + q['toidisplay'], disp=q['tfopwg_disp'], t0=F(q['pl_tranmid']) - 2457000, e0=abs(np.nan_to_num(F(q['pl_tranmiderr1']))), P=F(q['pl_orbper']), eP=abs(np.nan_to_num(F(q['pl_orbpererr1']))), hours=F(q['pl_trandurh']), depth=F(q['pl_trandep']) / 1e6, tmag=F(q['st_tmag'])) for q in csv.DictReader(open(K.R + 'raw/nasa_toi/toi.csv'))]
    A = [o for o in T if o['P'] > 13.5 and o['disp'] in ('CP', 'KP', 'PC', 'APC') and np.isfinite(o['t0'] + o['hours'] + o['depth'])]; J = {int(r['tic']): r for r in csv.DictReader(open(RES + '041_joined_real.tsv'), delimiter='\t')}
    with Pool(12) as p: E = [e for out in p.imap_unordered(sector, [(S, A) for S in K.SECT]) for e in out]
    per = collections.defaultdict(list); [per[e[0]].append(e) for e in E]; rows = []; d = K.dips('real'); G = K.groups(d); npass = collections.Counter(d['tic'].tolist())
    for o in A:
        e = per.get(o['name'], []); good = [v for v in e if v[3]]; strong = len({v[1] for v in good if v[2] >= 10}); r = J.get(o['tic']); pl = [float(v) for v in r['list'].split()] if r else []; ok = any(abs(v / o['P'] - 1) < .002 for v in pl); np_ = len({v[1] for v in good if v[5]})
        why = 'joined, true period allowed' if ok else 'joined, true period not allowed' if r else 'contradicted' if o['tic'] in G else 'dips passed but do not match' if np_ >= 2 else 'lost in the checks: ' + collections.Counter(v[6] for v in good if v[2] >= 10 and not v[5]).most_common(1)[0][0] if strong and any(v[2] >= 10 and not v[5] for v in good) else 'too weak or no data'
        rows.append(dict(name=o['name'], tic=o['tic'], disposition=o['disp'], P=o['P'], hours=o['hours'], depth=o['depth'], tmag=o['tmag'], sectors_with_dips=len({v[1] for v in good}), sectors_with_strong_dips=strong, sectors_passed=np_, joined=int(bool(r)), true_period_allowed=int(ok), allowed_periods=len(pl), outcome=why))
    w = csv.DictWriter(open(RES + '048_known_answers.tsv', 'w', newline=''), rows[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(rows)
    for nm, g in (('known planets', ('CP', 'KP')), ('candidates', ('PC', 'APC')), ('both', ('CP', 'KP', 'PC', 'APC'))): q = [r for r in rows if r['disposition'] in g and r['sectors_with_strong_dips'] >= 2]; print(f'{nm}, P over 13.5 days, strong in two sectors: {len(q)}, joined {np.mean([r["joined"] for r in q]):.3f}, true period allowed {np.mean([r["true_period_allowed"] for r in q]):.3f}, only one period left {np.mean([r["true_period_allowed"] and r["allowed_periods"] == 1 for r in q]):.3f}')
    print('outcomes:', collections.Counter(r['outcome'] for r in q).most_common())
    N = list(csv.DictReader(open(K.R + 'processed/known_objects.tsv', encoding='utf8'), delimiter='\t')); L = collections.defaultdict(set); ns = collections.Counter(); [ns.update(np.load(f'{K.ALL}{S}_stars.npz')['tic'].tolist()) for S in K.SECT]
    for q in N:
        if q['source'] in ('Hawthorn 2024', 'arXiv:2610.24882', 'arXiv:2611.03019') and q['tic']: L[q['source'] + ' ' + ('single' if 'single' in q['name'] or 'mono' in q['note'] else 'two dips' if 'duo' in q['name'] + q['note'] else 'other')].add(int(q['tic']))
    L['TOI without a period'] = {o['tic'] for o in T if not o['P'] > 0 and o['disp'] in ('CP', 'KP', 'PC', 'APC')}
    for k, s in sorted(L.items()): m = [t for t in s if ns[t] >= 2]; print(f'{k}: {len(s)} stars, {len(m)} with light curves in at least two sectors; with a passed dip {sum(npass[t] > 0 for t in m)}, joined {sum(t in J for t in m)}')
