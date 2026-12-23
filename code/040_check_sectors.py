# Step 040. The frozen checks of step 032 on every complete sector, all stars. Usage: 040_check_sectors.py <worker>/<workers> [once]
# Out: planet_data/processed/dips/all/<sector>_<mode>.npz (dips), <sector>_stars.npz (which stars, where they are stored)
#      results/040_sectors/<sector>.tsv (artificial dips found and passed, false dips by limit)
import csv, os, sys, time, importlib.util, numpy as np
sp = importlib.util.spec_from_file_location('c', 'code/032_check_dips.py'); C = importlib.util.module_from_spec(sp); sp.loader.exec_module(C)
R = 'planet_data/'; OUT = R + 'processed/dips/all/'; RES = 'results/040_sectors/'; os.makedirs(OUT, exist_ok=True); os.makedirs(RES, exist_ok=True); w, W = map(int, sys.argv[1].split('/')); MODES = ('real', 'upside', 'inject')
NC = {S: -(-sum(l[0] != '#' for l in open(f'{R}raw/tess_spoc/targets/s{S:04d}.csv')) // 1000) for S in range(1, 87)}
def complete(S): return all(sum(f.startswith(f's{S:04d}_') and 'tmp' not in f for f in N[m]) == NC[S] for m in MODES)
def do(S):
    t0 = time.time(); E = C.prepare(S); tab = []; q0 = E['real'][1]; n = [len(np.load(f'{C.R}real/s{S:04d}_{c:03d}.npz')['meta']) for c in range(NC[S])]
    np.savez(f'{OUT}{S}_stars.npz', tic=q0['meta'][:, 0].astype(np.int64), chunk=np.repeat(np.arange(NC[S]), n), row=np.concatenate([np.arange(k) for k in n]), meta=q0['meta'], time=q0['time'], per=q0['per'].astype('f4'), counts=q0['counts'])
    for m in MODES:
        d, s = E[m]; ok, why, _ = C.judge(d, s, C.LIM); tic = s['meta'][:, 0].astype(np.int64); np.savez(f'{OUT}{S}_{m}.npz', ok=ok, why=why, tic=tic[d['star']], t=s['time'][d['star'], 0] + d['k'] * s['time'][d['star'], 1], tmag=s['meta'][d['star'], 5], radius=s['meta'][d['star'], 8], teff=s['meta'][d['star'], 6], **d)
        ns = len(tic)
        if m != 'inject':
            for sg in np.arange(6, 15.01, .5):
                o, _, _ = C.judge(d, s, dict(C.LIM, signal=sg)); per = np.bincount(d['star'][o], minlength=ns); tab.append((S, m, 'signal over', sg, ns, int(o.sum()), int((per > 0).sum()), int((per == 1).sum())))
        else:
            use, ex, cov, D, dep, hit, passed = C.injected(d, s, ok, np.ones(ns, bool))
            for a, b in zip([5, 7, 8, 9, 10, 11, 12, 14, 18], [7, 8, 9, 10, 11, 12, 14, 18, 25]):
                q = use & (ex >= a) & (ex < b) & (cov > .8); tab.append((S, m, 'expected from', a, int(q.sum()), int(hit[q].sum()), int(passed[q].sum()), b))
    open(f'{RES}{S:02d}.tsv.part', 'w').write('sector\tmode\twhat\tvalue\tstars_or_dips\tdips_or_seen\tstars_with_or_passed\tone_dip_or_upto\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in tab)); os.replace(f'{RES}{S:02d}.tsv.part', f'{RES}{S:02d}.tsv')
    g = lambda m, v: next(r for r in tab if r[1] == m and r[3] == v); q = [r for r in tab if r[1] == 'inject' and r[3] >= 10]; print(f'sector {S}: {ns} stars; upside-down dips per 1,000 stars: {1000 * g("upside", 8)[5] / ns:.2f} at 8, {1000 * g("upside", 10)[5] / ns:.2f} at 10; stars with a dip that passes at 8: {g("real", 8)[6]}; artificial dips over 10: seen {sum(r[5] for r in q) / sum(r[4] for r in q):.3f}, passed {sum(r[6] for r in q) / sum(r[4] for r in q):.3f}; {time.time() - t0:.0f} s', flush=True)
while True:
    N = {m: os.listdir(C.R + m) for m in MODES}; left = [S for S in range(1, 87) if S % W == w and not os.path.exists(f'{RES}{S:02d}.tsv')]; did = 0
    for S in left:
        if complete(S):
            try: do(S); did += 1
            except Exception as e: print('sector', S, 'error', repr(e)[:300], flush=True)
    if not left or 'once' in sys.argv: break
    if not did: time.sleep(120)
