# Step 037. The light around the two joined dips of one star, for the figure. Usage: 037_example_dips.py <TIC>. Out: results/037_example_dips.tsv
import importlib.util, sys, numpy as np
def mod(n, p): sp = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
P0 = 'code/'; C, B = mod('c', P0 + '032_check_dips.py'), mod('b', P0 + '031_dip_search.py'); T = int(sys.argv[1]); out = []
for S in (14, 40):
    z = np.load(f'{C.R}checked_{S}_real.npz'); q = np.where((z['tic'] == T) & z['ok'])[0]; i = q[np.argmax(z['signal'][q])]; ids = [int(l.split(',')[0]) for l in open(f'planet_data/raw/tess_spoc/targets/s{S:04d}.csv') if l[0] != '#']; c = ids.index(T) // 1000; f = np.load(f'planet_data/raw/tess_spoc/compact/s{S:04d}/{c:03d}.npz'); r = int(np.where(f['meta'][:, 0] == T)[0][0])
    y = f['flux'][r]; k, D = int(z['k'][i]), int(z['len'][i]); x, inn, o, zz, side, lo, hi = B.windows(D); j = k + x; g = (j >= 0) & (j < 1420); j, x, inn, o, zz = j[g], x[g], inn[g], o[g], zz[g]; a = o & np.isfinite(y[j]); X = np.stack([np.ones(len(x)), zz, zz**2], 1); b, *_ = np.linalg.lstsq(X[a], y[j][a], rcond=None)
    for u, v in zip(x, y[j] / (X @ b)): out.append((S, T, round(float(u) / 2, 1), '' if not np.isfinite(v) else round(float(v), 6)))
open('results/037_example_dips.tsv', 'w').write('sector\ttic\thours\tlight\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in out)); print(len(out), 'points')
