# Step 067. How often does a false neighbour, put near a confirmed planet, seem to explain the lost light better than the planet's star? Out: results/067_place_calibration.tsv
import csv, glob, os, collections, numpy as np
from multiprocessing import Pool
V = 'planet_data/processed/'; RES = 'results/'; YY, XX = np.mgrid[:11, :11]; gauss = lambda x, y, s: np.exp(-((XX - x)**2 + (YY - y)**2) / 2 / s**2); ANG = np.radians(np.arange(0, 360, 20)); SEP = (3, 5, 8, 12, 20)
def one(f):
    p = V + 'verify_plots/' + os.path.basename(f)
    if not os.path.exists(p): return None
    z = np.load(p); w = np.load(f)['w']; M = np.linalg.inv(w[4:].reshape(2, 2)) / 3600; X0, Y0 = float(z['X0']), float(z['Y0']); m = np.hypot(XX - X0, YY - Y0) < 4.3; d, s = (z['diff'] / z['sd'])[m], z['sd'][m]
    def cost(x, y): A = np.column_stack([1 / s, gauss(x, y, .75)[m] / s]); k, *_ = np.linalg.lstsq(A, d, rcond=None); r = d - A @ k; return r @ r if k[1] > 0 else d @ d
    base = cost(X0, Y0); G = min(cost(X0 + a, Y0 + b) for a in np.arange(-.6, .61, .2) for b in np.arange(-.6, .61, .2)); chi = max(G / (m.sum() - 4), 1); return os.path.basename(f).split('_')[0], [[(base - cost(*(np.array([X0, Y0]) + M @ np.array([r * np.sin(a), r * np.cos(a)])))) / chi for a in ANG] for r in SEP]
if __name__ == '__main__':
    g = {r['tic']: r['group'] for r in csv.DictReader(open(RES + '060_star_list.tsv'), delimiter='\t')}; fs = [f for f in glob.glob(V + 'verify/*.npz') if g.get(os.path.basename(f).split('_')[0]) == 'control planet']; T = collections.defaultdict(list)
    with Pool(16) as p: [T[r[0]].append(r[1]) for r in p.map(one, fs) if r]
    A = np.array([np.sum(v, 0) for t, v in T.items() if t not in ('261136679',)]); out = []
    for i, r in enumerate(SEP):
        for lim in (3, 5, 10, 20, 40, 100): out.append((r, lim, len(A), round(float((A[:, i] > lim).mean()), 3), round(float((A[:, i] > lim).any(1).mean()), 3)))
    open(RES + '067_place_calibration.tsv', 'w').write('false_neighbour_arcsec\tbetter_by_more_than\tconfirmed_planets\tshare_of_directions\tshare_with_any_direction\n' + ''.join('\t'.join(map(str, o)) + '\n' for o in out)); [print(*o) for o in out]
