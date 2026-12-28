# Step 045c. Three more facts for every open star: (1) a short-period signal (box search from 0.6 to 13 days inside each sector, summed over sectors), which would mean an eclipsing pair or
# another planet; (2) the size of the star from Gaia (parallax, brightness, colour); (3) all dips of the search, also those refused, that fall on one allowed period. Out: results/045_second_look.tsv
import csv, glob, collections, importlib.util, numpy as np
from multiprocessing import Pool
sp = importlib.util.spec_from_file_location('j', 'code/041_join_all.py'); K = importlib.util.module_from_spec(sp); sp.loader.exec_module(K); RES = K.RES; F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan
PER = np.exp(np.linspace(np.log(.6), np.log(13), 700))
def flat(y, w=48):                   # light minus a running median of two days
    n = len(y); out = np.full(n, np.nan); g = np.isfinite(y); idx = np.arange(0, n, 6); med = np.array([np.nanmedian(y[max(0, i - w):i + w + 1]) if g[max(0, i - w):i + w + 1].sum() > 15 else np.nan for i in idx]); ok = np.isfinite(med)
    if ok.sum() > 3: out = y - np.interp(np.arange(n), idx[ok], med[ok])
    return out
def short(a):                        # strongest short period of one star
    t, times, H, L = a; tot = np.zeros(len(PER)); best = np.zeros((len(PER), 2)); ns = 0
    for S, t0, dt, f in L:
        x = t0 + np.arange(1420) * dt; y = flat(f - 1.); q = np.isfinite(y) & (np.min(np.abs(x[:, None] - np.array(times)[None]), 1) > H * 1.5); x, y = x[q], y[q]
        if len(y) < 300: continue
        s = 1.4826 * np.median(np.abs(y - np.median(y))); y = np.clip(y, -8 * s, 3 * s); s = y.std(); y = y - y.mean(); ns += 1
        for i, P in enumerate(PER):
            nb = int(max(12, min(P * 24, 200))); b = ((x / P % 1) * nb).astype(int); m = np.bincount(b, minlength=nb); v = np.bincount(b, y, nb); m2, v2 = m + np.roll(m, -1) + np.roll(m, 1), v + np.roll(v, -1) + np.roll(v, 1); z = np.where(m2 >= 5, -v2 / np.sqrt(np.maximum(m2, 1)) / s, 0); j = z.argmax(); tot[i] += z[j]**2; best[i] += (-v2[j] / max(m2[j], 1), 1)
    if not ns: return t, np.nan, np.nan, np.nan
    r = (tot - np.median(tot)) / (1.4826 * np.median(np.abs(tot - np.median(tot)))); i = int(r.argmax()); return t, PER[i], r[i], best[i, 0] / max(best[i, 1], 1)
if __name__ == '__main__':
    A = {r['tic']: r for r in csv.DictReader(open(RES + '044_labels.tsv', encoding='utf8'), delimiter='\t') if r['label'] == 'open'}; SH = {r['tic']: r for r in csv.DictReader(open(RES + '045_shapes.tsv'), delimiter='\t')}; z = np.load(K.J + 'real_light.npz'); z = {k: z[k] for k in z.files}; per = collections.defaultdict(list)
    for i, t in enumerate(z['tic'].tolist()):
        if str(t) in A: per[str(t)].append((int(z['sector'][i]), float(z['t0'][i]), float(z['dt'][i]), z['flux'][i].astype(float)))
    with Pool(14) as p: R = {q[0]: q[1:] for q in p.map(short, [(t, [float(v) for v in r['times'].split()], float(r['hours']) / 48, per[t]) for t, r in A.items()], chunksize=2)}
    G = {}; pos = np.array([(float(r['ra']), float(r['dec'])) for r in A.values()]); ids = list(A); mine = {}
    for f in glob.glob(K.R + 'raw/gaia_dr4_joined/sources_*.csv'):
        for r in csv.DictReader(open(f)):
            d = np.hypot((pos[:, 0] - float(r['ra'])) * np.cos(np.radians(pos[:, 1])), pos[:, 1] - float(r['dec'])) * 3600; i = int(d.argmin())
            if d[i] < 4 and (ids[i] not in mine or F(r['phot_g_mean_mag']) < F(mine[ids[i]]['phot_g_mean_mag'])): mine[ids[i]] = r
    rv = {r['source_id']: r for f in glob.glob(K.R + 'raw/gaia_dr4_joined/rvs_*.csv') for r in csv.DictReader(open(f))}
    dip = {t: [] for t in A}; want = np.array([int(t) for t in A])
    for S in K.SECT:
        q = np.load(f'{K.ALL}{S}_real.npz'); tic = q['tic']; i = np.where(np.isin(tic, want))[0]
        if len(i): qt, qs, qd = q['t'], q['signal'], q['depth']; [dip[str(int(tic[k]))].append((float(qt[k]), float(qs[k]), float(qd[k]))) for k in i]
    out = []
    for t, r in A.items():
        g = mine.get(t, {}); c, m, x = F(g.get('bp_rp')), F(g.get('phot_g_mean_mag')), F(g.get('parallax')); T = 5040 / (.4929 + .5092 * c - .0353 * c * c) if np.isfinite(c) else np.nan; MG = m + 5 * np.log10(x / 100) if x > 0 else np.nan; tr = T if np.isfinite(T) else np.nan; BC = -.0 - 8.5e-9 * (tr - 5900)**2 if np.isfinite(tr) else np.nan; rad = np.sqrt(10**(-.4 * (MG + BC - 4.67))) / (tr / 5772)**2 if np.isfinite(MG + tr) else np.nan      # rough: 10% for Sun-like stars, no dust
        v = rv.get(g.get('source_id'), {}); H = float(r['hours']) / 48; dep = float(r['depth']); tm = [float(u) for u in r['times'].split()]; tr0 = np.median(tm); bestp = (0, '', 0)
        for p in [float(u) for u in r['list'].split()]:
            c0 = tm[0]; k = [(a - c0) / p for a, _, d in dip[t] if .5 < d / dep < 1.6]; n = sum(abs(u - round(u)) * p < H + .05 for u in k); exp = (n * p) ** 0
            if n > bestp[0]: bestp = (n, round(p, 4), len(k))
        P, z_, dd = R[t]; out.append(dict(tic=t, short_period=round(P, 4), short_strength=round(z_, 1), short_depth=round(dd, 6), dips_on_one_period=bestp[0], that_period=bestp[1], similar_dips=bestp[2], gaia_temperature=round(T) if np.isfinite(T) else '', gaia_radius=round(rad, 2), size_from_gaia_radius=round(np.sqrt(float(SH[t]['depth'])) * rad * 109.1, 1), rv_gof=v.get('rv_renormalised_gof', ''), rv_pvalue=v.get('rv_chisq_pvalue', ''), rv_amplitude=v.get('rv_amplitude_robust', ''), rv_n=v.get('rv_nb_transits', '')))
    w = csv.DictWriter(open(RES + '045_second_look.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out); print(len(out), 'open stars')
