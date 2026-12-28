# Step 078. New fit of the dips shown on the review page. The first fit could stop far from the best answer (TIC 385557641). Here the depth and the slow changes of the star are solved exactly for every length, slope and middle, and all starting points are tried.
# Out: results/078_fits.tsv (new and old fit side by side), planet_data/processed/verify_plots/fits.json (used by step 045)
import csv, json, collections, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
RES = 'results/'; F = lambda v: float(v) if v not in ('', None, 'nan') else np.nan
def trap(x, T, g): u = np.abs(x); h = T / 2; f = h * (1 - g); return np.clip((h - u) / np.maximum(h - f, 1e-6), 0, 1)
def base(x, H, y, n): return np.stack([(x / 1.1)**k for k in range(n + 1)], 1)
def star(a):
    t, H, dep, D, X = a; Q = []                  # D: one (time, sector, x days, y) per dip; X: the same for moments that the search did not use
    def order(x, y):                             # slow changes of the star: the simplest curve that is enough (up to the fifth power), judged beside the dip
        side = min((x < -.6 * H).sum(), (x > .6 * H).sum()); o = np.abs(x) > .65 * H; best = None
        for n in range(0 if side < 4 else 1, 6 if side > 25 else 3 if side > 8 else 2 if side > 3 else 1): B = base(x[o], H, y, n); k, *_ = np.linalg.lstsq(B, y[o], rcond=None); r = y[o] - B @ k; v = o.sum() * np.log((r @ r) / o.sum()) + 2 * np.log(o.sum()) * n; best = (v, n) if best is None or v < best[0] else best
        return best[1]
    for tm, S, x, y in D: Q.append((tm, S, x, y, base(x, H, y, order(x, y))))
    def solve(T, g, cs):                         # one depth for all dips, one slow curve for each
        num = den = tot = 0; keep = []
        for (tm, S, x, y, B), c, w in zip(Q, cs, W): s = trap(x - c, T, g); G, *_ = np.linalg.lstsq(B, np.stack([y, s], 1), rcond=None); r = np.stack([y, s], 1) - B @ G; num -= w * (r[:, 0] @ r[:, 1]); den += w * (r[:, 1] @ r[:, 1]); tot += w * (r[:, 0] @ r[:, 0]); keep.append(G)
        d = num / den if den > 0 else 0; return (tot - num * num / den if d > 0 else tot), d, keep
    W = []
    for tm, S, x, y, B in Q: o = np.abs(x) > .65 * H; k, *_ = np.linalg.lstsq(B[o], y[o], rcond=None) if o.sum() > 6 else (np.zeros(B.shape[1]),); r = y[o] - B[o] @ k if o.sum() > 6 else y; W.append(1 / max(1.4826 * np.median(np.abs(r - np.median(r))), 1e-5)**2)
    lim = min(.45 * H, 2.5 / 24); grid = np.linspace(-lim, lim, 9); cs = np.zeros(len(Q)); best = None
    for T in H * np.array([.6, .8, 1, 1.25, 1.6]):
        for g in (.15, .5, .9):
            c0 = []
            for i in range(len(Q)):              # middle of each dip on its own
                q, w = Q[i], W[i]; v = []
                for c in grid: s = trap(q[2] - c, T, g); G, *_ = np.linalg.lstsq(q[4], np.stack([q[3], s], 1), rcond=None); r = np.stack([q[3], s], 1) - q[4] @ G; dd = -(r[:, 0] @ r[:, 1]) / max(r[:, 1] @ r[:, 1], 1e-12); v.append((r[:, 0] @ r[:, 0]) - (dd * dd * (r[:, 1] @ r[:, 1]) if dd > 0 else 0))
                c0.append(grid[int(np.argmin(v))])
            f = solve(T, g, c0)[0]
            if best is None or f < best[0]: best = (f, T, g, c0)
    u = 1 / 48; fun = lambda p: solve(H * np.clip(p[0], .3, 2.2), np.clip(p[1], .02, 1), np.clip(p[2:] * u, -lim, lim))[0] + best[0] * 10 * (max(0, .3 - p[0]) + max(0, p[0] - 2.2) + max(0, p[1] - 1) + max(0, .02 - p[1])); p0 = np.r_[best[1] / H, best[2], np.array(best[3]) / u]; sim = np.vstack([p0] + [p0 + d for d in np.diag(np.r_[.12, .15, np.full(len(Q), .5)])]); m = minimize(fun, p0, method='Nelder-Mead', options=dict(maxiter=200 * len(p0), initial_simplex=sim, xatol=2e-3, fatol=best[0] * 1e-6)); m = minimize(fun, m.x, method='Nelder-Mead', options=dict(maxiter=120 * len(p0), xatol=2e-3, fatol=best[0] * 1e-6)); T, g, cs = H * np.clip(m.x[0], .3, 2.2), np.clip(m.x[1], .02, 1), np.clip(m.x[2:] * u, -lim, lim); f, d, G = solve(T, g, cs); n = sum(len(q[2]) for q in Q); z = []; inn = []; lev = 0
    for (tm, S, x, y, B), c, k in zip(Q, cs, G): yy = y - B @ (k[:, 0] + d * k[:, 1]); z.append(dict(t=round(tm + c, 3), s=S, p=[[round(float(p) * 24, 2), round(float(q) * 1e6)] for p, q in zip(x - c, yy)])); inn += list(yy[np.abs(x - c) < .5 * T * max(1 - g, .25)]); lev += len(x)
    more = []
    for tm, S, x, y in X: B = base(x, H, y, order(x, y)); s = trap(x, T, g); k, *_ = np.linalg.lstsq(np.column_stack([B, -s]), y, rcond=None); more.append(dict(t=round(tm, 3), s=S, x=1, share=round(float(k[-1] / d), 2), p=[[round(float(p) * 24, 2), round(float(q) * 1e6)] for p, q in zip(x, y - B @ k[:-1])]))      # drawn from the moment that the period expects, not used in the fit
    return t, dict(more=[q for q in more if q['share'] > .4], tried=len(more), depth=float(d), hours=float(T * 24), slope=float(g), dips=z, rms=float(np.sqrt(f / max(n - len(p0) - 3 * len(Q), 1))), floor=float(-np.mean(inn)) if inn else float('nan'))
if __name__ == '__main__':
    L = [r for r in csv.DictReader(open(RES + '044_labels.tsv', encoding='utf8'), delimiter='\t') if r['label'] == 'open']; VD = {r['tic']: r for r in csv.DictReader(open(RES + '076_verdicts.tsv', encoding='utf8'), delimiter='\t')}; CH = {r['tic']: r for r in csv.DictReader(open(RES + '075_chance.tsv'), delimiter='\t')}; z = np.load('planet_data/processed/joined/real_light.npz'); z = {k: z[k] for k in z.files}; at = {(int(t), int(s)): i for i, (t, s) in enumerate(zip(z['tic'], z['sector']))}; J = []
    for r in L:
        H = float(r['hours']) / 24; D = []
        for tm, S in zip(r['times'].split(), r['in_sectors'].split()): i = at[int(r['tic']), int(S)]; x = z['t0'][i] + np.arange(1420) * z['dt'][i] - float(tm); y = z['flux'][i].astype(float) - 1; q = np.isfinite(y) & (np.abs(x) < max(1.1, 2 * H)); D.append((float(tm), int(S), x[q], y[q]))
        X = []; P = F(CH[r['tic']]['period']); tt = np.array([float(v) for v in r['times'].split()])
        if VD[r['tic']]['verdict'] != 'not good' and VD[r['tic']]['period'] and np.isfinite(P):      # moments that the period expects and the search did not use
            P = P if abs(P / F(VD[r['tic']]['period']) - 1) < .01 else F(VD[r['tic']]['period']); n = np.round((tt - tt[0]) / P); ok = np.abs(tt - tt[0] - n * P) < .3; P, c = np.polyfit(n[ok], tt[ok], 1) if len(set(n[ok])) > 1 else (P, tt[0])
            for S in sorted({s for t, s in at if t == int(r['tic'])}):
                i = at[int(r['tic']), S]; x0 = z['t0'][i] + np.arange(1420) * z['dt'][i]; y = z['flux'][i].astype(float) - 1; q0 = np.isfinite(y)
                for k in range(int(np.ceil((x0[0] - c) / P)), int(np.floor((x0[-1] - c) / P)) + 1):
                    x = x0 - c - k * P; q = q0 & (np.abs(x) < max(1.1, 2 * H))
                    if np.min(np.abs(tt - c - k * P)) > .3 and (np.abs(x[q]) < .4 * H).sum() >= .5 * .8 * H * 48 and min((x[q] < -.6 * H).sum(), (x[q] > .6 * H).sum()) > 8: X.append((c + k * P, S, x[q], y[q]))
        if r['tic'] == '233236594': i = at[233236594, 22]; tm = 1926.1455; x = z['t0'][i] + np.arange(1420) * z['dt'][i] - tm; y = z['flux'][i].astype(float) - 1; q = np.isfinite(y) & (np.abs(x) < max(1.1, 2 * H)); X.append((tm, 22, x[q], y[q]))      # its dip of sector 22 ends two hours before the data end (step 068)
        J.append((r['tic'], H, float(r['depth']), D, X))
    with Pool(22) as p: R = dict(p.imap_unordered(star, J, chunksize=1))
    import os; from json import dump; dump(R, open('planet_data/processed/verify_plots/fits.json', 'w')); src = 'results/'; keep = src + '078_fits.tsv'; old = {r['tic']: r for r in csv.DictReader(open(keep if os.path.exists(keep) else src + '045_shapes.tsv'), delimiter='\t')}; C = {r['tic']: r for r in csv.DictReader(open(src + '066_checks.tsv', encoding='utf8'), delimiter='\t')}; out = []
    for r in L: t = r['tic']; n, o = R[t], old[t]; od, oh = (F(o['old_depth_percent']), F(o['old_hours'])) if 'old_hours' in o else (100 * F(o['depth']), F(o['hours'])); out.append(dict(tic=t, new_depth_percent=round(100 * n['depth'], 4), old_depth_percent=round(od, 4), floor_of_the_dip_percent=round(100 * n['floor'], 4), images_depth_percent=C[t]['depth_percent'], search_depth_percent=round(100 * F(r['depth']), 4), new_hours=round(n['hours'], 2), old_hours=round(oh, 2), slope=round(n['slope'], 2), scatter=round(n['rms'], 2)))
    print('extra moments drawn:', {t: f"{len(R[t]['more'])} of {R[t]['tried']}" for t in R if R[t]['tried']}); w = csv.DictWriter(open(keep, 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out); a = np.array([(o['new_depth_percent'], o['old_depth_percent'], o['floor_of_the_dip_percent'], o['search_depth_percent'], o['new_hours'], o['old_hours']) for o in out]); rel = a[:, 0] / a[:, 2]; print(len(out), 'stars; line against the floor of the dip: old worse than 10%:', int((np.abs(a[:, 1] / a[:, 2] - 1) > .1).sum()), ', new worse than 10%:', int((np.abs(rel - 1) > .1).sum())); ch = np.abs(a[:, 0] / a[:, 1] - 1) > .1; print('depth changed by more than 10%:', [(o['tic'], o['old_depth_percent'], '->', o['new_depth_percent'], 'floor', o['floor_of_the_dip_percent'], f"{o['old_hours']}h->{o['new_hours']}h") for o, c in zip(out, ch) if c]); print('still off:', [(o['tic'], o['new_depth_percent'], o['floor_of_the_dip_percent'], o['scatter']) for o, q in zip(out, rel) if abs(q - 1) > .1])
