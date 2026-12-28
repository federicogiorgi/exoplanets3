# Step 062. Measures on the images of step 061: is the dip there, how deep and long, and at which star is the light lost. Out: results/062_dips_measured.tsv, planet_data/processed/verify_plots/ (tables for the sheets)
import csv, glob, os, re, sys, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize, least_squares
V = 'planet_data/processed/verify/'; RES = 'results/'; GD = 'planet_data/raw/gaia_dr4_verify/'; F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan; YY, XX = np.mgrid[:11, :11]
def shape(x, T, g, c, ex):           # dip of depth 1, averaged over the exposure
    s = 0
    for o in (-.4, -.2, 0, .2, .4): u = np.abs(x - c + o * ex); h = T / 2; f = h * (1 - g); s = s + np.clip((h - u) / max(h - f, 1e-4), 0, 1) / 5
    return s
def fitdip(x, y, H, ex, fixed=None, deg=2):      # depth and curve of the star solved exactly, for each length, slope and middle: this fit cannot get lost
    P = np.stack([x**k for k in range(deg + 1)], 1)
    def solve(p): A = np.column_stack([P, -shape(x, *p, ex)]); b, *_ = np.linalg.lstsq(A, y, rcond=None); r = y - A @ b; return (r * r).sum() + (1e3 if b[-1] < 0 else 0), b, A, r
    if fixed is None:
        G = [(T, g, c) for T in H * np.array([.5, .7, .85, 1, 1.2, 1.5]) for g in (.15, .5, .9) for c in H * np.linspace(-.35, .35, 8)]; s = np.array([solve(p)[0] for p in G]); best = None
        for i in np.argsort(s)[:3]:
            m = minimize(lambda p: solve((abs(p[0]) * H + 1e-3, min(max(p[1], .02), 1), p[2] * H))[0] + 1e-3 * s.min() * (max(0, p[1] - 1) + max(0, .02 - p[1])) * 100, (G[i][0] / H, G[i][1], G[i][2] / H), method='Nelder-Mead', options=dict(maxiter=300, xatol=1e-3, fatol=1e-9 * s.min()))
            if best is None or m.fun < best.fun: best = m
        p = (abs(best.x[0]) * H + 1e-3, min(max(best.x[1], .02), 1), best.x[2] * H)
    else: p = fixed
    _, b, A, r = solve(p); n = len(y); sg = 1.4826 * np.median(np.abs(r - np.median(r))); k = max(1, int(round(.083 / np.median(np.diff(x))))); m = n // k; red = max(1, np.std(r[:m * k].reshape(m, k).mean(1)) / (r.std() / np.sqrt(k))) if m > 5 else 1; cov = np.linalg.pinv(A.T @ A) * max(sg, r.std())**2; return b[-1], np.sqrt(cov[-1, -1]) * red, p, b, r, sg, red
gauss = lambda x, y, s: np.exp(-((XX - x)**2 + (YY - y)**2) / 2 / s**2) / (2 * np.pi * s * s)
def one(a):
    f, r, src = a; z = np.load(f)
    if 'empty' in z.files: return None
    t, ok, im, H, tm = z['t'], z['ok'], z['images'].astype(float), float(z['H']), float(z['tm']); S = int(os.path.basename(f).split('_')[1]); ex = np.median(np.diff(t)); y3 = z['a3']; W = max(.9, 1.9 * H); q = ok & np.isfinite(y3) & (np.abs(t - tm) < W); out = dict(tic=r['tic'], group=r['group'], sector=S, camera=str(z['cam']), ccd=str(z['ccd']), time=tm)
    if q.sum() < 15 or (np.abs(t[q] - tm) < H / 2).sum() < 3: return dict(out, note='too few points')
    x, y = t[q] - tm, y3[q]; m = np.median(y); y = y / m - 1; v = np.abs(np.r_[0, np.diff(y)]); keep = y < 6 * 1.4826 * np.median(np.abs(y - np.median(y))); x, y = x[keep], y[keep]; D, eD, p, b, res, sg, red = fitdip(x, y, H, ex); T, g, c = p; ap = {}
    for k in ('a1', 'a5'): w = z[k][q][keep]; w = w / np.median(w) - 1; ap[k] = fitdip(x, w, H, ex, p)[:2]
    tc = tm + c; gt = t[ok]; gap = lambda e, side: np.min(np.abs(gt[(gt > e) if side > 0 else (gt < e)] - e)) if ((gt > e) if side > 0 else (gt < e)).any() else 9; big = np.where(np.diff(gt) > .1)[0]; edges = np.r_[gt[0], gt[-1], gt[big], gt[big + 1]] if len(gt) else np.array([tc + 9]); dist = np.min(np.maximum(np.abs(edges - tc) - T / 2, 0)); inside = bool(((edges > tc - T / 2) & (edges < tc + T / 2)).any())
    # the place: image before and after, minus image during the dip
    dt = np.abs(t - tc); In = ok & (dt < max(.34 * T, 1.01 * ex)); Out = ok & (dt > .62 * T) & (dt < .62 * T + max(.9 * T, .3)); bk = z['bk']; dbk = (np.median(bk[In]) - np.median(bk[Out])) * 9 if In.any() and Out.any() else np.nan; bad = lambda why: dict(out, note=why, depth=D, e_depth=eD, hours=T * 24, slope=g, middle=tc)
    if In.sum() < 2 or Out.sum() < 6: return bad('no image comparison')
    X = np.column_stack([np.ones(Out.sum()), t[Out] - tc] + ([(t[Out] - tc)**2] if (t[Out] < tc).sum() > 5 and (t[Out] > tc).sum() > 5 else [])); C = np.linalg.pinv(X.T @ X); B = im[Out].reshape(Out.sum(), -1); beta = C @ X.T @ B; R = B - X @ beta; xi = np.column_stack([np.ones(In.sum()), t[In] - tc, (t[In] - tc)**2])[:, :X.shape[1]]; diff = (xi @ beta).mean(0) - im[In].reshape(In.sum(), -1).mean(0); lev = xi.mean(0) @ C @ xi.mean(0); sd = np.maximum(R.std(0) * np.sqrt(1 / In.sum() + lev) * red, 1e-6); diff, sd = diff.reshape(11, 11), sd.reshape(11, 11); direct = beta[0].reshape(11, 11)
    yr = (tc + 2457000 - 2457389) / 365.25; w = z['w']; ra = np.array([s[1] for s in src]); de = np.array([s[2] for s in src]); ra = ra + np.nan_to_num([s[3] for s in src]) * yr / 3.6e6 / np.cos(np.radians(de)); de = de + np.nan_to_num([s[4] for s in src]) * yr / 3.6e6; a, d, a0, d0 = np.radians(ra), np.radians(de), np.radians(w[2]), np.radians(w[3]); cs = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0); P = np.linalg.solve(w[4:].reshape(2, 2), np.degrees(np.stack([np.cos(d) * np.sin(a - a0) / cs, (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cs]))); px, py = P[0] + w[0] - 1, P[1] + w[1] - 1; fl = 10**(-.4 * (np.array([s[5] for s in src]) - 10)); me = next(i for i, s in enumerate(src) if s[7])
    near = (np.hypot(XX - px[me], YY - py[me]) < 3.2); scene = lambda q: sum(fl[i] * gauss(px[i] + q[0], py[i] + q[1], q[2]) for i in range(len(src)) if abs(px[i] - 5) < 9 and abs(py[i] - 5) < 9)
    def cost(q): A = np.column_stack([np.ones(near.sum()), scene(q)[near]]); k, *_ = np.linalg.lstsq(A, direct[near], rcond=None); return (direct[near] - A @ k) / direct[near].max()
    s0 = min((least_squares(cost, (dx, dy, .75), bounds=((-1.2, -1.2, .45), (1.2, 1.2, 1.4))) for dx in (0, .4) for dy in (0, .3)), key=lambda q: q.cost); dx, dy, sg0 = s0.x; A = np.column_stack([np.ones(near.sum()), scene(s0.x)[near]]); scale = np.linalg.lstsq(A, direct[near], rcond=None)[0][1]; X0, Y0 = px[me] + dx, py[me] + dy; ix, iy = int(round(float(z['x0']))), int(round(float(z['y0']))); box = (np.abs(XX - ix) <= 1) & (np.abs(YY - iy) <= 1); own = (fl[me] * gauss(X0, Y0, sg0))[box].sum() * scale; f3 = direct[box].sum(); share = min(own / f3, 1.2)
    big3 = np.hypot(XX - X0, YY - Y0) < 4.3; dd = lambda q: ((diff - q[0] - q[1] * gauss(q[2], q[3], q[4])) / sd)[big3]; amp = max((diff * box).sum(), 1e-6); fits = [least_squares(dd, (0, amp, sx, sy, sg0), bounds=((-np.inf, 0, -1, -1, sg0 * .75), (np.inf, np.inf, 11, 11, sg0 * 1.35))) for sx, sy in {(round(X0, 2), round(Y0, 2)), tuple(float(v) for v in np.unravel_index(np.argmax(np.where(big3, diff / sd, -9)), (11, 11))[::-1])}]; q = min(fits, key=lambda q: q.cost); ndf = big3.sum() - 5; chi = max(2 * q.cost / ndf, 1); cov = np.linalg.pinv(q.jac.T @ q.jac) * chi; cx, cy = q.x[2:4]; ex_, ey = np.sqrt(np.diag(cov)[2:4]); off = np.hypot(cx - X0, cy - Y0); e_off = np.hypot(ex_ * (cx - X0), ey * (cy - Y0)) / max(off, 1e-6)
    hyp = []
    for i in range(len(src)):        # could the light come from this star?
        xx, yy = px[i] + dx, py[i] + dy
        if not (-.5 < xx < 10.5 and -.5 < yy < 10.5) or np.hypot(xx - X0, yy - Y0) > 4: continue
        A = np.column_stack([1 / sd[big3], (gauss(xx, yy, q.x[4]) / sd)[big3]]); k, *_ = np.linalg.lstsq(A, (diff / sd)[big3], rcond=None); need = k[1] / (scale * fl[i])
        if k[1] > 0 and (need < 1.3 or i == me): hyp.append((((diff / sd)[big3] - A @ k).dot((diff / sd)[big3] - A @ k) / chi, i, need, np.hypot(cx - xx, cy - yy)))
    hyp.sort(); mine = next((h for h in hyp if h[1] == me), (np.nan, me, np.nan, np.nan)); top = hyp[0] if hyp else mine; os.makedirs(V + '../verify_plots', exist_ok=True); np.savez(V + '../verify_plots/' + os.path.basename(f), x=x * 24, y=y, model=np.stack([np.ones_like(x), x, x * x], 1) @ b[:3], dip=-b[-1] * shape(x, *p, ex), diff=diff, sd=sd, direct=direct, X0=X0, Y0=Y0, cx=cx, cy=cy, px=px + dx, py=py + dy, fl=fl, tm=tm, S=S)
    return dict(out, depth=D, e_depth=eD, strength=D / eD, hours=T * 24, slope=g, middle=tc, red_noise=red, depth_1px=ap['a1'][0], e_1px=ap['a1'][1], depth_5px=ap['a5'][0], e_5px=ap['a5'][1], share=share, true_depth=D / share, gap_days=dist, gap_inside=int(inside), background_step=dbk / f3 / D if D else np.nan, offset=off, e_offset=e_off, east=3600 * (w[4:].reshape(2, 2) @ np.array([cx - X0, cy - Y0]))[0], north=3600 * (w[4:].reshape(2, 2) @ np.array([cx - X0, cy - Y0]))[1], e_sky=21 * np.hypot(ex_, ey) / 2**.5, place_strength=q.x[1] / np.sqrt(cov[1, 1]), best_source=src[top[1]][0], best_is_star=int(top[1] == me), better_by=mine[0] - top[0], best_distance_arcsec=np.hypot(px[top[1]] - px[me], py[top[1]] - py[me]) * 21, best_g=src[top[1]][6], best_needs_depth=top[2], shift=np.hypot(dx, dy), psf=sg0, note='')
def surroundings(L):
    from scipy.spatial import cKDTree
    u = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], 1); G = {}
    for f in glob.glob(GD + 'around_*.csv'):
        for r in csv.DictReader(open(f)): G[r['source_id']] = r
    G = list(G.values()); tree = cKDTree(u(np.array([F(g['ra']) for g in G]), np.array([F(g['dec']) for g in G]))); S = {}
    for r in L:
        q = u(np.array([F(r['ra'])]), np.array([F(r['dec'])]))[0]; s = []
        for i in tree.query_ball_point(q, np.radians(84 / 3600)): g = G[i]; m = F(g['phot_rp_mean_mag']); s.append([g['source_id'], F(g['ra']), F(g['dec']), F(g['pmra']), F(g['pmdec']), m if np.isfinite(m) else F(g['phot_g_mean_mag']) - .6, F(g['phot_g_mean_mag']), 0, np.degrees(np.linalg.norm(tree.data[i] - q)) * 3600])
        back = lambda v: np.hypot((v[1] - np.nan_to_num(v[3]) * 16 / 3.6e6 / np.cos(np.radians(v[2])) - F(r['ra'])) * np.cos(np.radians(v[2])), v[2] - np.nan_to_num(v[4]) * 16 / 3.6e6 - F(r['dec'])) * 3600      # place in the year 2000, the one of the TESS catalogue: some stars move by several arcsec
        c = sorted((v for v in s if back(v) < 3), key=lambda v: v[6])
        if c: c[0][7] = 1
        else: s.append(['no Gaia entry', F(r['ra']), F(r['dec']), 0, 0, F(r['tmag']), np.nan, 1, 0])
        S[r['tic']] = s
    return S
if __name__ == '__main__':
    L = list(csv.DictReader(open(RES + '060_star_list.tsv'), delimiter='\t')); src = surroundings(L); by = {r['tic']: r for r in L}; J = [(f, by[t], src[t]) for f in sorted(glob.glob(V + '*.npz')) if (t := os.path.basename(f).split('_')[0]) in by]
    with Pool(20) as p: R = [r for r in p.imap(one, J, chunksize=4) if r]
    keys = list(max(R, key=len)); w = csv.DictWriter(open(RES + '062_dips_measured.tsv', 'w', newline=''), keys, delimiter='\t', restval=''); w.writeheader(); [w.writerow({k: (f'{v:.6g}' if isinstance(v, (float, np.floating)) and k not in ('time', 'middle') else f'{v:.4f}' if k in ('time', 'middle') else v) for k, v in r.items()}) for r in R]; print(len(R), 'dips measured of', len(J), '; not measurable:', sum(bool(r.get('note')) for r in R))
