# Step 031. Search one-off dips in the light curves reduced by step 030. Settings: Text S1 of the paper
# Usage: 031_dip_search.py <sector> <worker>/<workers> [real | upside | inject] [maximum chunks]
# Out: planet_data/processed/dips/<mode>/sSSSS_CCC.npz, one table of dips per chunk of 1,000 stars.
import sys, os, time, warnings, numpy as np
warnings.filterwarnings('ignore', 'All-NaN')
from scipy import fft
R = 'planet_data/'
LEN = [3, 5, 8, 12, 18, 26]          # lengths of the box in 30-minute steps: 1.5 to 13 hours
START = 6.0                          # dips are recorded from this signal on; the limits of the final list are applied later (step 032)
MOST = 8; NF = 2048
COLS = ['star', 'k', 'len', 'depth', 'edepth', 'signal', 'white', 'n_in', 'left', 'right', 'drop_one', 'step', 'bkg', 'cx', 'cy', 'ecx', 'ecy', 'vshape', 'noise', 'up', 'ndips', 'inj']

def windows(D):
    side = max(20, int(round(1.6 * D))); gap = 1; h = D // 2 + D % 2 + gap + side; x = np.arange(-h, h + 1); lo = -(D // 2); hi = lo + D - 1
    inn = (x >= lo) & (x <= hi); out = ((x < lo - gap) & (x >= lo - gap - side)) | ((x > hi + gap) & (x <= hi + gap + side)); return x, inn, out, x / h, side, lo, hi

def corr(F, ker, h, T):              # sum over j of ker(j) y(t + j), for every star and time
    k = np.zeros(NF); k[:2 * h + 1] = ker[::-1]; return fft.irfft(F * fft.rfft(k)[None], NF, axis=1)[:, h:h + T]

class Box:                           # box below a parabola fitted on both sides, for all stars and all times at once
    def __init__(s, y, w, D):
        n, T = y.shape; x, inn, out, z, side, lo, hi = windows(D); h = len(x) // 2; Fw = fft.rfft(w, NF, axis=1); Fy = fft.rfft(y * w, NF, axis=1); Fyy = fft.rfft(y * y * w, NF, axis=1)
        S = [corr(Fw, out * z**p, h, T) for p in range(5)]; Q = [corr(Fy, out * z**p, h, T) for p in range(3)]; yy = corr(Fyy, out * 1., h, T); m = corr(Fw, inn * 1., h, T); my = corr(Fy, inn * 1., h, T); zi = [corr(Fw, inn * z**p, h, T) for p in (1, 2)]
        s.n_in = np.rint(m); s.left = np.rint(corr(Fw, (out & (x < 0)) * 1., h, T)) / side; s.right = np.rint(corr(Fw, (out & (x > 0)) * 1., h, T)) / side
        ok = (s.n_in >= max(2, .6 * D)) & (s.left > .4) & (s.right > .4); mm = np.where(m > .5, m, 1); u = np.stack([np.ones_like(m), zi[0] / mm, zi[1] / mm])
        a, b, c, d, e = S; A = np.stack([a, b, c, b, c, d, c, d, e]).reshape(3, 3, n, T); C = np.empty_like(A)
        C[0, 0] = A[1, 1] * A[2, 2] - A[1, 2]**2; C[0, 1] = A[0, 2] * A[1, 2] - A[0, 1] * A[2, 2]; C[0, 2] = A[0, 1] * A[1, 2] - A[0, 2] * A[1, 1]; C[1, 1] = A[0, 0] * A[2, 2] - A[0, 2]**2; C[1, 2] = A[0, 1] * A[0, 2] - A[0, 0] * A[1, 2]; C[2, 2] = A[0, 0] * A[1, 1] - A[0, 1]**2; C[1, 0], C[2, 0], C[2, 1] = C[0, 1], C[0, 2], C[1, 2]
        det = A[0, 0] * C[0, 0] + A[0, 1] * C[0, 1] + A[0, 2] * C[0, 2]; ok &= det > 1e-6 * np.maximum(a, 1)**3; det = np.where(ok, det, 1); q = np.stack(Q); beta = np.einsum('ijnt,jnt->int', C, q) / det
        s.depth = np.where(ok, (beta * u).sum(0) - my / mm, np.nan); s.lev = np.where(ok, 1 / mm + np.einsum('int,ijnt,jnt->nt', u, C, u) / det, np.nan); s.loc = np.sqrt(np.maximum((yy - (beta * q).sum(0)) / np.maximum(a - 3, 1), 0)); s.ok = ok; s.D = D
        zz = s.depth / np.sqrt(s.lev); med = np.nanmedian(zz, 1, keepdims=True); s.glob = 1.4826 * np.nanmedian(np.abs(zz - med), 1, keepdims=True); s.err = np.maximum(np.maximum(s.glob, s.loc), 1e-7) * np.sqrt(s.lev); s.sig = np.where(ok, s.depth / s.err, 0)

def clean(y):                        # flares and other upward spikes of one or a few points are left out
    n, T = y.shape; w = np.isfinite(y); v = np.where(w, y, np.nan); d = np.full_like(v, np.nan)
    pad = np.pad(v, ((0, 0), (6, 6)), constant_values=np.nan); med = np.nanmedian(np.lib.stride_tricks.sliding_window_view(pad, 13, axis=1), axis=2); d = v - med; s = 1.4826 * np.nanmedian(np.abs(d), 1, keepdims=True); w &= ~(d > 5 * s); return np.where(w, v, 0), w.astype(float)

def details(y, w, k, D, extra):      # checks on one dip: single point, step, movement of the image, background, shape
    x, inn, out, z, side, lo, hi = windows(D); h = len(x) // 2; i = k + x; g = (i >= 0) & (i < len(y)); i, xi, zi, ii, oo = i[g], x[g], z[g], inn[g], out[g]; ww = w[i] > 0; r = {}
    a = ww & oo; b = ww & ii; X = np.stack([np.ones(len(i)), zi, zi**2], 1); beta, *_ = np.linalg.lstsq(X[a], y[i][a], rcond=None); res = y[i] - X @ beta; s = max(np.std(res[a]), 1e-7); v = -res[b]; n = len(v)
    r['drop_one'] = (v.sum() - v.max()) / max(n - 1, 1) / max(v.mean(), 1e-9) if n > 1 else 0            # share of the depth left without the deepest point
    use = a | b; chi_box = ((res[a])**2).sum() + ((v - v.mean())**2).sum(); best = np.inf
    for c in (lo - 1, lo, lo + 1, hi, hi + 1, hi + 2):                                                    # a jump instead of a dip
        Z = np.column_stack([X[use], (xi[use] >= c) * 1.]); q, rs, *_ = np.linalg.lstsq(Z, y[i][use], rcond=None); best = min(best, ((y[i][use] - Z @ q)**2).sum())
    r['step'] = (best - chi_box) / s**2 / max(use.sum(), 1) if use.sum() else 0; r['step_gain'] = (best - chi_box) / s**2
    m = np.sort(np.abs(xi[b] - (lo + hi) / 2)); q = np.abs(xi[b] - (lo + hi) / 2); half = np.median(q); r['vshape'] = v[q > half].mean() / max(v[q <= half].mean(), 1e-9) if (q > half).any() and (q <= half).any() else 1
    for name, e in extra.items():
        e = e[i]; f = np.isfinite(e); aa, bb = a & f, b & f
        if aa.sum() < 8 or bb.sum() < 1: r[name], r['e' + name] = 0, 1; continue
        p, *_ = np.linalg.lstsq(X[aa], e[aa], rcond=None); t = e - X @ p; sd = max(1.4826 * np.median(np.abs(t[aa])), np.std(t[aa]) * .7, 1e-9); r[name] = t[bb].mean(); r['e' + name] = sd * np.sqrt(1 / bb.sum() + 1 / aa.sum() * 2)
    return r

def b_depth(bx, arg, j, i): return np.array([bx[arg[j, t]].depth[j, t] for t in i])

def search(flux, bkg, cx, cy, sign=1, inj=None):
    y0 = sign * (flux - 1.).astype(float); y, w = clean(y0); bx = [Box(y, w, D) for D in LEN]; sig = np.stack([b.sig for b in bx]); T = y.shape[1]; up = -np.stack([np.nanmin(b.sig, 1) for b in bx]).min(0); up = np.maximum(up, 0); rows = []
    best = sig.max(0); arg = sig.argmax(0); cand = np.where(best.max(1) >= START)[0]
    for j in cand:
        q = best[j].copy(); found = []
        for _ in range(MOST):
            k = int(q.argmax())
            if q[k] < START: break
            l = arg[j, k]; D = LEN[l]; found.append((k, l)); r = D // 2 + D % 2 + 4; q[max(0, k - r):k + r + 1] = 0; e = max(20, int(1.6 * D)) + D; side = np.arange(max(0, k - e), min(T, k + e + 1)); q[side] = np.where(b_depth(bx, arg, j, side) < .6 * bx[l].depth[j, k], 0, q[side])
        for k, l in found:
            b = bx[l]; d = details(y[j], w[j], k, LEN[l], {'bkg': bkg[j], 'cx': cx[j], 'cy': cy[j]})
            rows.append([j, k, LEN[l], b.depth[j, k], b.err[j, k], b.sig[j, k], b.depth[j, k] / max(b.loc[j, k] * np.sqrt(b.lev[j, k]), 1e-9), b.n_in[j, k], b.left[j, k], b.right[j, k], d['drop_one'], d['step_gain'], d['bkg'] / d['ebkg'], d['cx'], d['cy'], d['ecx'], d['ecy'], d['vshape'], b.glob[j, 0], up[j], len(found), 0 if inj is None else inj[j]])
    per = np.stack([b.glob[:, 0] / np.sqrt(b.D) for b in bx], 1); good = np.stack([b.ok.sum(1) for b in bx], 1); return np.array(rows, 'f8').reshape(-1, len(COLS)), per, good, bx

def shape(t, D, b=.3):               # rounded transit: short slopes, limb darkening
    u = np.abs(t) / (D / 2); ing = .12; full = np.clip((1 + ing / 2 - u) / ing, 0, 1); return full * (1 - .25 * (1 - np.sqrt(np.clip(1 - np.minimum(u, 1)**2, 0, 1))))

def inject(flux, per, rng):          # one artificial dip per star; its signal is aimed at 5 to 25, so that the limit of the search is well covered
    n, T = flux.shape; f = flux.copy(); info = np.full((n, 6), np.nan)
    for j in range(n):
        ok = np.where(np.isfinite(f[j]))[0]
        if len(ok) < 200: continue
        D = np.exp(rng.uniform(np.log(3), np.log(26))); l = int(np.argmin(np.abs(np.log(np.array(LEN) / D)))); depth = np.exp(rng.uniform(np.log(5), np.log(25))) * per[j, l]
        if not np.isfinite(depth) or depth > .03: continue
        k = rng.uniform(ok[0], ok[-1]); fine = np.stack([shape(np.arange(T) - k + o, D) for o in (-.4, -.2, 0, .2, .4)]).mean(0); f[j] = f[j] * (1 - depth * fine); a = np.abs(np.arange(T) - k) < D / 2; g = np.isfinite(flux[j]); x = np.arange(T) - k; sd = max(20, int(1.6 * LEN[l])); info[j] = k, D, depth, g[a].sum() / max(a.sum(), 1), l, min(g[(x < -D / 2 - 1) & (x >= -D / 2 - 1 - sd)].sum(), g[(x > D / 2 + 1) & (x <= D / 2 + 1 + sd)].sum()) / sd
    return f, info

def one(S, c, mode):                 # one chunk of 1,000 stars; returns False if there was nothing to do
    o = f'{R}processed/dips/{mode}/s{S:04d}_{c:03d}.npz'; src = f'{R}raw/tess_spoc/compact/s{S:04d}/{c:03d}.npz'; first = f'{R}processed/dips/real/s{S:04d}_{c:03d}.npz'
    if os.path.exists(o) or not os.path.exists(src) or (mode == 'inject' and not os.path.exists(first)): return False
    t0 = time.time(); z = np.load(src); flux, bkg, cx, cy, meta, tm = (z[k] for k in ('flux', 'bkg', 'cx', 'cy', 'meta', 'time')); info = None
    if mode == 'inject': flux, info = inject(flux.astype(float), np.load(first)['per'], np.random.default_rng(S * 1000 + c))
    rows, per, good, _ = search(flux, bkg, cx, cy, -1 if mode == 'upside' else 1); np.savez(o + '.tmp.npz', rows=rows, cols=np.array(COLS), meta=meta, time=tm, per=per, good=good, err=z['err'], counts=z['counts'], **({} if info is None else {'info': info})); os.replace(o + '.tmp.npz', o)
    print(f'{mode} s{S} chunk {c}: {len(rows)} dips in {len(set(rows[:, 0]))} stars, {time.time() - t0:.0f} s', flush=True); return True

if __name__ == '__main__':
    S = int(sys.argv[1]); wk, W = map(int, sys.argv[2].split('/')); mode = sys.argv[3] if len(sys.argv) > 3 else 'real'; most = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9; os.makedirs(f'{R}processed/dips/{mode}', exist_ok=True); done = 0
    for c in range(wk, 1000, W):
        done += one(S, c, mode)
        if done >= most: break
