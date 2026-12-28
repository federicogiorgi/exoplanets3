# Step 068. TIC 233236594: is the dip of sector 22 real, and does one period hold? The same measure is made on every star of the same chip at the same moment. Out: results/068_sector22.tsv
import glob, numpy as np
R = 'planet_data/'; T0, HALF = 1926.1455, .252; M = []; me = None
def depth(x, y):                     # box against the light before (0.9 days) and after (what is left), with a line
    a = np.abs(x - T0) < .8 * HALF; b = ((x < T0 - 1.15 * HALF) & (x > T0 - 1.15 * HALF - .9)) | (x > T0 + 1.12 * HALF)
    if a.sum() < 12 or (b & (x < T0)).sum() < 20 or (b & (x > T0)).sum() < 2: return None
    p = np.polyfit(x[b], y[b], 1); r = y[b] - np.polyval(p, x[b]); return -(y[a] - np.polyval(p, x[a])).mean(), 1.4826 * np.median(np.abs(r - np.median(r))), int((b & (x > T0)).sum()), int(a.sum())
z0 = np.load(R + 'processed/dips/all/22_stars.npz'); i = int(np.where(z0['tic'] == 233236594)[0][0]); m0 = z0['meta'][i]; print('camera, chip', m0[1:3], 'mag', m0[5])
for f in sorted(glob.glob(R + 'raw/tess_spoc/compact/s0022/*.npz')):
    z = np.load(f); m = z['meta']; q = np.where((m[:, 1] == m0[1]) & (m[:, 2] == m0[2]) & (m[:, 5] < 13))[0]
    if not len(q): continue
    F = z['flux'][q]; t = z['time'][q]
    for k, j in enumerate(q):
        y = F[k] - 1.; x = t[k, 0] + np.arange(1420) * t[k, 1]; g = np.isfinite(y); d = depth(x[g], y[g])
        if d: M.append((int(m[j, 0]), m[j, 5], *d, np.hypot((m[j, 3] - m0[3]) * np.cos(np.radians(m0[4])), m[j, 4] - m0[4])))
        if m[j, 0] == 233236594: xx, yy, bb = x[g], y[g], z['bkg'][j][g]; print('data end', xx[-1], 'points after the dip', d[2], 'inside', d[3], 'depth', d[0], 'noise', d[1]); w = np.abs(xx - T0) < .45; print('light x10000', (yy[w] * 1e4).round().astype(int).tolist()); print('sky light x100', (bb[w] * 100).round(1).tolist())
A = np.array(M); s = A[:, 2] / A[:, 3]; i = int(np.where(A[:, 0] == 233236594)[0][0]); n = np.abs(A[:, 1] - m0[5]) < .75
print(len(A), 'stars of the same chip measured at the same moment; as deep as ours or deeper:', int((A[:, 2] >= A[i, 2]).sum()), '; as strong against their noise:', int((s >= s[i]).sum()), '; median depth', np.median(A[:, 2]).round(6), 'spread', (1.4826 * np.median(np.abs(A[:, 2] - np.median(A[:, 2])))).round(6), '; within 0.75 mag:', int(n.sum()), 'stars, deeper', int((A[n, 2] >= A[i, 2]).sum()), ', their spread', (1.4826 * np.median(np.abs(A[n, 2] - np.median(A[n, 2])))).round(6)); near = np.argsort(A[:, 6])[:12]; print('nearest stars: distance deg, depth', [(round(A[k, 6], 2), round(A[k, 2], 5)) for k in near])
z = np.load(R + 'processed/joined/real_light.npz'); k = np.where(z['tic'] == 233236594)[0]; k = k[np.argsort(z['sector'][k])]; LC = {int(z['sector'][j]): (z['t0'][j] + np.arange(1420) * z['dt'][j], z['flux'][j] - 1.) for j in k}; print('sectors', list(LC)); T = [1926.1455, 3338.6817, 3620.9817]; e = [.0018, .0027, .0028]
print('spacing', T[1] - T[0], T[2] - T[1], 'ratio', (T[1] - T[0]) / (T[2] - T[1])); P = np.polyfit([0, 5, 6], T, 1); print('one constant period', P[0], 'left over, hours', ((np.array(T) - np.polyval(P, [0, 5, 6])) * 24).round(1))
rows = []
for n in range(-2, 7):
    for nm, tc in (('282.3 from the two later dips', T[1] + (n - 5) * 282.3), ('constant period through all three', np.polyval(P, n))):
        s = [S for S, (x, y) in LC.items() if x[0] < tc < x[-1]]; c = [(S, int((np.isfinite(LC[S][1]) & (np.abs(LC[S][0] - tc) < .25)).sum())) for S in s]; lo = []
        for S in s:
            x, y = LC[S]; g = np.isfinite(y); x, y = x[g], y[g]
            for tt in np.arange(tc - 1.2, tc + 1.2, .05):
                a = np.abs(x - tt) < .2; b = (np.abs(x - tt) > .29) & (np.abs(x - tt) < .8)
                if a.sum() > 14 and (b & (x < tt)).sum() > 6 and (b & (x > tt)).sum() > 6: lo.append((np.median(y[b]) - y[a].mean(), round(tt - tc, 2)))
        rows.append((n, nm, round(tc, 2), c, max(lo) if lo else 'no usable data')); print(*rows[-1])
open('results/068_sector22.tsv', 'w').write('orbit\trule\texpected_day\tsector_and_points_within_6h\tdeepest_dip_within_1.2_days\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
