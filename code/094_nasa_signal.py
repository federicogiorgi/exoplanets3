# Step 094. NASA's pipeline detected TIC 68739774 (29.4916 d) from four events: our three dips of sectors 44, 45, 47 and one in the last hours of sector 20 (BTJD 1868.695). Is that one a dip of the star or of the instrument?
# Same moment on the other stars of the same camera and chip. Report: planet_data/raw/nasa_report_68739774/dvr.pdf. Out: results/094_nasa_signal.txt
import glob, numpy as np
from concurrent.futures import ThreadPoolExecutor
R = 'planet_data/'; TIC = 68739774; T0, P = 2517.5346, 29.48531; z = np.load(R + 'processed/joined/real_light.npz'); k = np.where((z['tic'] == TIC) & (z['sector'] == 20))[0][0]; t = z['t0'][k] + np.arange(1420) * z['dt'][k]; me = z['flux'][k].astype(float); g = np.isfinite(me)
END = t[g].max(); print('end of the good data', round(t[g].max(), 3), '; NASA event 1868.695; our prediction', round(T0 - 22 * P, 3), 'to', round(T0 - 22 * P - 5.11 / 48, 3), '(start of the dip)')
for a in np.where(g & (t > 1867.9))[0]: print(f'{t[a]:.3f}:{100 * (me[a] - np.nanmedian(me[g & (t > 1867.5) & (t < 1868.4)])):+.2f}', end='  ')
print()
def one(f): q = np.load(f); return q['meta'], q['flux'][:, 1100:], q['time']
with ThreadPoolExecutor(8) as ex: Q = list(ex.map(one, sorted(glob.glob(R + 'raw/tess_spoc/compact/s0020/*.npz'))))
M = np.concatenate([q[0] for q in Q]); X = np.concatenate([q[1] for q in Q]).astype(float); W = np.concatenate([q[2] for q in Q]); i = np.where(M[:, 0] == TIC)[0]; print(M.shape, 'row of the star', i, M[i[0]] if len(i) else '', W[i[0]] if len(i) else '')
np.savez(R + 'processed/verify/s20_end.npz', M=M, X=X.astype('float32'), W=W)
m0 = M[i[0]]; same = (M[:, 1] == m0[1]) & (M[:, 2] == m0[2]); out = [f"NASA's report: four events, period 29.4916 d; epoch BTJD 1868.695 (sector 20, last hours of the data), and our dips of sectors 44, 45, 47. Tests failed: depth of odd and even events (significance 0.09%), light lost more in the ring around the star than on it (core/halo 0.39). No position could be measured for the event of sector 20 ('no clean transits')."]
D, H = [], []
for r in np.where(same & (M[:, 5] < 12))[0]:
    x = W[r, 0] + np.arange(1100, 1420) * W[r, 1]; y = X[r]; g = np.isfinite(y); a, b = g & (x > 1867.5) & (x < 1868.1), g & (x > 1868.7) & (x < 1868.85)
    if a.sum() < 15 or b.sum() < 3: continue
    c = g & (x > 1868.2) & (x < 1868.85); n = c & (np.abs(x - 1868.695) < .075); o = c & ~n & (x < 1868.6); q = np.polyfit(x[c & (np.abs(x - 1868.695) > .1)], y[c & (np.abs(x - 1868.695) > .1)], 1)
    D.append((M[r, 0], M[r, 5], 100 * (np.median(y[b]) - np.median(y[a])), 100 * (y[n] - np.polyval(q, x[n])).mean(), 100 * np.std(np.diff(y[a])) / 2**.5, np.hypot((M[r, 3] - m0[3]) * np.cos(np.radians(m0[4])), M[r, 4] - m0[4])))
D = np.array(D); e = D[:, 0] == TIC; me_ = D[e][0]; near = D[np.argsort(D[:, 5])[1:41]]; br = D[np.abs(D[:, 1] - me_[1]) < 1.5]
out += [f'Our light curve (every 30 minutes): the light falls slowly by {-me_[2]:.2f}% over the last 20 hours of sector 20; a dip centered on NASA\'s moment would be {-me_[3]:.3f} +- {me_[4] * (1 / 7 + 1 / 20)**.5:.3f}% deep, against 0.090% of our dips and 0.45% of the shape fitted by NASA. No dip there.',
        f'Other stars of the same chip brighter than magnitude 12: {len(D)}; change of the light in the same hours: median {np.median(D[:, 2]):+.2f}%, middle two thirds {np.percentile(D[:, 2], 16):+.2f} to {np.percentile(D[:, 2], 84):+.2f}%; as large a fall as ours or larger: {100 * np.mean(D[:, 2] <= me_[2]):.0f}%; the 40 nearest: {100 * np.mean(near[:, 2] <= me_[2]):.0f}%, median {np.median(near[:, 2]):+.2f}%; stars of similar brightness ({len(br)}): {100 * np.mean(br[:, 2] <= me_[2]):.0f}%',
        f'Our period puts the middle of a dip at {T0 - 22 * P:.3f} +- {(.0054**2 + (22 * .0003)**2)**.5:.3f}, after the end of the data ({END:.3f}): the orbit cannot be tested in sector 20.']
print(*out, sep='\n'); open('results/094_nasa_signal.txt', 'w', encoding='utf8').write('\n'.join(out) + '\n')
