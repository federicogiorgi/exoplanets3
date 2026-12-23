# Step 030. Read the TESS-SPOC light curves of a sector from the public cloud copy and keep only what the dip search needs, on a 30-minute grid.
# The original files are never written to disk. Usage: 030_fetch_light_curves.py <sector> <worker>/<workers> [threads] [maximum chunks | reverse]
import http.client, sys, os, time, numpy as np
from concurrent.futures import ThreadPoolExecutor
import threading
S = int(sys.argv[1]); w, W = map(int, sys.argv[2].split('/')); TH = int(sys.argv[3]) if len(sys.argv) > 3 else 16; MAXC = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4].isdigit() else 10**9
R = 'planet_data/raw/tess_spoc/'; OUT = os.environ.get('LC_OUT', f'{R}compact/') + f's{S:04d}/'; os.makedirs(OUT, exist_ok=True)
ids = [l.split(',')[0] for l in open(f'{R}targets/s{S:04d}.csv') if l[0] != '#']; CH = 1000
BAD = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 512 | 4096 | 8192 | 16384      # passages without a usable measurement (pointing, wheel dumps, flashes, stray light, excluded)
DT = np.dtype([('t', '>f8'), ('tc', '>f4'), ('cad', '>i4'), ('sap', '>f4'), ('sape', '>f4'), ('bkg', '>f4'), ('bkge', '>f4'), ('f', '>f4'), ('fe', '>f4'), ('q', '>i4'), ('p1', '>f8'), ('p1e', '>f4'), ('p2', '>f8'), ('p2e', '>f4'), ('c1', '>f8'), ('c1e', '>f4'), ('c2', '>f8'), ('c2e', '>f4'), ('x1', '>f4'), ('x2', '>f4')])
KEYS = ('TICID', 'CAMERA', 'CCD', 'RA_OBJ', 'DEC_OBJ', 'TESSMAG', 'TEFF', 'LOGG', 'RADIUS', 'CROWDSAP', 'CRVAL1P', 'CRVAL2P'); L = threading.local(); N = 1420
MAST = S >= 82; HOST = 'mast.stsci.edu' if MAST else 'stpubdata.s3.amazonaws.com'      # the cloud copy ends at sector 81
def key(i): return ('/api/v0.1/Download/file/?uri=mast:HLSP' if MAST else '/mast/hlsp') + f'/tess-spoc/s{S:04d}/target/{i[:4]}/{i[4:8]}/{i[8:12]}/{i[12:]}/hlsp_tess-spoc_tess_phot_{i}-s{S:04d}_tess_v1_lc.fits'
def get(i):
    for k in range(5):
        try:
            if getattr(L, 'c', None) is None: L.c = http.client.HTTPSConnection(HOST, timeout=40)
            L.c.request('GET', key(i)); r = L.c.getresponse(); x = r.read()
            if r.status == 200: return x
            if r.status in (403, 404): return None
        except Exception: pass
        L.c = None; time.sleep(.5 * 2**k)
    return b''
def head(x, i):
    h = {}
    while True:
        b = x[i:i + 2880]; i += 2880
        for j in range(0, 2880, 80):
            c = b[j:j + 80]
            if c[:8] == b'END     ': return h, i
            if c[8:9] == b'=': h[c[:8].decode().strip()] = c[10:].decode('ascii', 'replace').split(' /')[0].strip().strip("'").strip()
def num(v):
    try: return float(v)
    except Exception: return np.nan
def read(i):
    x = get(i)
    if not x: return ('missing' if x is None else 'failed'), i
    try:
        h, p = head(x, 0); g, p = head(x, p); n = int(g['NAXIS2'])
        if int(g['NAXIS1']) != DT.itemsize: return 'format', i
        d = np.frombuffer(x, DT, n, p); a, _ = head(x, p + -(-n * DT.itemsize // 2880) * 2880); h.update({k: g[k] for k in ('CROWDSAP',) if k in g}); h.update({k: a[k] for k in ('CRVAL1P', 'CRVAL2P') if k in a})
        t = d['t'].astype('f8'); cad = d['cad'].astype('i8'); f = d['f'].astype('f8'); ok = np.isfinite(t) & np.isfinite(f) & ((d['q'] & BAD) == 0)
        if ok.sum() < 200: return 'few points', i
        m = np.median(f[ok])
        if not m > 0: return 'no flux', i
        # step: images per half hour, 1, 3 or 9
        step = max(1, round(30 / (np.nanmedian(np.diff(t)) * 1440))); b = cad // step; tt = np.isfinite(t); s, a0 = np.polyfit(b[tt] - b[tt][0], t[tt] - (cad[tt] % step - (step - 1) / 2) * np.nanmedian(np.diff(t)) * (step > 1), 1)
        return 'ok', i, [num(h.get(k)) for k in KEYS], b, ok, (f / m, d['bkg'] / m, d['c1'] - d['x1'], d['c2'] - d['x2']), step, (a0, s, b[tt][0]), np.median(d['fe'][ok]) / m, m
    except Exception as e: return 'error ' + str(e)[:80], i
def chunk(c):
    fn = f'{OUT}{c:03d}.npz'
    if os.path.exists(fn): return 0
    t0 = time.time(); r = list(pool.map(read, ids[c * CH:(c + 1) * CH])); good = [q for q in r if q[0] == 'ok']; bad = [q for q in r if q[0] != 'ok']
    if sum(q[0] == 'failed' for q in bad) > 20: print(c, 'too many failures', flush=True); return 0
    b0 = int(BASE); A = np.full((4, len(good), N), np.nan, 'f4'); lost = []
    for j, q in enumerate(good):
        k = (q[3] - b0)[q[4]]; u = (k >= 0) & (k < N); k = k[u]; n = np.bincount(k, minlength=N); keep = n >= (q[6] + 1) // 2; lost.append(int((~u).sum()))
        for v in range(4):
            y = np.bincount(k, weights=np.nan_to_num(np.asarray(q[5][v], 'f8')[q[4]][u]), minlength=N); A[v, j, keep] = (y[keep] / n[keep])
    np.savez(fn + '.tmp.npz', meta=np.array([q[2] for q in good]), flux=A[0], bkg=A[1], cx=A[2], cy=A[3], time=np.array([(q[7][0] + (b0 - q[7][2]) * q[7][1], q[7][1]) for q in good]), err=np.array([q[8] for q in good]), counts=np.array([q[9] for q in good]), bad=np.array([f'{q[1]} {q[0]}' for q in bad]))
    os.replace(fn + '.tmp.npz', fn); print(f'chunk {c}: {len(good)} good, {len(bad)} not, {time.time() - t0:.0f} s, {sum(v > 0 for v in lost)} beyond the grid', flush=True); return 1
with ThreadPoolExecutor(TH) as pool:
    bf = f'{OUT}base.txt'
    if not os.path.exists(bf):
        z = [q for q in map(read, ids[:20]) if q[0] == 'ok']; b = str(min(int(q[7][2]) for q in z) - 20); open(bf, 'w').write(b)
    BASE = open(bf).read(); done = 0
    for c in (range(w, -(-len(ids) // CH), W) if 'reverse' not in sys.argv else sorted(range(w, -(-len(ids) // CH), W), reverse=True)):
        while os.path.exists('planet_data/logs/pause'): time.sleep(20)
        done += chunk(c)
        if done >= MAXC: break
