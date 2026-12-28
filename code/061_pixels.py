# Step 061. Every dip of step 060 measured again from the TESS full-frame images: own aperture light at full time resolution, and the place where the light is lost.
# Usage: 061_pixels.py <worker>/<workers> [groups, comma separated]    Only positions are sent (TESScut). The images are not kept.
# Out: planet_data/processed/verify/<tic>_<sector>_<time>.npz (light, difference image, place), read by step 062
import csv, io, os, sys, time, zipfile, urllib.request, numpy as np
from concurrent.futures import ThreadPoolExecutor
OUT = 'planet_data/processed/verify/'; os.makedirs(OUT, exist_ok=True); RES = 'results/'; N = 11
def cards(x, i):
    b = b''
    while True:
        c = x[i:i + 2880]; i += 2880; b += c
        if any(c[j:j + 8] == b'END     ' for j in range(0, 2880, 80)): break
    return {b[j:j + 8].decode().strip(): b[j + 10:j + 80].decode('ascii', 'replace').split(' /')[0].strip().strip("'").strip() for j in range(0, len(b), 80) if b[j + 8:j + 9] == b'='}, i
def cut(ra, dec, S):                 # cutout of one sector: time, quality, images, linear map from sky to pixel
    u = f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.6f}&dec={dec:.6f}&y={N}&x={N}&units=px&sector={S}'
    for k in range(4):
        try: z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(u, timeout=150).read())); break
        except Exception as e: err = e; time.sleep(3 * (k + 1))
    else: raise err
    best = None
    for n in z.namelist():           # a star at the border of two chips gives two files: keep the one with more light around it
        x = z.read(n); _, i = cards(x, 0); h, i = cards(x, i); w, m = int(h['NAXIS1']), int(h['NAXIS2']); F = []
        for c in range(1, int(h['TFIELDS']) + 1): f = h[f'TFORM{c}'].strip(); q, k = int(f[:-1] or 1), f[-1]; F.append((h[f'TTYPE{c}'].strip(), {'D': '>f8', 'E': '>f4', 'J': '>i4', 'A': f'S{q}'}[k], () if k == 'A' or q == 1 else (N, N)))
        d = np.frombuffer(x, np.dtype(F), m, i); a, _ = cards(x, i + -(-w * m // 2880) * 2880); img = d['FLUX'].astype('f4'); ok = np.isfinite(d['TIME']) & (d['QUALITY'] & (1 | 2 | 4 | 8 | 16 | 32 | 128 | 512 | 4096 | 8192 | 16384) == 0) & (np.nansum(np.abs(img), (1, 2)) > 0); cd = np.array([[float(a.get(f'CD{p}_{q}', float(a.get(f'PC{p}_{q}', p == q)) * float(a.get(f'CDELT{p}', 1)))) for q in (1, 2)] for p in (1, 2)]); r = (int(ok.sum()), d['TIME'].astype(float) , d['QUALITY'].astype(int), ok, img, d['FLUX_ERR'].astype('f4'), (float(a['CRPIX1']), float(a['CRPIX2']), float(a['CRVAL1']), float(a['CRVAL2']), cd), h.get('CAMERA', a.get('CAMERA')), h.get('CCD', a.get('CCD')))
        if best is None or r[0] > best[0]: best = r
    return best[1:]
def pixel(w, ra, dec):               # sky to pixel, first pixel = 0
    a, d, a0, d0 = np.radians(ra), np.radians(dec), np.radians(w[2]), np.radians(w[3]); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0); X = np.degrees(np.cos(d) * np.sin(a - a0) / c); Y = np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c); p = np.linalg.solve(w[4], np.array([X, Y])); return p[0] + w[0] - 1, p[1] + w[1] - 1
def one(r, tm, S):
    f = f'{OUT}{r["tic"]}_{S}_{tm:.2f}.npz'
    if os.path.exists(f): return 0
    ra, dec, H = float(r['ra']), float(r['dec']), float(r['hours']) / 24; t, qual, ok, img, err, w, cam, ccd = cut(ra, dec, S); x0, y0 = pixel(w, np.array([ra]), np.array([dec])); x0, y0 = float(x0[0]), float(y0[0]); near = np.abs(t - tm) < max(2.2, 4 * H); k = near & ok
    if k.sum() < 20: np.savez(f, empty=True); return 1
    med = np.nanmedian(img[ok], 0); low = med <= np.nanpercentile(med, 25); bk = np.nanmedian(img[:, low], 1); im = img - bk[:, None, None]; yy, xx = np.mgrid[:N, :N]; ix, iy = int(round(x0)), int(round(y0)); light = {}
    for nm, R in (('a1', 0), ('a3', 1), ('a5', 2)): g = (np.abs(xx - ix) <= R) & (np.abs(yy - iy) <= R); v = np.nansum(np.where(g[None], im, 0), (1, 2)); light[nm] = v / np.nanmedian(v[ok])
    np.savez(f, t=t[near], ok=ok[near], qual=qual[near], bk=bk[near], images=im[near].astype('f4'), errs=err[near].astype('f4'), x0=x0, y0=y0, w=np.array([*w[:4], *w[4].ravel()]), cam=cam, ccd=ccd, tm=tm, H=H, **{n: v[near] for n, v in light.items()}); return 1
if __name__ == '__main__':
    k, W = map(int, sys.argv[1].split('/')); G = sys.argv[2].split(',') if len(sys.argv) > 2 else None; L = [r for r in csv.DictReader(open(RES + '060_star_list.tsv'), delimiter='\t') if not G or r['group'] in G]; J = [(r, float(t), int(s)) for r in L for t, s in zip(r['times'].split(), r['sectors'].split())][k::W]; T0 = time.time(); bad = []
    def safe(j):
        try: return one(*j)
        except Exception as e: bad.append((j[0]['tic'], j[2], repr(e)[:120])); return 0
    with ThreadPoolExecutor(4) as ex: n = sum(ex.map(safe, J))
    print(f'worker {k}: {n} dips read of {len(J)}, {len(bad)} failed, {time.time() - T0:.0f} s', bad[:3])
