# Eclipsing stars brighter than 15.5 in the AAVSO variable star index (VizieR B/vsx, Harvard mirror), by tiles; a tile that ends early is split
import urllib.request as u, urllib.parse as p, time, sys
from concurrent.futures import ThreadPoolExecutor
def ask(d, a, b):
    q = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-out.max=unlimited&Type=E*&max=%3C15.5&-out=OID,Name,Type,RAJ2000,DEJ2000,max,Period,Epoch&-sort=RAJ2000&' + p.urlencode({'DEJ2000': f'{d}..{d + 10}', 'RAJ2000': f'{a}..{b}'})
    for k in range(4):
        try: return [l for l in u.urlopen(q, timeout=90).read().decode('utf8', 'replace').splitlines() if l and l[0] != '#'][3:]
        except Exception as e: time.sleep(5 * (k + 1))
    return None
def tile(x):
    d, a, b = x; r = ask(d, a, b); last = max((float(l.split('\t')[3]) for l in r), default=a) if r is not None else a
    if r is not None and (last > b - (b - a) * .03 or (len(r) < 400 and b - a <= 15)): return r
    if b - a <= 1: print('incomplete', x, len(r or []), last, flush=True); return r or []
    m = (a + b) / 2; return tile((d, a, m)) + tile((d, m, b))
T = [(d, a, a + 60) for d in range(-90, 90, 10) for a in range(0, 360, 60)]
with ThreadPoolExecutor(4) as pool: R = list(pool.map(tile, T))
S = {l.split('\t')[0].strip(): l for r in R for l in r}; open('planet_data/raw/known_lists/vsx_eclipsing.tsv', 'w', encoding='utf8').write('OID\tName\tType\tra\tdec\tmag\tperiod\tepoch\n' + ''.join('\t'.join(c.strip() for c in l.split('\t')) + '\n' for l in S.values())); print(len(S), 'eclipsing stars')
