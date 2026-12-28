# Step 098. False joins by the number of sectors in which a star was observed: real light curves against the upside-down control, stars more than 40 degrees
# from the ecliptic, split by the number of dips that one period explains (as step 047b). Numbers of Section 3.9.2 of version 3. Out: results/098_false_joins_by_sectors.tsv
import csv, numpy as np
RES = 'results/'
def lat(ra, de): e = np.radians(23.4393); a, d = np.radians(ra), np.radians(de); return abs(np.degrees(np.arcsin(np.sin(d) * np.cos(e) - np.cos(d) * np.sin(e) * np.sin(a))))
def read(f): return [r for r in csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t') if lat(float(r['ra']), float(r['dec'])) > 40]
R, U = read('044_labels.tsv'), read('044_labels_upside.tsv'); out = []
for nm, lo, hi in (('two dips', 2, 2), ('three or more', 3, 999)):
    for a, b in ((2, 2), (3, 4), (5, 9), (10, 19), (20, 999), (2, 999)):
        r, u = (sum(lo <= int(q['explained']) <= hi and a <= int(q['sectors']) <= b for q in X) for X in (R, U))
        out.append(dict(dips_on_one_period=nm, sectors_observed='all' if (a, b) == (2, 999) else f'{a} or more' if b == 999 else str(a) if a == b else f'{a} to {b}', real=r, upside_down=u, upside_down_over_real=round(u / r, 3) if r else ''))
w = csv.DictWriter(open(RES + '098_false_joins_by_sectors.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out)
for r in out: print(*r.values(), sep='\t')
