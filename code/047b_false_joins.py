# Step 047b. How many joined stars could be false? Real light curves against the upside-down control, stars more than 40 degrees from the ecliptic, split by the number of dips that one
# period explains, for all joined stars and for each label. Out: results/047b_false_joins.tsv
import csv, collections, numpy as np
RES = 'results/'; F = lambda v: float(v) if v not in ('', None, 'nan') else np.nan
def lat(ra, de): e = np.radians(23.4393); a, d = np.radians(ra), np.radians(de); return abs(np.degrees(np.arcsin(np.sin(d) * np.cos(e) - np.cos(d) * np.sin(e) * np.sin(a))))
def read(f): return [r for r in csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t') if lat(float(r['ra']), float(r['dec'])) > 40]
R, U = read('044_labels.tsv'), read('044_labels_upside.tsv'); out = []
for lab in ('all', 'known', 'double star likely', 'wrong star or instrument likely', 'open'):
    for nm, lo, hi in (('two dips', 2, 2), ('three or more', 3, 999), ('any', 2, 999)):
        r, u = (sum((lab == 'all' or q['label'] == lab) and lo <= int(q['explained']) <= hi for q in X) for X in (R, U)); out.append(dict(label=lab, dips_on_one_period=nm, real=r, upside_down=u, false_share_at_most=round(min(1, u / r), 3) if r else ''))
w = csv.DictWriter(open(RES + '047b_false_joins.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out)
for r in out: print(f'{r["label"]:34s} {r["dips_on_one_period"]:14s} real {r["real"]:5d}  upside down {r["upside_down"]:4d}  at most {r["false_share_at_most"]} false')
