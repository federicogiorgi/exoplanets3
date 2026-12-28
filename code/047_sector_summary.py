# Step 047. False alarms and completeness of the dip search in every TESS sector. Condition (Text S1 of the paper): fewer than 1 false lone dip per 1,000 stars at a limit of 10,
# judged upside down on stars more than 40 degrees from the ecliptic. Out: results/047_sector_summary.tsv
import csv, glob, numpy as np
A = 'planet_data/processed/dips/all/'; RES = 'results/'; out = []; tot = {}; seen = {}
def lat(ra, de): e = np.radians(23.4393); a, d = np.radians(ra), np.radians(de); return np.abs(np.degrees(np.arcsin(np.sin(d) * np.cos(e) - np.cos(d) * np.sin(e) * np.sin(a))))
B = [0, 10, 20, 40, 60, 90.1]
for S in range(1, 87):
    st = np.load(f'{A}{S}_stars.npz'); b = lat(st['meta'][:, 3], st['meta'][:, 4]); r = dict(sector=S, stars=len(b), stars_above_40=int((b > 40).sum()))
    for m in ('upside', 'real'):
        z = np.load(f'{A}{S}_{m}.npz')
        for L in (8, 10):
            q = z['ok'] & (z['signal'] >= L); lone = np.bincount(z['star'][q], minlength=len(b)) == 1; r[f'{m}_lone_{L}'] = int(lone.sum()); r[f'{m}_lone_{L}_above_40'] = int(lone[b > 40].sum())
            for i in range(5): k = (b >= B[i]) & (b < B[i + 1]); t = tot.setdefault((m, L, i), [0, 0]); t[0] += lone[k].sum(); t[1] += k.sum()
    q = [x for x in csv.DictReader(open(f'{RES}040_sectors/{S:02d}.tsv'), delimiter='\t') if x['mode'] == 'inject' and float(x['value']) >= 10]; n = sum(int(x['stars_or_dips']) for x in q); r['artificial_over_10'] = n; r['artificial_seen'] = round(sum(int(x['dips_or_seen']) for x in q) / n, 4); r['artificial_passed'] = round(sum(int(x['stars_with_or_passed']) for x in q) / n, 4)
    r['false_per_1000_above_40'] = round(1000 * r['upside_lone_10_above_40'] / r['stars_above_40'], 3) if r['stars_above_40'] >= 1000 else ''; out.append(r)
w = csv.DictWriter(open(RES + '047_sector_summary.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out)
f = np.array([r['false_per_1000_above_40'] for r in out if r['false_per_1000_above_40'] != ''], float); s = [r['sector'] for r in out if r['false_per_1000_above_40'] != '']; print(f'{sum(r["stars"] for r in out)} light curves; {len(f)} sectors with at least 1,000 stars above 40 degrees: false lone dips per 1,000 at 10: median {np.median(f):.2f}, highest {f.max():.2f}, {int((f < 1).sum())} below 1; above 1:', [(a, float(v)) for a, v in zip(s, f) if v >= 1])
for L in (8, 10): print(f'limit {L}, per 1,000 light curves by distance from the ecliptic (0-10, 10-20, 20-40, 40-60, 60-90): upside down', ' '.join(f'{1000 * tot["upside", L, i][0] / tot["upside", L, i][1]:.2f}' for i in range(5)), '| real', ' '.join(f'{1000 * tot["real", L, i][0] / tot["real", L, i][1]:.2f}' for i in range(5)))
q = [r['artificial_passed'] for r in out]; print(f'artificial dips expected over 10: seen {np.median([r["artificial_seen"] for r in out]):.3f}, passed {np.median(q):.3f} (median of sectors; lowest {min(q):.3f} in sector {out[int(np.argmin(q))]["sector"]}, highest {max(q):.3f})')
