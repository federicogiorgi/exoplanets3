# Step 091. Velocities already published for the candidates (APOGEE DR17, visit by visit; VizieR III/286): could the body that crosses the star be a star?
# For each possible period the heaviest companion that the velocities allow, on a round orbit whose phase is fixed by the dips (3 standard errors; 0.1 km/s added for the survey's own limit).
# It says nothing about a fainter pair of stars hidden in the light of the star. Out: results/091_published_velocities.tsv
import csv, subprocess, numpy as np
RES = 'results/'; C = list(csv.DictReader(open(RES + '079_candidates.tsv', encoding='utf8'), delimiter='\t')); out = []
def visits(r):
    x = subprocess.run(['curl', '-s', '-m', '45', '-G', 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', '--data-urlencode', f"-c={r['ra']} {float(r['dec']):+.6f}", '-d', '-c.rs=5', '-d', '-out.max=99', '-d', '-source=III/286/allvis', '-d', '-out=JD,VHelio,e_RV'], capture_output=True, text=True).stdout; o = []
    for l in x.split('\n'):
        try: o.append([float(v) for v in l.split('\t')[:3]])
        except ValueError: pass
    return np.array([q for q in o if len(q) == 3])
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(5) as ex: V = dict(zip((r['tic'] for r in C), ex.map(visits, C)))
for r in C:
    a = V[r['tic']]
    if not len(a): continue
    M, T0 = float(r['star_mass_sun']), float(r['first_dip_btjd']) + 2457000; P = [float(p) for p in (r['possible_periods_d'] or r['period_d']).split()]; jd, v, e = a[:, 0], a[:, 1], np.hypot(a[:, 2], .1); ups = []
    for p in P if len(a) > 2 else []:
        X = np.stack([np.ones_like(jd), -np.sin(2 * np.pi * (jd - T0) / p)], 1); w = 1 / e**2; cov = np.linalg.pinv((X * w[:, None]).T @ X); g, K = cov @ (X.T @ (w * v)); chi = max(1, ((v - X @ [g, K])**2 * w).sum() / max(len(v) - 2, 1)); ups.append((abs(K) + 3 * np.sqrt(cov[1, 1] * chi)) * 1000 / 28.4329 * M**(2 / 3) * (p / 365.25)**(1 / 3))
    out.append(dict(tic=r['tic'], visits=len(a), days_covered=round(float(np.ptp(jd)), 1), spread_km_s=round(float(v.std(ddof=1)), 3) if len(a) > 1 else '', possible_periods=len(P), periods_without_a_star=sum(u < 80 for u in ups) if ups else '', heaviest_companion_jupiter=' '.join(f'{u:.0f}' for u in ups), for_periods_d=' '.join(f'{p:.1f}' for p in P) if ups else ''))
w = csv.DictWriter(open(RES + '091_published_velocities.tsv', 'w', newline='', encoding='utf8'), list(out[0]), delimiter='\t'); w.writeheader(); w.writerows(out); [print(*list(o.values())[:6]) for o in out]
# Two further tests, printed and written to results/091_two_tests.txt
R = {r['tic']: r for r in C}; T = []
# (a) TIC 63816784: one APOGEE visit and one GALAH DR3 velocity (J/MNRAS/506/150, night of 30 Jan 2017), at opposite sides of the 18.9 d orbit. The two surveys can differ by some 0.3 km/s.
r = R['63816784']; P, M, T0 = float(r['period_d']), float(r['star_mass_sun']), float(r['first_dip_btjd']) + 2457000; ja, jg, va, vg = 2459210.840, 2457784.1, -12.717, -13.764; s = lambda j: -np.sin(2 * np.pi * (j - T0) / P); star = 80 * 28.4329 / M**(2 / 3) / (P / 365.25)**(1 / 3) / 1000
K = (va - vg) / (s(ja) - s(jg)); up = max(K, 0) + 3 * .3 * 2**.5 / abs(s(ja) - s(jg)); T.append(f'TIC 63816784: phases {((ja - T0) / P) % 1:.2f} (APOGEE) and {((jg - T0) / P) % 1:.2f} (GALAH); expected change for the lightest star (80 Jupiters) {star * (s(ja) - s(jg)):+.1f} km/s, measured {va - vg:+.2f}; round orbit: heaviest companion about {up * 1000 / 28.4329 * M**(2 / 3) * (P / 365.25)**(1 / 3):.0f} Jupiter masses')
# (b) TIC 27304767: Gaia companion 1.3 arcsec away, G 18.32 against 13.25 (El-Badry et al. 2021). Can an eclipse on it make the dip? Two main-sequence stars that eclipse each other lose at most half of their light.
for extra in (0, .4, .8): f = 10**(-.4 * (18.3248 - 13.2524 - extra)); f /= 1 + f; T.append(f"TIC 27304767: companion {extra:.1f} mag redder in the TESS band gives {100 * f:.2f}% of the light, at most {50 * f:.2f}% can be lost in an eclipse of two stars; the dip is {float(R['27304767']['depth_percent']):.2f}%")
print(*T, sep='\n'); open(RES + '091_two_tests.txt', 'w', encoding='utf8').write('\n'.join(T) + '\n')
