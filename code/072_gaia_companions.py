# Step 072. (1) The ten stars that only the rule on Gaia orbits made double: how heavy is the companion that Gaia sees? (2) Gaia's signs of a hidden companion for all open stars (acceleration, resolved pairs, eclipses).
# Out: results/072_gaia_orbit_stars.tsv, results/072_gaia_signs.tsv. Only positions are sent.
import csv, glob, hashlib, os, urllib.parse, urllib.request, numpy as np
from concurrent.futures import ThreadPoolExecutor
RES = 'results/'; GD = 'planet_data/raw/gaia_dr4_verify/'; F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan; S = list(csv.DictReader(open(RES + '060_star_list.tsv'), delimiter='\t')); LB = {r['tic']: r for r in csv.DictReader(open(RES + '044_labels.tsv', encoding='utf8'), delimiter='\t')}
def ask(name, q):
    f = f'{GD}{name}_{hashlib.md5(q.encode()).hexdigest()[:10]}.csv'
    for k in range(3):
        if os.path.exists(f): break
        try:
            x = urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/sync', data=urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()), timeout=55).read().decode()
            if x.startswith('source_id'): open(f, 'w').write(x)
            else: print(name, x[-300:].replace('\n', ' '))
        except Exception as e: print(name, repr(e)[:90])
    return list(csv.DictReader(open(f))) if os.path.exists(f) else []
W = [r for r in S if r['group'] == 'gaia orbit']; C = ' or '.join(f"1=contains(point(ra, dec), circle({float(r['ra']):.6f}, {float(r['dec']):.6f}, 0.0012))" for r in W); src = f'(select source_id, ra, dec, phot_g_mean_mag, parallax from gaiadr4.gaia_source where {C})'
Q = [('orb', f'select g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.parallax, o.solution_type, o.period, o.eccentricity, o.inclination, o.semi_major_axis, o.semi_major_axis_error, o.semi_amplitude_primary, o.semi_amplitude_primary_error, o.a_thiele_innes, o.b_thiele_innes, o.f_thiele_innes, o.g_thiele_innes, o.significance from {src} as g join gaiadr4.nss_two_body_orbit as o on g.source_id = o.source_id'), ('mas', f'select g.source_id, g.ra, g.dec, m.combination_method, m.m1, m.m1_lower, m.m1_upper, m.m2, m.m2_lower, m.m2_upper, m.fluxratio, m.exoplanet_candidate_hrd_proba, m.lowmass_candidate_hrd_proba from {src} as g join gaiadr4.nss_masses as m on g.source_id = m.source_id')]
with ThreadPoolExecutor(2) as ex: O, M = ex.map(lambda a: ask(*a), Q)
near = lambda r, L: [q for q in L if np.hypot((F(q['ra']) - F(r['ra'])) * np.cos(np.radians(F(r['dec']))), F(q['dec']) - F(r['dec'])) * 3600 < 4]; out = []
for r in W:
    l = LB[r['tic']]; R_ = F(l['radius'])
    for o in near(r, O):
        A, B, f, G = (F(o[k + '_thiele_innes']) for k in 'abfg'); u = (A * A + B * B + f * f + G * G) / 2; v = A * G - B * f; a0 = np.sqrt(u + np.sqrt(max((u + v) * (u - v), 0))) if np.isfinite(u) else F(o['semi_major_axis']); P = F(o['period']) / 365.25; plx = F(o['parallax']); m = near(r, M); m1 = F(m[0]['m1']) if m else np.nan; m1 = m1 if np.isfinite(m1) else R_; fm = (a0 / plx)**3 / P**2; m2 = .05
        for _ in range(60): m2 = (fm * (m1 + m2)**2)**(1 / 3)      # mass of a dark companion from the size of the star's own orbit
        out.append(dict(tic=r['tic'], depth_percent=round(100 * F(l['depth']), 2), companion_size=l['size'], solution=o['solution_type'], gaia_period=round(F(o['period']), 3), dip_periods=l['list'][:40], eccentricity=round(F(o['eccentricity']), 2), orbit_of_star_mas=round(a0, 4), significance=o['significance'][:6], star_mass=round(m1, 2), companion_mass_jupiter=round(m2 * 1047.6, 0) if np.isfinite(m2) else '', gaia_m2_jupiter='; '.join(f"{F(q['m2']) * 1047.6:.0f} ({F(q['m2_lower']) * 1047.6:.0f}-{F(q['m2_upper']) * 1047.6:.0f})" for q in m), planet_probability='; '.join(q['exoplanet_candidate_hrd_proba'] or '-' for q in m)))
if out: w = csv.DictWriter(open(RES + '072_gaia_orbit_stars.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out); [print(*o.values(), sep=' | ') for o in out]
T = [r for r in S if not r['group'].startswith('control')]; sg = []
for nm in ('accel', 'pairs', 'eb'):
    L = [q for f in glob.glob(GD + f'facts_{nm}_*.csv') for q in csv.DictReader(open(f))]
    for r in T:
        for q in {q['source_id']: q for q in near(r, L)}.values(): sg.append((r['tic'], r['group'], nm, q.get('solution_type', ''), q.get('significance', '')[:6], q.get('number_of_pairs', '')))
open(RES + '072_gaia_signs.tsv', 'w').write('tic\tgroup\tsign\tsolution\tsignificance\tpairs\n' + ''.join('\t'.join(s) + '\n' for s in sg)); [print(*s) for s in sg if s[1] in ('planet-like', 'five', 'unsure')]
