# Step 063. Properties of the open stars from Gaia DR4 (and DR3 where DR4 has none yet), asked by position. Out: planet_data/raw/gaia_dr4_verify/facts_*.csv
import csv, importlib.util, io, contextlib, time
from concurrent.futures import ThreadPoolExecutor
import os, re, urllib.request, uuid, hashlib
src = open('code/060_star_list.py', encoding='utf8').read(); ns = dict(os=os, urllib=urllib, uuid=uuid, hashlib=hashlib, time=time, GD='planet_data/raw/gaia_dr4_verify/'); exec('import urllib.request\n' + src[src.index('def ask('):src.index('B = [out')], ns); ask, cone = ns['ask'], ns['cone']
L = list(csv.DictReader(open('results/060_star_list.tsv'), delimiter='\t')); B = [L[i:i + 25] for i in range(0, len(L), 25)]; P = lambda b: '(' + ' or '.join(cone(r, .0025) for r in b) + ')'
XP = 'a.spectraltype_espels, a.teff_gspphot, a.logg_gspphot, a.logg_gspphot_lower, a.logg_gspphot_upper, a.mh_gspphot, a.mh_gspphot_lower, a.mh_gspphot_upper, a.radius_gspphot, a.radius_flame, a.radius_flame_lower, a.radius_flame_upper, a.lum_flame, a.lum_flame_lower, a.lum_flame_upper, a.mass_flame, a.mass_flame_lower, a.mass_flame_upper, a.age_flame, a.age_flame_lower, a.age_flame_upper, a.distance_gspphot, a.evolstage_flame'
D3 = 'a.spectraltype_esphs, a.teff_gspphot, a.teff_gspspec, a.logg_gspphot, a.logg_gspspec, a.mh_gspphot, a.mh_gspspec, a.radius_flame, a.lum_flame, a.lum_flame_lower, a.lum_flame_upper, a.mass_flame, a.mass_flame_lower, a.mass_flame_upper, a.age_flame, a.age_flame_lower, a.age_flame_upper, a.distance_gspphot'
G = 'g.source_id, g.ra, g.dec, g.phot_g_mean_mag'; J = []
for b in B:
    I = "source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmdec, bp_rp, ruwe"; Q = P(b).replace('g.', ''); GG = ', '.join('g.' + c for c in I.split(', '))      # the stars first, then their properties: much faster for the archive
    J += [('facts_dr4', f'select {GG}, {XP} from (select {I} from gaiadr4.gaia_source where {Q}) as g join gaiadr4.ap_xp as a on g.source_id = a.source_id'),
          ('facts_dr3', f'select {GG}, {D3} from (select {I} from gaiadr3.gaia_source where {Q}) as g join gaiadr3.astrophysical_parameters as a on g.source_id = a.source_id'),
          ('facts_eb', f'select {G}, e.* from gaiadr4.gaia_source as g join gaiadr4.vari_eclipsing_binary as e on g.source_id = e.source_id where ' + '(' + ' or '.join(cone(r, .0117) for r in b) + ')'),
          ('facts_pairs', f'select {G}, n.number_of_pairs from gaiadr4.gaia_source as g join gaiadr4.nss_multiplicity as n on g.source_id = n.source_id where {P(b)}'),
          ('facts_accel', f'select {G}, n.solution_type, n.significance from gaiadr4.gaia_source as g join gaiadr4.nss_acceleration_astro as n on g.source_id = n.source_id where {P(b)}')]
def safe(j):
    for k in range(3):
        try: return ask(*j)
        except Exception as e: err = str(e)[:300]; time.sleep(2)
    return 'FAILED ' + j[0] + ' ' + err
if __name__ == '__main__':
    with ThreadPoolExecutor(12) as ex: r = list(ex.map(safe, J))
    print(sum(not v.startswith('FAILED') for v in r), 'of', len(J), 'blocks answered'); [print(v) for v in sorted({v for v in r if v.startswith('FAILED')})[:6]]
