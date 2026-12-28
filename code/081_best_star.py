# Step 081. Data of the figure on TIC 233236594. Out: results/version3_material/figure_best_star_*.tsv; the figure itself is drawn by 081_best_star.R
import csv, json, numpy as np
RES = 'results/'; OUT = RES + 'version3_material/figure_best_star_'; T = 233236594; z = np.load('planet_data/processed/joined/real_light.npz'); k = np.where(z['tic'] == T)[0]; k = k[np.argsort(z['sector'][k])]; ft = json.load(open('planet_data/processed/verify_plots/fits.json'))[str(T)]; F = lambda v: float(v) if v not in ('', 'nan') else np.nan
with open(OUT + 'all_light.tsv', 'w') as h:      # two-hour means of every sector
    h.write('sector\tday_btjd\tlight_change_percent\n')
    for i in k:
        x = z['t0'][i] + np.arange(1420) * z['dt'][i]; y = z['flux'][i] * 100. - 100
        for j in range(0, 1420, 4):
            q = np.isfinite(y[j:j + 4])
            if q.sum() > 1: h.write(f"{z['sector'][i]}\t{x[j:j + 4][q].mean():.4f}\t{y[j:j + 4][q].mean():.5f}\n")
d = sorted(ft['dips'] + ft['more'], key=lambda q: q['t']); W = {int(r['sector']): r for r in csv.DictReader(open(RES + '045_three_dips.tsv'), delimiter='\t')}
with open(OUT + 'three_dips.tsv', 'w') as h: h.write('sector\thours_from_the_middle\tlight_change_percent\n'); [h.write(f"{q['s']}\t{a}\t{b / 1e4:.5f}\n") for q in d for a, b in q['p']]
with open(OUT + 'model.tsv', 'w') as h: h.write('depth_percent\tduration_h\tslope_share\n' + f"{100 * ft['depth']:.5f}\t{ft['hours']:.4f}\t{ft['slope']:.4f}\n")
t = [F(W[s]['middle']) for s in (22, 74, 85)]; e = [F(W[s]['error']) for s in (22, 74, 85)]
with open(OUT + 'orbit_lengths.tsv', 'w') as h: h.write('interval\torbits\tdays_per_orbit\terror_d\n'); h.write(f'sectors 22 to 74\t5\t{(t[1] - t[0]) / 5:.4f}\t{np.hypot(e[0], e[1]) / 5:.4f}\n'); h.write(f'sectors 74 to 85\t1\t{t[2] - t[1]:.4f}\t{np.hypot(e[1], e[2]):.4f}\n')
R = [r for r in csv.DictReader(open(RES + '062_dips_measured.tsv'), delimiter='\t') if r['tic'] == str(T)]; import importlib.util; sp = importlib.util.spec_from_file_location('m', 'code/062_measure.py'); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M); s = next(r for r in csv.DictReader(open(RES + '060_star_list.tsv'), delimiter='\t') if r['tic'] == str(T)); src = M.surroundings([s])[str(T)]; me = next(v for v in src if v[7])
with open(OUT + 'place.tsv', 'w') as h:
    h.write('what\teast_arcsec\tnorth_arcsec\terror_arcsec\tgaia_g_mag\n'); [h.write(f"lost light, sector {r['sector']}\t{F(r['east']):.2f}\t{F(r['north']):.2f}\t{F(r['e_sky']):.2f}\t\n") for r in R]
    [h.write(f"{'the star' if v[7] else 'other star'}\t{(v[1] - me[1]) * np.cos(np.radians(me[2])) * 3600:.2f}\t{(v[2] - me[2]) * 3600:.2f}\t\t{v[6]:.2f}\n") for v in src]
A = [l.split('\t') for l in open(OUT + 'place.tsv').read().split('\n')[1:] if l]; print(open(OUT + 'orbit_lengths.tsv').read(), open(OUT + 'model.tsv').read(), [a for a in A if a[0] != 'other star'], len(A))
