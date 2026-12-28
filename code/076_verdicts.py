# Step 076. The verdict of the verification for each of the 197 open stars, with the reason in plain words. Out: results/076_verdicts.tsv
# Suggestions only: a star becomes a candidate by the author's look, not here.
import csv, collections, numpy as np
RES = 'results/'; F = lambda v: float(v) if v not in ('', None, 'nan') else np.nan; rd = lambda f: {r['tic']: r for r in csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t')}
C, PL, FL, L = rd('066_checks.tsv'), rd('074_place.tsv'), rd('045_first_look.tsv'), rd('044_labels.tsv'); V = {}
def put(v, text):
    for l in text.strip().split('\n'): t, n, p, why = [q.strip() for q in l.split('|', 3)]; assert t in FL and t not in V, t; V[t] = (v, n, p, why)
# TIC | dips seen | period, days ('' = several possible) | why
put('good', """233236594 | 3 | 282.4 | three equal flat dips of 12 hours at the star itself; as long as a 282-day orbit asks for. The last one came 5 hours early, so the orbit is not perfectly regular
159737160 | 3 | 109.975 | three equal dips at the star itself; only this period is left
441739040 | 3 | 208.76 | three equal dips at the star itself; only this period is left
68739774 | 5 | 29.485 | five clean dips, two of them at moments that the search had not used; spotted star
403992654 | 4 | 25.124 | two strong dips, and two weaker ones exactly where this period asks for them
161564755 | 4 | 24.781 | four clean box-shaped dips once the slow changes of this spotted star are removed. The first look had missed the pattern
324429952 | 3 | 42.377 | two equal dips and a third, alike, found where this period asks for it; half the period is ruled out
3886680 | 10 | 10.692 | ten dips, all there; strongly spotted star
63816784 | 4 | 18.916 | four dips at the star itself, isolated star
293031263 | 3 | 19.228 | three equal flat dips at the star itself, in a crowded field: half of the light belongs to other stars
455017950 | 2 | | two equal dips at the star itself; spotted star
318361418 | 2 | | two equal dips at the star itself; small star
71272316 | 2 | | two equal dips at the star itself, isolated star
278829178 | 2 | | two equal dips at the star itself
63306958 | 2 | | two equal dips at the star itself
63279162 | 2 | | two equal flat dips at the star itself; one begins soon after a gap
95747180 | 2 | | two equal dips at the star itself; 40.24 or 80.48 days
27304767 | 2 | | two equal flat dips at the star itself
84378232 | 2 | | two strong, equal, flat dips of 8 hours at the star itself; quiet velocities
162632094 | 2 | | two 3 to 4% dips on a very small red star; the companion would be about as large as Saturn or Jupiter""")
put('one doubt', """350883383 | 2 | | two equal shallow dips; too shallow to show at which star the light is lost, but no neighbour within 50 arcsec could do it
381726880 | 2 | | two equal shallow dips; too shallow to show at which star the light is lost, but no neighbour could do it
117122120 | 2 | | two equal long shallow dips; a bright neighbour at 9 arcsec is not fully ruled out
20821913 | 11 | 16.33 | eleven dips on this period, but two expected ones do not show; strongly spotted star
37086606 | 3 | 16.165 | three equal dips; a faint star at 5 arcsec could make them
450301080 | 5 | 15.779 | five equal dips, but steep and pointed, 14 Earth radii or more: perhaps a small star
165501544 | 7 | 132.42 | seven dips, all there, on a 132-day orbit. Gaia's position fit is very poor (7.2): the star is probably an unresolved pair, so the size is uncertain
198409724 | 3 | 224.64 | three equal dips; Gaia's position fit is poor (3.2): a second star is probably hidden there
456344549 | 4 | 15.144 | four dips; Gaia's position fit is poor (1.6). The period is already in an automatic list of 2026 (RAVEN)
58799321 | 19 | 6.886 | nineteen dips, all there, on a small red star; Gaia's position fit is poor (2.6)
140895850 | 26 | 24.932 | 26 very short dips; Gaia sees the path of the star strongly bent by something heavy
2454623 | 6 | 10.713 | six short pointed dips: path at the very edge of the star, so the size is uncertain. The period is already in an automatic list of 2026 (RAVEN)
419941737 | 3 | | three clean dips that no single period explains, the middle one deeper: two bodies, or a pair of stars
244251728 | 3 | 17.605 | three equal dips, but short and pointed, about 14 Earth radii
39904176 | 2 | | two equal short dips; Gaia's position fit slightly poor (1.4)
201919796 | 2 | | two equal short dips; Gaia's position fit poor (1.8)
179298762 | 2 | | two equal dips, short and pointed
202504977 | 5 | 37.676 | flat dips of 14 hours, 1.8 times longer than a round orbit of this period can give
422079610 | 10 | 9.118 | ten dips, all there, but 14 to 15 Earth radii: at the limit between a planet and a small star
28302605 | 2 | | two flat dips of 12 hours; a very faint star at 4 arcsec could make them
404031975 | 2 | | two equal dips; a second star at 1.5 arcsec could make them
469942585 | 2 | | two dips; Gaia's position fit is very poor (5.9) and the companion has 15 Earth radii
276964395 | 3 | 24.0 | three equal dips; a bright second star at 1 arcsec could make them
32452914 | 2 | | two dips; another, deeper one in the same sector
218352867 | 2 | 33.95 | the first look called it not real, but both dips are clearly there in the images; short, 13 to 15 Earth radii, on a star with flares""")
put('not good', """295689346 | 3 | 11.837 | the light is lost about 23 arcsec away from the star, and the dips are weak
155141970 | 7 | 14.479 | pointed dips, and a second star at 1 arcsec that could make them: most likely a pair of stars
333960127 | 2 | | a faint star at 3 arcsec could make the dips, which differ in the images; the velocities spread more than usual, though this is hard to judge on so hot a star
205348835 | 2 | | the two dips are unequal, and a faint star at 5 arcsec could make them
278825347 | 68 | 7.989 | the dips are real, but the light is lost at the star next door, 24 arcsec away, which is already a published candidate with this same period
267803729 | 4 | 20.328 | the dips are real, but the light is lost towards a faint star 5 arcsec away: most likely two small stars there that cover each other
2340085 | 5 | 16.981 | the dips are real, but the light is lost at another star 7 arcsec away, and they last three times too long for this one
165630007 | 4 | | the dips are real, but of two kinds that alternate, 12 and 7 hours long, both pointed: two stars that cover each other
27654301 | 3 | | the dips are real, two of 7.7% and one of 6.8%, all pointed: two red dwarf stars that cover each other. Gaia sees two stars here
42101702 | 3 | 41.393 | pointed dips, and velocities that spread more than for any planet star of this brightness
83374297 | 3 | | pointed dips, and velocities that spread more than usual
137478673 | 4 | 49.855 | very short pointed dips; Gaia's position fit is poor (3.4) and the velocities spread
441723034 | 44 | 7.114 | the light is lost towards a faint star 7 arcsec away
23328819 | 4 | 9.373 | a weaker second dip halfway: two stars that cover each other
276818496 | 21 | 6.214 | a second star at 1 arcsec, very short dips, and some are missing
469016510 | 3 | | very weak dips of one hour, far too short for the period
244161157 | 7 | 16.269 | a weaker second dip halfway round the orbit: two stars that cover each other
345897708 | 3 | | short pointed dips, and the light is lost towards a star 7 arcsec away
84061663 | 2 | | a second star at 1 arcsec, and velocities that spread more than usual
44521002 | 2 | | a second star at 2 arcsec, and a poor position fit
394716146 | 2 | | very short dips, and a second star at 4 arcsec where the light seems to be lost
390689750 | 2 | | 15 to 17 Earth radii, so most likely a small star, and the light around the dips is disturbed
436937270 | 2 | | the dips are not there in the images: a jump in the data
38114128 | 2 | | the dips are not there in the images
350043683 | 2 | | one of the two dips is not there in the images, the other touches a gap
30691104 | 2 | | one of the two dips is not there in the images; crowded field
377041106 | 4 | 17.877 | the first look called it not real, but the dips are there. The star is a known pair (published spectrum F9V + K0V)
212354710 | 2 | | disturbed data, nothing clear in the images
385557641 | 2 | | the dips are not there in the images""")
out = []
for t, r in FL.items():
    c, p = C[t], PL[t]; far = p.get('images') not in ('', '0') and F(p['sigma']) > 3 and p['nearest_is_star'] == '0'
    if t in V: v, n, per, why = V[t]
    else:                           # stars that the first look rejected and that stay rejected
        why = FL[t]['why']; v = 'not good'; n = L[t]['dips']; per = L[t]['list'] if L[t]['periods'] == '1' else ''
        if far or F(p.get('sigma', '')) > 6: why += f"; in the images the light is lost {F(p['distance_arcsec']):.0f} arcsec away from the star"
    out.append(dict(tic=t, first_look=r['first_look'], verdict=v, dips_seen=n, period=per, why=why, lost_light_arcsec=p.get('distance_arcsec', ''), its_error=p.get('error_arcsec', ''), other_star_nearer=int(far), depth_percent=c['depth_percent'], size=c['size'], weakest_dip_strength=c['weakest'], position_fit=c['ruwe']))
bad = [o['tic'] for o in out if o['other_star_nearer'] and o['verdict'] != 'not good']; print('check, light lost elsewhere but not rejected:', bad); o = {v: i for i, v in enumerate(('good', 'one doubt', 'not good'))}; w = csv.DictWriter(open(RES + '076_verdicts.tsv', 'w', newline='', encoding='utf8'), out[0].keys(), delimiter='\t'); w.writeheader(); rank = {t: i for i, t in enumerate(V)}; w.writerows(sorted(out, key=lambda r: (o[r['verdict']], rank.get(r['tic'], 999)))); T = collections.Counter((r['first_look'], r['verdict']) for r in out); [print(k, n) for k, n in sorted(T.items())]; print(collections.Counter(r['verdict'] for r in out), '; rejected stars whose light is lost elsewhere:', sum(o['other_star_nearer'] for o in out if o['first_look'] == 'double star'))
