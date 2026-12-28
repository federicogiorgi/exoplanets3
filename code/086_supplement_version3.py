# Step 086. Supplementary materials of version 3: the files of version 2 (copied), four new tables, the interactive page (File S1), and the texts brought up to date. Version 2 is only read.
import csv, glob, json, os, re, shutil, numpy as np
V2, V3, RES = 'paper/version2/supp/', 'paper/supp/', 'results/'; os.makedirs(V3, exist_ok=True); F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan; rd = lambda f, d='\t': list(csv.DictReader(open(RES + f, encoding='utf8'), delimiter=d))
for f in os.listdir(V2):
    if not f.endswith(('.txt', '.zip')) and not (f.endswith('.mp4') and os.path.exists(V3 + f)): shutil.copy(V2 + f, V3 + f)
US = lambda s: re.sub('atalogue', 'atalog', re.sub('eighbour', 'eighbor', s)).replace(' colours', ' colors').replace('colour of', 'color of').replace('stylised', 'stylized'); new = []
def out(name, title, cols, rows, note=''):
    with open(V3 + name, 'w', encoding='utf8', newline='') as h: w = csv.writer(h, lineterminator='\n'); w.writerow([c[0] for c in cols]); w.writerows([[('' if (v := (c[3](r) if callable(c[3]) else r.get(c[3], ''))) in ('nan', None) else v) for c in cols] for r in rows])
    new.append((name, title, cols, note, len(rows))); print(name, len(rows))
out('Table_S15_all_sectors.csv', 'Search of all TESS sectors, by sector', [('tess_sector', '-', 'TESS sector.', 'sector'), ('stars', '-', 'Light curves searched.', 'stars'), ('stars_above_40', '-', 'Of these, more than 40 degrees from the ecliptic. The next four columns count only them.', 'stars_above_40'), ('real_single_8', '-', 'Stars with a single passing dip of strength 8 or more.', 'real_lone_8_above_40'), ('upside_down_single_8', '-', 'The same in the light curves turned upside down: false alarms.', 'upside_lone_8_above_40'), ('real_single_10', '-', 'Stars with a single passing dip of strength 10 or more, the limit used.', 'real_lone_10_above_40'), ('upside_down_single_10', '-', 'The same in the light curves turned upside down: false alarms.', 'upside_lone_10_above_40'), ('false_per_1000', 'per 1000 stars', 'False alarms at strength 10, per 1000 stars. Empty: no star of the sector lies so far from the ecliptic.', 'false_per_1000_above_40'), ('artificial_dips', '-', 'Artificial dips with an expected strength above 10.', 'artificial_over_10'), ('artificial_seen', '-', 'Share of them seen by the search.', 'artificial_seen'), ('artificial_passed', '-', 'Share of them that passes every check.', 'artificial_passed')], rd('047_sector_summary.tsv'))
L, OPEN, G = rd('044_labels.tsv'), {r['tic']: r for r in csv.DictReader(open(RES + 'version3_material/Table_open_stars.csv', encoding='utf8'))}, {r['tic']: r for r in rd('046_gaia_periods.tsv')}; KIND = {'known': 'known', 'double star likely': 'likely double star', 'wrong star or instrument likely': 'neighboring star or instrument'}; TWO = 'passed the checks, two dips'; NINE = {r['tic'] for r in rd('079_candidates.tsv') if r['evidence'].startswith('three')}; RANK = {'candidate': 0, TWO: 0.5, 'undecided': 1, 'rejected': 2, 'known': 3, 'likely double star': 4, 'neighboring star or instrument': 5}   # 28 Dec 2026: only the nine stars with three dips or more and one period are candidates
kind = lambda r: ({'candidate': 'candidate' if r['tic'] in NINE else TWO, 'not decided': 'undecided', 'rejected': 'rejected'}[OPEN[r['tic']]['result']] if r['label'] == 'open' else KIND[r['label']]); NP = lambda s: s.replace(' The last one came 5 hours early, so the orbit is not perfectly regular.', ''); basis = lambda r: NP(US(OPEN[r['tic']]['reason'] if r['label'] == 'open' else r['known'] or r['known_nearby'] if r['label'] == 'known' else r['reason']));   # NP, 28 Dec 2026: the changing period of TIC 233236594 is no longer part of the paper
g = lambda k: (lambda r: G[r['tic']][k] if r['tic'] in G else ''); L.sort(key=lambda r: (RANK[kind(r)], int(r['tic'])))
out('Table_S16_joined_stars_all_sectors.csv', 'Stars with joined dips in all TESS sectors', [('tic', '-', 'TESS Input Catalog number.', 'tic'), ('result', '-', 'known: in a published list, or beside a known eclipsing star. likely double star: from the size of the companion or from Gaia. neighboring star or instrument: the image moves, or other stars dip at the same time. The stars without any of these explanations were checked one by one (Section 2.11): candidate (three dips or more and one period), passed the checks with two dips (not counted as a candidate), undecided or rejected.', kind), ('basis', '-', 'The published name, or the reason.', basis), ('ra_deg', 'deg', 'Right ascension.', 'ra'), ('dec_deg', 'deg', 'Declination.', 'dec'), ('tess_mag', 'mag', 'TESS magnitude.', 'tmag'), ('star_radius_sun', 'solar radii', 'Radius of the star.', 'radius'), ('depth', '-', 'Median depth of the dips in the search (share of the light).', 'depth'), ('strength_best', '-', 'Strength of the strongest dip.', 'signal_best'), ('strength_second', '-', 'Strength of the second strongest dip.', 'signal_second'), ('dip_hours', 'h', 'Length of the dips in the search (one of six values).', 'hours'), ('companion_earth_radii', 'Earth radii', 'Size of the companion implied by the depth.', 'size'),
    ('sectors_observed', '-', 'TESS sectors with a light curve of the star.', 'sectors'), ('dips', '-', 'Number of matching dips.', 'dips'), ('dips_on_one_period', '-', 'Dips explained by the best period.', 'explained'), ('dip_times_btjd', 'd', 'Times of the dips (BJD - 2,457,000).', 'times'), ('dip_sectors', '-', 'Their sectors.', 'in_sectors'), ('allowed_periods', '-', 'Number of allowed periods that explain most dips.', 'periods'), ('period_list_d', 'd', 'These periods.', 'list'), ('gaia_period_d', 'd', 'Period of the Gaia DR4 orbit, where there is one between 5 and 1000 days.', g('gaia_period')), ('gaia_solution', '-', 'Type of the Gaia solution.', g('solution')), ('agrees', '-', '1: the Gaia period is one of the allowed periods within 0.2%.', g('agrees'))], L, 'The depth, length and times come from the search. For the candidates and for the stars with two dips that passed the checks, Table S17 gives values measured again, with errors.')
C = rd('079_candidates.tsv'); per = lambda r: r['period_d'] if r['evidence'].startswith('three') else ''
out('Table_S17_new_candidates.csv', 'The nine new planet candidates and the eleven stars with two dips', [('tic', '-', 'TESS Input Catalog number.', 'tic'), ('evidence', '-', 'three dips or more, one period; or two dips. For one star a probable third dip was found; the probability that it occurred by chance is given.', lambda r: r['evidence'].replace('three or more dips', 'three dips or more')), ('seen_by_eye', '-', 'How clear the dips look to the author.', 'look'), ('ra_deg', 'deg', 'Right ascension.', 'ra'), ('dec_deg', 'deg', 'Declination.', 'dec'), ('tess_mag', 'mag', 'TESS magnitude.', 'tess_mag'), ('gaia_g_mag', 'mag', 'Gaia G magnitude.', 'gaia_g_mag'), ('spectral_class', '-', 'Spectral class.', 'spectral_class'), ('spectral_class_from', '-', 'A published class (year), or an estimate from the temperature.', lambda r: US(r['spectral_class_source'])), ('star_teff_k', 'K', 'Effective temperature.', 'temperature_k'), ('star_radius_sun', 'solar radii', 'Radius of the star.', 'star_radius_sun'), ('star_radius_error', 'solar radii', 'Its error.', 'star_radius_error'), ('star_mass_sun', 'solar masses', 'Mass of the star.', 'star_mass_sun'), ('distance_pc', 'pc', 'Distance.', 'distance_pc'),
    ('dips', '-', 'Dips seen.', 'dips'), ('found_later', '-', 'Of these, dips that the search did not use, found where the period expects them.', 'of_these_found_later'), ('dip_sectors', '-', 'Sectors of the dips.', 'sectors_with_dips'), ('sectors_observed', '-', 'Sectors with a light curve of the star.', 'sectors_observed'), ('period_d', 'd', 'Period, for the stars with three dips or more.', per), ('period_error_d', 'd', 'Its error.', lambda r: r['period_error_d'] if per(r) else ''), ('largest_shift_h', 'h', 'Largest distance of a dip from a strictly constant period.', lambda r: r['largest_shift_h'] if per(r) else ''), ('probable_period_d', 'd', 'Probable period, for the star with two sure dips and a probable third.', lambda r: '' if per(r) else r['period_d']), ('possible_periods', '-', 'Number of possible periods, for the stars with two dips.', lambda r: '' if per(r) or r['period_d'] else r['possible_periods']), ('possible_periods_d', 'd', 'These periods.', 'possible_periods_d'), ('dip_times_btjd', 'd', 'Times of the dips (BJD - 2,457,000).', 'dip_times_btjd'), ('depth_percent', '%', 'Depth of the dips.', 'depth_percent'), ('depth_error', '%', 'Its error.', 'depth_error_percent'), ('duration_h', 'h', 'Duration of the dips.', 'duration_h'), ('duration_error_h', 'h', 'Its error.', 'duration_error_h'),
    ('size_earth', 'Earth radii', 'Size of the body that crosses the star, if the star is single.', 'size_earth'), ('size_error_earth', 'Earth radii', 'Its error.', 'size_error_earth'), ('body_temperature_k', 'K', 'Temperature of a dark body on a circular orbit of this period, in equilibrium with the light of the star.', lambda r: r['companion_temperature_k'] if per(r) else ''), ('lost_light_arcsec', 'arcsec', 'Distance between the star and the place where the light is lost. Empty: dips too shallow to tell.', 'lost_light_arcsec'), ('lost_light_error_arcsec', 'arcsec', 'Its error.', 'lost_light_error_arcsec'), ('gaia_ruwe', '-', 'Quality of the position fit of Gaia DR4 (above 1.4: poor).', 'position_fit_ruwe'), ('gaia_velocity_spread_km_s', 'km/s', 'Spread of the velocities of Gaia DR4.', 'velocity_spread_km_s')], C, 'The nine stars with three dips or more and one period are the candidates of the paper. The eleven stars with two dips passed the same checks but are not counted as candidates (Section 3.8.2). None of these objects is a confirmed planet.')
SB, PB, T18 = [2, 4, 6, 8, 11, 16], [20, 40, 80, 160, 320, 750], {}          # 28 Dec 2026: counted here from the single artificial planets (step 043), so that the upper ends, 16 Earth radii and 750 days, are included, and with the planets of Section 3.8.3
bin18 = lambda v, B: next(k for k in range(len(B) - 1) if B[k] <= v < B[k + 1] or (k == len(B) - 2 and v == B[-1]))
for f in sorted(glob.glob(RES + '043_parts/*.tsv')):
    for d in csv.DictReader(open(f, encoding='utf8'), delimiter='\t'):
        q = T18.setdefault((bin18(float(d['size']), SB), bin18(float(d['P']), PB)), [0] * 6); ok = d['true'] == '1'; q[0] += 1; q[1] += int(d['dip_sectors']) >= 2; q[2] += ok; q[3] += ok and d['n'] == '1'; q[4] += d['two_strong'] == '1'; q[5] += ok and d['two_strong'] == '1'
R18 = [dict(size_from=SB[a], size_to=SB[a + 1], period_from=PB[b], period_to=PB[b + 1], planets=q[0], dip_in_two_sectors=q[1], found=q[2], found_with_one_period=q[3], strong=q[4], strong_found=q[5]) for (a, b), q in sorted(T18.items())]; assert sum(r['planets'] for r in R18) == 15217 and sum(r['strong'] for r in R18) == 1167 and sum(r['strong_found'] for r in R18) == 976
out('Table_S18_artificial_planets_all_sectors.csv', 'Artificial planets found in all TESS sectors, by size and period', [('size_from', 'Earth radii', 'Lower end of the range of sizes.', 'size_from'), ('size_to', 'Earth radii', 'Upper end (16 is included in the last range).', 'size_to'), ('period_from_d', 'd', 'Lower end of the range of periods.', 'period_from'), ('period_to_d', 'd', 'Upper end.', 'period_to'), ('planets', '-', 'Artificial planets placed in the light curves. All of them cross their star.', 'planets'), ('dips_in_two_sectors', '-', 'Of these, planets with a dip in at least two sectors, of any strength.', 'dip_in_two_sectors'), ('found', '-', 'Planets whose dips are joined, with the true period among the allowed ones.', 'found'), ('found_one_period', '-', 'Of these, planets with a single allowed period.', 'found_with_one_period'), ('strong_in_two_sectors', '-', 'Planets with dips of strength 10 or more in at least two sectors (Section 3.8.3).', 'strong'), ('strong_found', '-', 'Of these, planets whose dips are joined, with the true period among the allowed ones.', 'strong_found')], R18)
# File S1
h = US(open(RES + 'version3_material/Supplementary_Page_S1.html', encoding='utf8').read()).replace('Not decided', 'Undecided'); h = h.replace('<title>Stars with joined dips</title>', '<title>File S1. The dips of the 197 unexplained stars</title>').replace('<h1>Stars with joined dips</h1>', '<h1>File S1. The dips of the 197 unexplained stars</h1>'); assert 'File S1. The dips' in h
i = h.index('[{"tic":'); D, j = json.JSONDecoder().raw_decode(h, i); k = 0          # the stars of the page; those with two dips are not candidates (28 Dec 2026)
PER = {r['tic']: r['period_d'] for r in rd('079_candidates.tsv')}
for q in D:
    q['facts']['Result'] = NP(q['facts']['Result'])
    if q['facts'].get('Period', '').endswith(', not strictly constant'): q['facts']['Period'] = f"{float(PER[str(q['tic'])]):.2f} days"
    if q['kind'] == 'candidate' and str(q['tic']) not in NINE: assert q['facts']['Result'].startswith('Candidate, period not yet known'); q['kind'] = 'two dips'; q['facts']['Result'] = q['facts']['Result'].replace('Candidate, period not yet known', 'Passed every test with two dips; not counted as a candidate', 1); k += 1
assert k == 11 and sum(q['kind'] == 'candidate' for q in D) == 9; h = h[:i] + json.dumps(D, separators=(',', ':'), ensure_ascii=False) + h[j:]
a = '<option value="candidate">Candidates</option>'; assert h.count(a) == 1; h = h.replace(a, a + '<option value="two dips">Two dips only</option>')
a = '<b>Candidate:</b> the dips passed every test and look real to the eye; it is not a confirmed planet, and could still be a small star or a brown dwarf.'; assert h.count(a) == 1
h = h.replace(a, '<b>Candidate:</b> three dips or more with a single period, which passed every test and look real to the eye; it is not a confirmed planet, and could still be a small star or a brown dwarf. <b>Two dips only:</b> the dips passed every test, but two dips are not enough to count the star as a candidate.')
open(V3 + 'File_S1_unexplained_stars.html', 'w', encoding='utf8').write(h)
# README
t = open(V2 + 'README_tables.txt', encoding='utf8').read(); a = 'Text_S1_settings_of_the_tests.txt      '; assert t.count(a) == 1
t = t.replace(a, ''.join(f'{n:<41s}{k:>7,d} rows   {q}\n' for n, q, _, _, k in new) + a); t = re.sub(r'(Video_S1_interactive_map.mp4 .*\n)', 'File_S1_unexplained_stars.html                          The dips and the star of each of the 197 unexplained stars (interactive page, opens in any browser)\n' + r'\1', t); old = 'Three further joined stars, not explained by a published list or by Gaia, are counted in the paper and are not listed: they have not been inspected individually.'; assert old in t; t = t.replace(old, 'Three further joined stars, not explained by a published list or by Gaia, are counted in the paper. They were inspected later and rejected: 42101702, 233007823 and 351912013 in Table S16.')
for n, q, c, note, k in new: u = f'Columns of Table {n.split("_")[1]}: {q}'; t += '\n' + u + '\n' + '-' * len(u) + '\n' + (note + '\n' if note else '') + ''.join(f'{x:<26s}{y:<16s}{m}\n' for x, y, m, _ in c)
FP = lambda x: x.replace('false alarms', 'false positives').replace('False alarms', 'False positives').replace('false alarm', 'false positive').replace('by luck', 'by chance')   # 28 Dec 2026: the words of the paper
open(V3 + 'README_tables.txt', 'w', encoding='utf8', newline='\n').write(FP(t))
# Text S1
s = open(V2 + 'Text_S1_settings_of_the_tests.txt', encoding='utf8').read().rstrip('\n')
for a, b in (('7. Dips in TESS light curves (Sections 2.9, 2.10 and 3.7, Tables S9 to S12)', '7. Dips in TESS light curves, sectors 14 and 40 (Section 2.9, Tables S9 to S12)'), ('8. Allowed periods against Gaia orbits (Sections 2.10 and 3.8)', '8. Allowed periods against Gaia orbits, sectors 14 and 40 (Section 2.10)')): m = re.search(re.escape(a) + r'\n-+\n', s); assert m; s = s.replace(m.group(0), b + '\n' + '-' * len(b) + '\n')
s += '''


9. Search of all TESS sectors (Sections 2.9, 2.10, 3.7 and 3.8, Tables S15, S16 and S18)
----------------------------------------------------------------------------------------
Status: written after test 7 and before any light curve outside sectors 14 and 40
was read. Changed later, as listed below.

Light curves Sectors 1 to 86, on the same grid of 30 min. At least half of the images
             of each half hour must be good.
Search       As in test 7, with the same checks and limits.
Single dips  Strength of 10 or more instead of 8, because 8 had given slightly too many
             false alarms. The number was read on sectors 14 and 40, and then checked
             on sectors 4 and 30.
Joining      Dips of strength 8 or more that pass every check, at most two per star and
             sector. At least two must match and lie in different sectors. Allowed
             periods as in test 7, over all sectors. Periods are ranked by the number of
             dips they explain.
False joins  Counted on the light curves turned upside down, and by exchanging the dips
             of similar stars.

Goals written beforehand, and results
(a) Fewer than 1 false single dip per 1000 stars.
    Result: met in 77 of the 78 sectors with stars more than 40 degrees from the
    ecliptic (median 0.56). Real single dips are 0.74 per 1000 stars, against 0.56 in
    the light curves turned upside down, so most of them cannot be told from false ones.
(b) False joins below 10% of the joined stars.
    Result: up to 40%. Missed. With three dips or more: up to 3.3%.
(c) At least 80% of the known planets and candidates with periods above 13.5 days and
    strong dips in two sectors are joined, with the true period among the allowed ones.
    Result: 87% joined, 78% with the true period. Missed by a little. For artificial
    planets: 84%.

Changes made after results were known
(a) Asteroids. In sector 4 the light curves turned upside down showed many false dips
    near the ecliptic: asteroids that cross the image brighten the star for some hours.
    False alarms are therefore counted more than 40 degrees from the ecliptic. This was
    decided on sector 4. Sector 30 was judged afterwards.
(b) Gaps. True periods of known planets were rejected almost only where the missing dip
    falls next to a gap in the data. A period is now excluded only if there are at
    least 8 measurements on both sides of the expected dip. For the known objects the
    share with the true period allowed rose from 74.6% to 77.9%. No unexplained star
    depends on this change.
(c) Gaia orbits. A star whose Gaia orbit has one of the allowed periods is called a
    likely double star. Ten stars depend on this rule alone. The companions that Gaia
    sees weigh about 80 to 740 times the mass of Jupiter: they are stars.


10. Checks of the unexplained stars (Sections 2.11 and 3.9, Table S17, File S1)
-------------------------------------------------------------------------------
Status: the questions and limits were written before any star was measured again.
Changes are listed below.

Stars        The 197 joined stars without an explanation. Controls: 45 confirmed planets
             and 6 stars with a known eclipsing neighbor among the joined stars.
Images       11 x 11 pixels of the TESS full-frame images around each star, up to 4 dips
             per star (6 for the most promising ones).
Questions    1. Is the dip seen in the images, at 5 standard errors or more?
             2. Do depth and duration agree between the dips?
             3. Is the light lost at the star?
             4. Is there a gap, a jump of the background, or the same dip in other stars?
             5. Do the slopes take more than 80% of the dip (a grazing path)?
             6. Is the dip longer than a circular orbit of the allowed period can give?
             7. Is there a second dip, or do odd and even dips differ?
             8. Is the companion larger than 16 Earth radii?
             9. Does Gaia see signs of a second star?
            10. Is the star in a published list?
Result       No doubt: inspected by the author. One doubt: undecided. More than one, or
             one that a planet cannot have: rejected.
The author   Graded all 20 stars without doubts: 12 clear, 8 less clear.
Candidates   The nine stars with three dips or more explained by one period. The eleven
             stars with two dips passed the checks but are not counted as candidates.

Changes made while the checks ran
(a) Place. The position of the lost light is averaged over the dips as a direction on
    the sky. A star fails if the distance is above 3 standard errors and another Gaia
    star is nearer to the lost light. On 41 confirmed planets (the others had no usable
    image) the distance is below 6.4 arcsec in 95% of cases.
(b) Stars closer than 6 arcsec cannot be separated by TESS. If they could make the dip by
    losing at most half of their light, this counts as one doubt.
(c) Signs of Gaia were calibrated on 251 confirmed planets. A poor position fit (RUWE
    above 1.4) is found in 2% of them and in 27% of the likely double stars, so it
    counts. Velocities count only if they spread more than for 90% of the planets of
    the same brightness.
(d) Companions of 14 to 16 Earth radii count as one doubt.
(e) Dips found at moments that the search had not used confirm a period only if they are
    unlikely to occur by chance on that star (below 5%). The slow changes of spotted stars are
    removed first. One star with a chance of 19% is counted among those with two dips.
(f) The first dip of TIC 233236594 was found by eye. It ends two hours before the end of
    the data of sector 22, too close for the search. It was then measured like the
    others, and compared with 9560 stars of the same detector at the same moment.
'''
s = FP(s); open(V3 + 'Text_S1_settings_of_the_tests.txt', 'w', encoding='utf8', newline='\n').write(s); lines = s.split('\n'); print('longest line of Text S1', max(map(len, lines))); print(sorted(os.listdir(V3)))
