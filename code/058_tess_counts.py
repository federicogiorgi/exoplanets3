# Step 058. The counts of the TESS trial of the paper (sectors 14 and 40), from the final joining code of step 041: stars searched, false dips per dip and per star,
# known long-period objects joined, joined stars by number of dips, and their agreement with Gaia. Run after steps 041, 044 and 046 with DIP_SECTORS=14,40.
# "Test stars" are those whose TIC number does not end in 0; the others were used to set the limits. Out: results/058_tess_counts.tsv
import csv, collections, statistics, numpy as np
RES = 'results/'; ALL = 'planet_data/processed/dips/all/'; S2 = (14, 40); out = []
rd = lambda f: list(csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t'))
def put(what, value, of='', note=''): out.append((what, value, of, note)); print(what, value, 'of' if of != '' else '', of, note)
T = {S: np.load(f'{ALL}{S}_stars.npz')['tic'] for S in S2}; both = np.intersect1d(T[14], T[40]); assert all(len(np.unique(t)) == len(t) for t in T.values())
put('light curves searched', sum(len(t) for t in T.values()), '', ' + '.join(str(len(t)) for t in T.values())); put('stars in both sectors', len(both)); put('stars in both sectors, test stars', int((both % 10 != 0).sum()))
for S in S2:
    n = int((T[S] % 10 != 0).sum())
    for mode in ('real', 'upside'):
        z = np.load(f'{ALL}{S}_{mode}.npz'); q = z['ok'] & (z['tic'] % 10 != 0); c = collections.Counter(z['tic'][q].tolist()); one = sum(v == 1 for v in c.values())
        put(f'sector {S}, {mode}: dips that pass', int(q.sum()), n, f'{1000 * q.sum() / n:.2f} per 1,000 test stars'); put(f'sector {S}, {mode}: stars with a dip that passes', len(c), n, f'{1000 * len(c) / n:.2f} per 1,000 test stars'); put(f'sector {S}, {mode}: stars with exactly one', one, n, f'{1000 * one / n:.2f} per 1,000 test stars')
J = rd('041_joined_real_14_40.tsv'); U = rd('041_joined_upside_14_40.tsv'); test = lambda r: int(r['tic']) % 10 != 0
put('joined stars', len(J), '', f'{sum(map(test, J))} test stars'); put('joined stars, upside down', len(U), '', f'{sum(map(test, U))} test stars')
# known planets and candidates with a period over 13.5 days and a strong dip on good data in both sectors
by = collections.defaultdict(set)
for r in rd('033_known_dips_test.tsv'):
    if float(r['P']) > 13.5 and r['disp'] in ('CP', 'KP', 'PC', 'APC') and float(r['expected']) >= 10 and float(r['data']) >= .8 and float(r['sides']) >= .6 and float(r['et']) < .5: by[(r['tic'], r['name'], float(r['P']))].add(r['sector'])
two = [k for k, v in by.items() if len(v) == 2]; per = {r['tic']: [float(p) for p in r['list'].split()] for r in J}; joined = [k for k in two if k[0] in per]; right = [k for k in joined if any(abs(p / k[2] - 1) < .002 for p in per[k[0]])]
put('known objects over 13.5 days, strong in both sectors', len(two)); put('  joined', len(joined), len(two)); put('  published period allowed', len(right), len(joined), ' '.join(k[1] for k in two if k not in right))
L = {r['tic']: r for r in rd('044_labels_14_40.tsv')}; G = {r['tic']: r for r in rd('046_gaia_periods_14_40.tsv')}
for l, n in collections.Counter(r['label'] for r in L.values()).items(): put(f'joined stars: {l}', n, len(L))
for l, n in collections.Counter(r['known_kind'] for r in L.values() if r['label'] == 'known').items(): put(f'  known as {l}', n)
put('allowed periods, median', statistics.median(int(r['periods']) for r in L.values()))
for d in sorted({r['dips'] for r in L.values()}):
    q = [r for r in L.values() if r['dips'] == d]; g = [G[r['tic']] for r in q if r['tic'] in G]
    put(f'{d} dips: stars', len(q), len(L), f'allowed periods, median {statistics.median(int(r["periods"]) for r in q):g}'); put(f'{d} dips: Gaia period allowed', sum(r['agrees'] == '1' for r in g), len(g))
put('Gaia orbit of 5 to 1,000 days: period allowed', sum(r['agrees'] == '1' for r in G.values()), len(G), f'expected by luck {sum(float(r["by_luck"]) for r in G.values()):.1f}')
s = [float(r['half_velocity']) if r['half_velocity'] else 0 for r in G.values()]; put('  of these, orbits of stellar companions (spectroscopic or eclipsing solution, or more than 3 km/s)', sum(v > 3 or 'SB' in r['solution'] or 'Eclipsing' in r['solution'] for v, r in zip(s, G.values())), len(G)); put('  largest difference between Gaia and allowed period where they agree, %', round(max(100 * abs(float(r['gaia_period']) / float(r['nearest_allowed']) - 1) for r in G.values() if r['agrees'] == '1'), 3))
a = [r for f in range(5) for r in rd(f'035_parts/{f}.tsv')]; w = [r for r in a if min(float(r['expected1']), float(r['expected2'])) >= 10]; b = [r for r in w if r['both'] == '1']
put('artificial planets with a dip in both sectors', len(a)); put('  strength over 10 in both: joined, true period allowed', sum(r['true'] == '1' for r in w), len(w), f'{100 * np.mean([r["true"] == "1" for r in w]):.1f}%'); put('  the same, once both dips passed', sum(r['true'] == '1' for r in b), len(b), f'{100 * np.mean([r["true"] == "1" for r in b]):.1f}%')
w = csv.writer(open(RES + '058_tess_counts.tsv', 'w', newline='', encoding='utf8'), delimiter='\t'); w.writerow(['what', 'count', 'of', 'note']); w.writerows(out)
