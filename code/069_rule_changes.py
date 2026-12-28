# Step 069. The two rules changed after results were seen: which open stars depend on them? (1) joining next to gaps, old rule against new; (2) double stars from Gaia orbits. Out: results/069_rule_changes.tsv
import csv, collections, numpy as np
from multiprocessing import Pool
RES = 'results/'; SRC = open('code/041_join_all.py', encoding='utf8').read(); OLD = SRC.replace('min(nl, nr) < 8', 'nl + nr < 8'); assert OLD != SRC
def mod(s): d = {'__name__': 'x'}; exec(compile(s, 'j', 'exec'), d); return d
def run(a): t, D, L = a; return t, *[(r['periods'], r['explained'], r['list']) for r in (mod(s)['orbit']((t, D, L, 1)) for s in (SRC, OLD))]
if __name__ == '__main__':
    K = mod(SRC); lab = {r['tic']: r for r in csv.DictReader(open(RES + '044_labels.tsv', encoding='utf8'), delimiter='\t')}; FL = {r['tic']: r['first_look'] for r in csv.DictReader(open(RES + '045_first_look.tsv', encoding='utf8'), delimiter='\t')}; d = K['dips']('real'); G = K['groups'](d); z = np.load(K['J'] + 'real_light.npz'); z = {k: z[k] for k in z.files}; per = collections.defaultdict(list); jobs = []
    for i, t in enumerate(z['tic'].tolist()):
        if str(t) in FL: per[t].append((int(z['sector'][i]), z['t0'][i], z['dt'][i], z['flux'][i]))
    for t in per: g = G[t]; D = {k: d[k][g] for k in K['KEEP'] + ('sector',)}; idx = np.arange(len(g)); D['m2'] = np.array([K['match'](D, np.full(len(g), i), D, idx) for i in idx]); D['m'] = D['m2'] & (D['sector'][:, None] != D['sector'][None]); jobs.append((t, D, sorted(per[t], key=lambda q: q[0])))
    with Pool(20) as p: R = p.map(run, jobs, chunksize=4)
    out = [dict(tic=t, first_look=FL[str(t)], periods_now=a[0], periods_old_rule=b[0], explained_now=a[1], explained_old=b[1], same=int(a[2] == b[2]), as_published=int(a[2] == lab[str(t)]['list'])) for t, a, b in R]; w = csv.DictWriter(open(RES + '069_rule_changes.tsv', 'w', newline=''), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out); print('rule 1: reproduced', sum(o['as_published'] for o in out), 'of', len(out)); print('changed lists:', [(o['tic'], o['first_look'], f"{o['periods_old_rule']}->{o['periods_now']}") for o in out if not o['same']])
    print('rule 2, stars labelled double only for the Gaia orbit:'); [print(' ', r['tic'], 'size', r['size'], 'R', r['radius'], 'depth %', 100 * float(r['depth']), 'hours', r['hours'], 'dips', r['dips'], 'explained', r['explained'], 'per', r['periods'], '|', r['reason'], '| rv', r['rv_amplitude'][:5], 'ruwe', r['ruwe'][:4], 'offset', r['image_offset'][:30]) for r in lab.values() if r['label'] == 'double star likely' and r['reason'].split('; ')[0].startswith('Gaia orbit agrees')]
