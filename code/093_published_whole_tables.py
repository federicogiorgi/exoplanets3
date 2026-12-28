# Step 093. Which published tables on planets, transits, eclipsing or double stars contain a candidate? It replaces step 089: a search of all of VizieR at one position is cut by the server after about 100 s, with the small tables missing.
# (a) Every table with positions, of every catalogue whose title is about planets, transits, TESS, Kepler, K2, eclipsing, double or multiple stars, companions or velocities: up to 20,000 rows, positions downloaded whole and compared here (no star position is sent).
# (b) Every VizieR table, whatever its title, with a column of TIC numbers: the column downloaded whole and compared here. (c) Larger tables of (a): asked at the position of each star.
# Controls: two planet hosts and a published pair of stars. Usage: plan | small | tic | large | read     Raw: planet_data/raw/vizier_lists/     Out: results/093_published_tables.tsv
import csv, os, re, subprocess, sys, time, collections, numpy as np
from concurrent.futures import ThreadPoolExecutor
RES, D = 'results/', 'planet_data/raw/vizier_lists/'; V = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'; MANY = 20000
W = re.compile(r'exoplan|planet(?!ary neb)|transit|TESS\b|TOI|Kepler|\bK2\b|KOI|eclips|binar|double star|multiple star|multiplicity|companion|speckle|substellar|brown dwarf|hot jup|TCE|spectroscopic orb|NGTS|WASP|HATNet|KELT|radial veloc', re.I); NOT = re.compile(r'planetary neb|asteroid|minor planet|comet\b|X-ray binar|black hole|pulsar|galaxies|quasar|supernova|Jupiter\'s|trans-?neptun', re.I)
C = list(csv.DictReader(open(RES + '079_candidates.tsv', encoding='utf8'), delimiter='\t')); S = [('control_TOI-1899', '158297421', 299.426847, 40.143346), ('control_TOI-2147', '341630071', 155.641594, 83.083724), ('control_TIC377041106', '377041106', 147.452119, 11.106427)] + [('TIC' + r['tic'], r['tic'], float(r['ra']), float(r['dec'])) for r in C]
def rows(x):   # an answer of VizieR -> {table: [rows]}
    out = {}; tab = head = None; skip = 0
    for l in x.split('\n'):
        l = l.rstrip('\r')
        if l.startswith('#Name:'): tab = l.split(':', 1)[1].strip().split()[0]; head = None
        elif l.startswith('#') : continue
        elif not l.strip() and not (head and '\t' in l): head = None if not l.strip() and '\t' not in l else head
        elif tab is None: continue
        elif head is None: head = [h.strip() for h in l.split('\t')]; skip = 2; out.setdefault(tab, [])
        elif skip: skip -= 1
        else: out[tab].append(dict(zip(head, (q.strip() for q in l.split('\t')))))
    return out
def tab(f):
    L = [l.rstrip('\n').split('\t') for l in open(D + f, encoding='utf8', errors='replace') if l.strip() and l[0] != '#']; h = [x.strip() for x in L[0]]; return [dict(zip(h, [x.strip() for x in q])) for q in L[3:]]
def ask(par, t=100):
    r = subprocess.run(['curl', '-s', '-m', str(t), V] + [q for p in par for q in ('--data-urlencode', p)], capture_output=True); return r.returncode, r.stdout.decode('utf8', 'replace')
title = {x['name']: x['title'] for x in tab('METAcat_20261224.tsv')}; T = tab('METAtab_20261224.tsv'); cat = lambda n: next((n.rsplit('/', k)[0] for k in range(0, 4) if n.rsplit('/', k)[0] in title), None)
POS = [(x['name'], int(x['records'] or 0)) for x in T if x['cooframe'] not in ('0', '') and int(x['records'] or 0) > 0 and cat(x['name']) and W.search(title[cat(x['name'])]) and not NOT.search(title[cat(x['name'])])]; SMALL = sorted(q for q in POS if q[1] <= MANY); LARGE = sorted(q for q in POS if q[1] > MANY)
def batches(L, most_rows, most_tables):
    out = [[]]; n = 0
    for q in L:
        if out[-1] and (n + q[1] > most_rows or len(out[-1]) >= most_tables): out.append([]); n = 0
        out[-1].append(q); n += q[1]
    return out
if __name__ == '__main__' and sys.argv[1] == 'plan':
    B = batches(SMALL, 150000, 150); print(len(title), 'catalogues,', len(T), 'tables;', len(POS), 'chosen tables with positions; small', len(SMALL), f'with {sum(q[1] for q in SMALL):,} rows in', len(B), 'batches; large', len(LARGE), [q for q in sorted(LARGE, key=lambda q: -q[1])[:8]])
    t = time.time(); c, x = ask(['-source=' + ','.join(q[0] for q in B[3]), f'-out.max={MANY}', '-out=_RAJ2000,_DEJ2000', '-oc.form=dec']); R = rows(x); print(c, round(time.time() - t, 1), 's', len(x), 'bytes; tables asked', len(B[3]), 'got', len(R), 'rows asked', sum(q[1] for q in B[3]), 'got', sum(map(len, R.values()))); k = list(R)[0] if R else None; print(k, R[k][:2] if k else x[-300:]); print('missing', [q for q in B[3] if q[0] not in R][:8])
TB = {(x['catid'], x['tabid']): (x['name'], int(x['records'] or 0)) for x in T}; TC = collections.defaultdict(list)   # tables with a column of TIC numbers, by the name of the column
if os.path.exists(D + 'METAcol_TIC_20261224.tsv'):
    for x in tab('METAcol_TIC_20261224.tsv'):
        q = TB.get((x['catid'], x['tabid']))
        if q and re.fullmatch(r'TIC|TIC-?ID|TIC\d?|TICv?8|TIC-?[Nn]o', x['name']) and 0 < q[1] <= 2000000: TC[x['name']].append(q)
TICB = [(k, b) for k in sorted(TC) for b in batches(sorted(set(TC[k])), 400000, 150)]
def get(kind, i, par, want):   # one answer on disk, kept only when whole; want = number of rows, or None
    f = f'{D}{kind}/{i}.tsv'
    if os.path.exists(f): return f'{kind} {i} there'
    for k in range(3):
        t = time.time(); c, x = ask(par, 95); n = sum(map(len, rows(x).values())); s = time.time() - t; whole = c == 0 and (n == want if want is not None else s < 85 and x.endswith('\n') and x.count('#Name:') > 0)
        if whole: open(f, 'w', encoding='utf8').write(x); return f'{kind} {i} {s:.0f} s {n} rows'
        time.sleep(2)
    return f'{kind} {i} FAILED curl {c}, {s:.0f} s, {n} rows of {want}'
if __name__ == '__main__' and sys.argv[1] in ('small', 'tic', 'large'):
    k = sys.argv[1]
    if k == 'small': J = [(k, i, ['-source=' + ','.join(q[0] for q in b), f'-out.max={MANY}', '-out=_RAJ2000,_DEJ2000', '-oc.form=dec'], sum(q[1] for q in b)) for i, b in enumerate(batches(SMALL, 150000, 150))]
    if k == 'tic': J = [(k, i, ['-source=' + ','.join(q[0] for q in b), '-out.max=unlimited', '-out=recno,' + c], sum(q[1] for q in b)) for i, (c, b) in enumerate(TICB)]
    if k == 'large': J = [(k, f'{n}_{j}', ['-source=' + ','.join(q[0] for q in LARGE[j::2]), '-out.max=2', f'-c={a} {d:+.6f}', '-c.rs=5'], None) for n, _, a, d in S for j in (0, 1)]
    print(len(J), 'questions'); t = time.time()
    with ThreadPoolExecutor(int(sys.argv[2])) as ex: [print(q, flush=True) for q in ex.map(lambda j: get(*j), J)]
    print('done', round(time.time() - t), 's')
if __name__ == '__main__' and sys.argv[1] == 'mend':   # batches of (a) whose number of rows differs from the list of tables: one table at a time, whatever its number of rows
    os.makedirs(D + 'mend', exist_ok=True); L = [q[0] for i, b in enumerate(batches(SMALL, 150000, 150)) if not os.path.exists(f'{D}small/{i}.tsv') for q in b]
    def one(n):
        f = f"{D}mend/{n.replace('/', '~')}.tsv"
        for k in range(3):
            if os.path.exists(f): return n, True
            c, x = ask(['-source=' + n, f'-out.max={MANY}', '-out=recno,_RAJ2000,_DEJ2000', '-oc.form=dec'], 40)
            if c == 0 and rows(x): open(f, 'w', encoding='utf8').write(x)
        return n, os.path.exists(f)
    with ThreadPoolExecutor(4) as ex: r = list(ex.map(one, L))
    d = dict(SMALL); print(len(L), 'tables, without answer:', [n for n, ok in r if not ok]); print('different number of rows:', [(n, d[n], k) for n, ok in r if ok for k in [sum(map(len, rows(open(f"{D}mend/{n.replace('/', '~')}.tsv", encoding='utf8').read()).values()))] if k != d[n]])
if __name__ == '__main__' and sys.argv[1] == 'read':
    u = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], -1); p = u(np.array([s[2] for s in S]), np.array([s[3] for s in S])); hit = {}; miss = []; tables = nrow = 0
    def add(n, t, how): hit.setdefault((n, t), how)
    def owner(b, k):   # the table that holds row k of a joined answer
        for q in b:
            if k < q[1]: return q[0]
            k -= q[1]
    for i, b in enumerate(batches(SMALL, 150000, 150)):   # (a)
        f = f'{D}small/{i}.tsv'
        M = [f"{D}mend/{q[0].replace('/', '~')}.tsv" for q in b]
        if not os.path.exists(f) and not all(map(os.path.exists, M)): miss.append(f); continue
        if os.path.exists(f): r = [q for v in rows(open(f, encoding='utf8').read()).values() for q in v]
        else: g = [[q for v in rows(open(m, encoding='utf8').read()).values() for q in v] for m in M]; r = sum(g, []); b = [(q[0], len(v)) for q, v in zip(b, g)]
        F = lambda v: float(v) if v else np.nan; x = u(np.array([F(q.get('_RAJ2000')) for q in r]), np.array([F(q.get('_DEJ2000')) for q in r])); tables += len(b); nrow += len(r)
        for j, s in enumerate(S):
            sep = np.degrees(2 * np.arcsin(np.minimum(1, np.linalg.norm(x - p[j], axis=1) / 2))) * 3600
            for k in np.where(np.nan_to_num(sep, nan=1e9) < 10)[0]: add(s[0], owner(b, k), f'{sep[k]:.1f} arcsec')
    num = {s[1]: s[0] for s in S}; nt = nr = 0
    for i, (c, b) in enumerate(TICB):   # (b)
        f = f'{D}tic/{i}.tsv'
        if not os.path.exists(f): miss.append(f); continue
        r = [q for v in rows(open(f, encoding='utf8').read()).values() for q in v]; nt += len(b); nr += len(r)
        for k, q in enumerate(r):
            if q.get(c) in num: add(num[q[c]], owner(b, k), 'TIC number')
    for s in S:   # (c)
        for j in (0, 1):
            f = f'{D}large/{s[0]}_{j}.tsv'
            if not os.path.exists(f): miss.append(f); continue
            for t, v in rows(open(f, encoding='utf8').read()).items():
                if v: add(s[0], t, 'position')
    out = [dict(star=n, table=t, title=title.get(cat(t), ''), found_by=h) for (n, t), h in hit.items()]; many = collections.Counter(o['table'] for o in out); [o.update(stars_of_23=many[o['table']]) for o in out]; out.sort(key=lambda o: (o['star'], o['stars_of_23'], o['table']))
    w = csv.DictWriter(open(RES + '093_published_tables.tsv', 'w', newline='', encoding='utf8'), list(out[0]), delimiter='\t'); w.writeheader(); w.writerows(out)
    print(f'(a) {tables} tables, {nrow:,} rows; (b) {nt} tables, {nr:,} rows; (c) {len(LARGE)} large tables; missing files: {len(miss)}', miss[:5])
    for s in S: v = [o for o in out if o['star'] == s[0]]; print('\n==', s[0], len(v), 'tables'); [print('  ', o['table'], '|', o['title'][:88], '|', o['found_by'], f"({o['stars_of_23']})") for o in v if not s[0].startswith('control') or o['stars_of_23'] < 4]
