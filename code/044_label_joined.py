# Step 044. One label for each joined star, in the order fixed in Text S1 of the paper: known, double star likely, wrong star or instrument likely, open.
# Out: results/044_labels.tsv ; Gaia answers kept in planet_data/raw/gaia_dr4_joined/. Only star positions are sent to the archive.
import csv, os, sys, time, uuid, importlib.util, collections, urllib.request, hashlib, numpy as np
sp = importlib.util.spec_from_file_location('j', 'code/041_join_all.py'); K = importlib.util.module_from_spec(sp); sp.loader.exec_module(K); RES = K.RES; GD = K.R + 'raw/gaia_dr4_joined/'; os.makedirs(GD, exist_ok=True); F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan
J = list(csv.DictReader(open(RES + f'041_joined_real{K.TAG}.tsv'), delimiter='\t')); T = {int(r['tic']): r for r in J}; pos = {}; row = {}
for S in K.SECT:
    z = np.load(f'{K.ALL}{S}_stars.npz')
    for i in np.where(np.isin(z['tic'], np.array(list(T))))[0]: pos[int(z['tic'][i])] = z['meta'][i]; row.setdefault(int(z['tic'][i]), {})[S] = z['meta'][i]
# 1. known objects
N = list(csv.DictReader(open(K.R + 'processed/known_objects.tsv', encoding='utf8'), delimiter='\t')); u = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], 1)
from scipy.spatial import cKDTree
fin = [i for i, k in enumerate(N) if k['ra'] not in ('', 'nan')]; tree = cKDTree(u(np.array([float(N[i]['ra']) for i in fin]), np.array([float(N[i]['dec']) for i in fin]))); bytic = collections.defaultdict(list)
for i, k in enumerate(N):
    if k['tic']: bytic[k['tic']].append(i)
RANK = ['planet', 'candidate', 'false positive', 'eclipsing', 'gaia candidate']
def known(t):
    a, d = pos[t][3], pos[t][4]; p = u(np.array([a]), np.array([d]))[0]; near = [(np.degrees(np.linalg.norm(tree.data[q] - p)) * 3600, fin[q]) for q in tree.query_ball_point(p, np.radians(42 / 3600))]; own = [(0, i) for i in bytic[str(t)]] + [(s, i) for s, i in near if s <= 10]; side = [(s, i) for s, i in near if s > 10 and N[i]['kind'] in ('eclipsing', 'false positive')]; own.sort(key=lambda q: (RANK.index(N[q[1]]['kind']), q[0])); return own, sorted(side)
# 2. Gaia
def ask(name, query, up=None):       # one query to the Gaia archive, its answer kept on disk
    f = f'{GD}{name}_{hashlib.md5((query + (up or "")).encode()).hexdigest()[:10]}.csv'
    if not os.path.exists(f):
        edge = uuid.uuid4().hex; fields = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=query, **({'UPLOAD': 'stars,param:up'} if up else {})); body = ''.join(f'--{edge}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in fields.items()) + (f'--{edge}\r\nContent-Disposition: form-data; name="up"; filename="up.vot"\r\nContent-Type: application/x-votable+xml\r\n\r\n{up}\r\n' if up else '') + f'--{edge}--\r\n'
        job = urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/async', data=body.encode(), headers={'Content-Type': 'multipart/form-data; boundary=' + edge}), timeout=100).geturl(); ph = ''
        while ph not in ('COMPLETED', 'ERROR', 'ABORTED'): time.sleep(3); ph = urllib.request.urlopen(job + '/phase', timeout=60).read().decode().strip()
        if ph != 'COMPLETED': raise SystemExit(f'Gaia {name}: {ph} ' + urllib.request.urlopen(job + '/error', timeout=60).read().decode()[:400])
        open(f, 'wb').write(urllib.request.urlopen(job + '/results/result', timeout=100).read())
    return list(csv.DictReader(open(f)))
todo = sorted(T); src = collections.defaultdict(list); nss = collections.defaultdict(list)
for b in range(0, len(todo), 500):
    part = todo[b:b + 500]; up = '<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="stars"><FIELD name="n" datatype="int"/><FIELD name="ra" datatype="double"/><FIELD name="dec" datatype="double"/><DATA><TABLEDATA>' + ''.join(f'<TR><TD>{i}</TD><TD>{pos[t][3]:.7f}</TD><TD>{pos[t][4]:.7f}</TD></TR>' for i, t in enumerate(part)) + '</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
    q = ask('sources', 'select u.n, g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.ruwe from tap_upload.stars as u join gaiadr4.gaia_source as g on distance(point(u.ra, u.dec), point(g.ra, g.dec)) < 0.0117', up); near = collections.defaultdict(list)
    for r in q:
        t = part[int(r['n'])]; r['sep'] = np.hypot((float(r['ra']) - pos[t][3]) * np.cos(np.radians(pos[t][4])), float(r['dec']) - pos[t][4]) * 3600; src[t].append(r)
    ids = {}
    for t in part:                   # the star itself: the brightest source within 4 arcsec
        c = sorted((r for r in src[t] if r['sep'] < 4), key=lambda r: F(r['phot_g_mean_mag']))
        if c: ids[c[0]['source_id']] = t; c[0]['self'] = 1
    where = 'where source_id in (' + ','.join(sorted(ids)) + ')'; rv = {r['source_id']: r for r in ask('rvs', 'select source_id, rv_amplitude_robust, rv_nb_transits, rv_chisq_pvalue, rv_renormalised_gof, fraction_double_lined, rv_median, rv_std_dev, grvs_mag from gaiadr4.all_source_rvs ' + where)}
    for t in part:
        for r in src[t]:
            if r.get('self'): r.update({k: v for k, v in rv.get(r['source_id'], {}).items() if k != 'source_id'})
    for r in ask('orbits', 'select source_id, solution_type, period, eccentricity, semi_amplitude_primary, significance from gaiadr4.nss_two_body_orbit ' + where): nss[ids[r['source_id']]].append(r)
# 3. moments shared with other joined stars, and movement of the image
d = K.dips('real'); G = K.groups(d); mem = {}
for t, g in G.items():
    if t in T: tm = {round(float(v), 3) for v in T[t]['times'].split()}; mem[t] = [i for i in g if round(float(d['t'][i]), 3) in tm]
cam = {t: {S: int(m[1]) for S, m in row[t].items()} for t in mem}; ev = collections.defaultdict(list)
for t, g in mem.items():
    for i in g: ev[(int(d['sector'][i]), cam[t][int(d['sector'][i])])].append((float(d['t'][i]), t))
out = []
for t, r in T.items():
    own, side = known(t); g = mem[t]; sz = F(r['size']); me = [q for q in src[t] if q.get('self')]; m = me[0] if me else {}; dep = float(r['depth']); G0 = F(m.get('phot_g_mean_mag')); oth = [q for q in src[t] if m and q['source_id'] != m['source_id'] and F(q['phot_g_mean_mag']) - G0 < -2.5 * np.log10(dep)]
    vr = F(m.get('rv_nb_transits')) >= 10 and F(m.get('rv_chisq_pvalue')) < .01 and F(m.get('rv_renormalised_gof')) > 4; amp = F(m.get('rv_amplitude_robust')); orb = [q for q in nss[t] if F(q['semi_amplitude_primary']) > 3 or 'SB' in q['solution_type'] or 'Eclipsing' in q['solution_type']]
    off = np.hypot(d['cx'][g], d['cy'][g]) / d['depth'][g]; sg = np.hypot(d['cx'][g] / d['ecx'][g], d['cy'][g] / d['ecy'][g]); moved = int(((off > .5) & (sg > 3)).sum()); shared = 0
    for i in g: q = ev[(int(d['sector'][i]), cam[t][int(d['sector'][i])])]; n = sum(abs(a - d['t'][i]) < 1 / 24 and b != t for a, b in q); lam = max(len(q) / 26 / 12, .02); shared += n >= max(3, lam + 4 * np.sqrt(lam))
    why = []; note = []
    if sz > 16: why.append(f'size {sz:.0f} Earth radii')
    if not np.isfinite(sz) and dep > .02: why.append('deep, star size unknown')
    if int(r['other_dips']) and (float(r['other_depth']) > 1.3 * dep or float(r['other_depth']) < .7 * dep): why.append(f'another dip of {100 * float(r["other_depth"]):.2f}%')
    if vr and amp > 3: why.append(f'Gaia velocities vary by {amp:.0f} km/s')
    if orb: why.append('Gaia orbit ' + orb[0]['solution_type'] + f' {F(orb[0]["period"]):.2f} d')
    per = [float(p) for p in r['list'].split()]; same = [p for q in nss[t] for p in per if abs(F(q["period"]) / p - 1) < .002]
    if same: (why if orb else note).append(f'Gaia orbit agrees with an allowed period, {same[0]:.2f} d')
    if F(m.get('fraction_double_lined')) > .3: why.append('double lines in Gaia')
    bad = ([f'image moves at {moved} dips'] if moved >= 2 or (moved and len(g) == 2) else []) + ([f'{shared} dips at moments shared with other stars'] if shared >= 2 or (shared and len(g) == 2) else [])
    kn = '; '.join(dict.fromkeys(f'{N[i]["source"]}: {N[i]["name"]} ({N[i]["kind"]}{", P " + str(round(F(N[i]["period"]), 3)) if np.isfinite(F(N[i]["period"])) and F(N[i]["period"]) > 0 else ""})' for _, i in own)); ks = '; '.join(f'{N[i]["name"]} at {s:.0f} arcsec ({N[i]["kind"]})' for s, i in side[:3])
    label = 'known' if own or side else 'double star likely' if why else 'wrong star or instrument likely' if bad else 'open'; out.append(dict(tic=t, label=label, reason='; '.join(why + bad + note), known=kn, known_kind=N[own[0][1]]['kind'] if own else ('neighbour ' + N[side[0][1]]['kind'] if side else ''), known_nearby=ks, ra=round(pos[t][3], 6), dec=round(pos[t][4], 6), g_mag=G0, ruwe=F(m.get('ruwe')), parallax=F(m.get('parallax')), rv_amplitude=amp, rv_transits=F(m.get('rv_nb_transits')), neighbours=len(oth), brighter_neighbours=sum(F(q['phot_g_mean_mag']) < G0 for q in oth), image_offset=' '.join(f'{v:.2f}' for v in off), crowding=round(float(np.min([row[t][S][9] for S in row[t]])), 2), **{k: v for k, v in r.items() if k != 'tic'}))
out.sort(key=lambda r: (r['label'], F(r['size']) if np.isfinite(F(r['size'])) else 99)); w = csv.DictWriter(open(RES + f'044_labels{K.TAG}.tsv', 'w', newline='', encoding='utf8'), out[0].keys(), delimiter='\t'); w.writeheader(); w.writerows(out)
print(len(out), 'joined stars:', dict(collections.Counter(r['label'] for r in out)), '| known:', dict(collections.Counter(r['known_kind'] for r in out if r['label'] == 'known')), '| no Gaia source', sum(not np.isfinite(r['g_mag']) for r in out))
