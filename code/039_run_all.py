# Step 039. Read and search all TESS sectors (1 to 86), light load, can be stopped and started again at any time.
# Usage: 039_run_all.py            starts everything and waits for the end
#        039_run_all.py status     progress and expected end
# The file planet_data/logs/pause stops new work until it is removed.
import os, sys, time, subprocess, shutil, importlib.util, datetime
CODE = 'code/'; R = 'planet_data/'; LOG = R + 'logs/'; PAUSE = LOG + 'pause'; COMP = R + 'raw/tess_spoc/compact/'; DIPS = R + 'processed/dips/'
MODES = ('real', 'upside', 'inject'); FETCH = 4; SEARCH = 6; ORDER = [4, 30] + [s for s in range(1, 82) if s not in (4, 30)]; LAST = [82, 83, 84, 85, 86]
def chunks(S): return -(-sum(l[0] != '#' for l in open(f'{R}raw/tess_spoc/targets/s{S:04d}.csv')) // 1000)
NC = {S: chunks(S) for S in ORDER + LAST}
def have(p): return set(os.listdir(p)) if os.path.isdir(p) else set()
def missing(S, w=0, W=1): h = have(f'{COMP}s{S:04d}'); return [c for c in range(w, NC[S], W) if f'{c:03d}.npz' not in h]
def wait_pause():
    while os.path.exists(PAUSE) or shutil.disk_usage('.').free < 3e11: time.sleep(20)
def fetch(sectors, w, W, threads):
    for turn in range(200):
        left = 0
        for S in sectors:
            wait_pause()
            if missing(S, w, W):
                subprocess.run([sys.executable, CODE + '030_fetch_light_curves.py', str(S), f'{w}/{W}', str(threads)], stdout=open(f'{LOG}039_read_s{S}_{w}.log', 'a'), stderr=subprocess.STDOUT); left += len(missing(S, w, W))
        if not left: return
        time.sleep(300)                  # network or archive trouble: try again later
def search(w):
    sp = importlib.util.spec_from_file_location('d', CODE + '031_dip_search.py'); D = importlib.util.module_from_spec(sp); sp.loader.exec_module(D)
    todo = {(m, S, c) for m in MODES for S in ORDER + LAST for c in range(NC[S]) if c % SEARCH == w}
    while todo:
        did = 0; ready = {S: have(f'{COMP}s{S:04d}') for S in NC}; done = {m: have(DIPS + m) for m in MODES}; todo = {(m, S, c) for m, S, c in todo if f's{S:04d}_{c:03d}.npz' not in done[m]}
        for S in ORDER + LAST:
            for c in sorted({c for m, s, c in todo if s == S and f'{c:03d}.npz' in ready[S]}):
                for m in MODES:
                    wait_pause()
                    while w >= SEARCH // 2 and (datetime.datetime.now().hour >= 22 or datetime.datetime.now().hour < 3): time.sleep(60)
                    if (m, S, c) in todo:
                        try: did += D.one(S, c, m)
                        except Exception as e: print('error', m, S, c, repr(e)[:200], flush=True)
        if todo and not did: time.sleep(30)
def status():
    a = sum(NC.values()); r = {S: NC[S] - len(missing(S)) for S in NC}; d = {m: len([f for f in have(DIPS + m) if 'tmp' not in f]) for m in MODES}; print(f'{datetime.datetime.now():%d %b %H:%M}  read {sum(r.values())} of {a} thousand light curves; searched', ', '.join(f'{m} {v}' for m, v in d.items()), f'; free disk {shutil.disk_usage(".").free / 1e12:.2f} TB')
    vol = {int(l.split('\t')[0]): float(l.split('\t')[2]) for l in open('results/036_volume.tsv').read().splitlines()[1:] if l.split('\t')[1] != '0'}; now = time.time(); print('sectors complete', sum(r[S] == NC[S] for S in NC), '| in progress', {S: f'{r[S]}/{NC[S]}' for S in NC if 0 < r[S] < NC[S]})
    for nm, q in (('cloud', ORDER), ('MAST', LAST)):
        new = [(S, os.path.getmtime(f'{COMP}s{S:04d}/{f}')) for S in q for f in have(f'{COMP}s{S:04d}') if f.endswith('.npz') and 'tmp' not in f]; rec = sum(vol[S] * 1000 for S, t in new if now - t < 3600); span = min(3600, now - min([t for _, t in new if now - t < 3600], default=now)); left = sum(vol[S] * 1000 * (NC[S] - r[S]) for S in q)
        if rec and span > 60: print(f'{nm}: {rec / span / 1e6:.0f} MB/s in the last hour, {left / 1e12:.2f} TB left, about {left / (rec / span) / 3600:.1f} hours')
if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'status': status()
    elif a and a[0] == 'read': fetch(LAST if a[1] == 'mast' else ORDER, *( (0, 1, 12) if a[1] == 'mast' else (int(a[1]), FETCH, 24)))
    elif a and a[0] == 'search': search(int(a[1]))
    else:
        env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'); env.pop('LC_OUT', None); jobs = {}; open(LOG + '039_start.txt', 'a').write(f'{time.time():.0f}\n')
        for k in [('read', str(w)) for w in range(FETCH)] + [('read', 'mast')] + [('search', str(w)) for w in range(SEARCH)]: jobs[k] = None
        tries = {k: 0 for k in jobs}
        while jobs:
            for k in list(jobs):
                p = jobs[k]
                if p is None or (p.poll() not in (None, 0) and tries[k] < 50):
                    if p is not None: print(datetime.datetime.now(), k, 'stopped with', p.returncode, 'and is started again', flush=True)
                    tries[k] += 1; jobs[k] = subprocess.Popen([sys.executable, CODE + '039_run_all.py', *k], stdout=open(f'{LOG}039_{"_".join(k)}.log', 'a'), stderr=subprocess.STDOUT, env=env, creationflags=getattr(subprocess, 'BELOW_NORMAL_PRIORITY_CLASS', 0))
                elif p.poll() is not None: print(datetime.datetime.now(), k, 'finished', p.returncode, flush=True); del jobs[k]
            time.sleep(10)
        status()
