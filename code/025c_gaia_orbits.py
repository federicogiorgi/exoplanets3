# Step 025c. Full Gaia DR4 orbits of the candidates matched in step 025b. Usage: 025c_gaia_orbits.py [output folder]
import csv, sys, time, urllib.parse, urllib.request
D = 'planet_data/raw/velocities/'; out = sys.argv[1] if len(sys.argv) > 1 else D; T = 'https://gea.esac.esa.int/tap-server/tap/async'
ids = sorted({r['source_id'] for r in csv.DictReader(open(D + 'matches.tsv', encoding='utf8'), delimiter='\t')})
def get(u, d=None): return urllib.request.urlopen(u, urllib.parse.urlencode(d).encode() if d else None, timeout=60)
for table, name in (('nss_two_body_orbit', 'orbits'), ('nss_two_body_orbit_supp', 'orbits_supp')):
    job = get(T, dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=f'select * from gaiadr4.{table} where source_id in ({",".join(ids)})')).geturl()
    for _ in range(25):
        phase = get(job + '/phase').read().decode().strip()
        if phase in ('COMPLETED', 'ERROR', 'ABORTED'): break
        time.sleep(2)
    if phase != 'COMPLETED': sys.exit(f'{name}: {phase}')
    x = get(job + '/results/result').read(); open(f'{out}/{name}.csv', 'wb').write(x); print(name, x.count(b'\n'), 'lines')
