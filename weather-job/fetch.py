"""fetch.py (N7): brings the newest files of every source into one folder, and says in raw.json what they are. Standard library only.

  python3 fetch.py --raw FOLDER [--now 2026-12-30T09:00:00Z]
  python3 fetch.py --raw FOLDER --last ADDRESS      only the last finished set from its public address, every file checked (build.py --prev wants it)

Every source stands alone: one that fails is written down in raw.json with its reason, and build.py keeps the last good files of that part. Addresses, terms and dates: SOURCES.md.
"""
import argparse, concurrent.futures as cf, hashlib, json, os, re, sys, time, urllib.error, urllib.request
from datetime import datetime, timedelta, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grib2

AGENT = 'parallax-atlas-weather/1 (static map data, one run every 30 minutes)'   # names the program, no person
S3 = 'https://%s.s3.amazonaws.com/'; GFS, SAT = S3 % 'noaa-gfs-bdp-pds', S3 % 'noaa-gmgsi-pds'
METARS = 'https://aviationweather.gov/data/cache/metars.cache.csv.gz'; AURORA = 'https://services.swpc.noaa.gov/json/ovation_aurora_latest.json'
BIG = 40_000_000
A, H, G = ' m above ground', 'surface', ' mb'
# what is taken from the model: at both hours, and what only the clouds need, at the hour before too
SKY = [('TMP', H), ('TMP', '2 m above ground'), ('LCDC', 'low cloud layer'), ('MCDC', 'middle cloud layer'), ('HCDC', 'high cloud layer'), ('SNOD', H), ('ICEC', H), ('LAND', H)]
SFC = SKY + [('UGRD', '10 m above ground'), ('VGRD', '10 m above ground'), ('GUST', H), ('DPT', '2 m above ground'), ('PRATE', H), ('CPOFP', H), ('CAPE', H), ('HGT', 'cloud ceiling'), ('HGT', H), ('HGT', '0C isotherm'), ('VIS', H), ('PRMSL', 'mean sea level')]
WIND = [850, 700, 500, 250, 100]; PROFILE = [850, 700, 600, 500, 400, 300, 250, 200, 150, 100]
AIR = [(k, '%d mb' % p) for p in WIND for k in ('UGRD', 'VGRD')]; COLUMN = [(k, '%d mb' % p) for p in PROFILE for k in ('TMP', 'HGT')]
SEA = [('HTSGW', H), ('PERPW', H), ('DIRPW', H)]
GLM_MINUTES = 10


def get(url, rng=None, tries=3, limit=BIG):
    for i in range(tries):
        try:
            q = urllib.request.Request(url, headers={'User-Agent': AGENT})
            if rng: q.add_header('Range', 'bytes=%d-%s' % (rng[0], '' if rng[1] is None else rng[1]))
            with urllib.request.urlopen(q, timeout=45) as r:
                if rng and r.status != 206: raise ValueError('the server sent the whole file instead of a part')
                b = r.read(limit + 1)
            if len(b) > limit: raise ValueError('larger than expected: ' + url)
            return b
        except urllib.error.HTTPError as e:
            if e.code in (403, 404) or i == tries - 1: raise
        except (OSError, ValueError):
            if i == tries - 1: raise
        time.sleep(2 * (i + 1))


def keys(base, prefix, after=''):   # the names in a public bucket, with their sizes
    out, more = [], ''
    while True:
        x = get(base + '?list-type=2&prefix=' + prefix + ('&start-after=' + after if after else '') + more).decode()
        out += [(k, int(s)) for k, s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>', x, re.S)]; m = re.search(r'<NextContinuationToken>([^<]+)', x)
        if not m or len(out) > 5000: return out
        more = '&continuation-token=' + urllib.request.quote(m[1], safe='')


def iso(t): return t.strftime('%Y-%m-%dT%H:%M:%SZ')


class Raw:
    def __init__(self, folder, now): self.dir, self.now, self.files, self.errors = folder, now, [], {}; os.makedirs(folder, exist_ok=True)

    def put(self, group, name, data, **what):
        with open(os.path.join(self.dir, name), 'wb') as f: f.write(data)
        self.files.append({'group': group, 'file': name, 'bytes': len(data), **what})

    def grib(self, group, name, url, wanted, idx=None, **what):
        idx = idx or get(url + '.idx').decode(); r = grib2.ranges(idx, set(wanted)); gone = [w for w in wanted if w not in r]
        if gone: raise ValueError(f'{url} has no {gone[:3]}')
        with cf.ThreadPoolExecutor(6) as ex: parts = list(ex.map(lambda w: get(url, r[w]), dict.fromkeys(wanted)))
        self.put(group, name, b''.join(parts), url=url, **what)


def clouds(raw):   # the two newest hours that have an infrared picture; visible belongs to the same hour
    found = []
    for back in range(7):
        t = (raw.now - timedelta(hours=back)).replace(minute=0, second=0, microsecond=0); k = keys(SAT, t.strftime('GMGSI_LW/%Y/%m/%d/%H/'))
        if k: found.append((t, k[-1][0]))
        if len(found) == 2: break
    if len(found) < 2: raise ValueError('no two infrared mosaics in the last seven hours')
    def one(a):
        t, key = a; vis = keys(SAT, t.strftime('GMGSI_VIS/%Y/%m/%d/%H/')); return t, key, get(SAT + key), vis and vis[-1][0], get(SAT + vis[-1][0]) if vis else None
    with cf.ThreadPoolExecutor(2) as ex:
        for t, key, lw, vkey, vis in ex.map(one, found):
            raw.put('clouds', f'lw-{t:%Y%m%d%H}.nc', lw, url=SAT + key, time=iso(t), band='LW')
            if vis: raw.put('clouds', f'vis-{t:%Y%m%d%H}.nc', vis, url=SAT + vkey, time=iso(t), band='VIS')


def stations(raw): raw.put('stations', 'metars.csv.gz', get(METARS), url=METARS, time=iso(raw.now))


def hours(now):   # the model speaks every three hours: the one before now, the one after, and one more before for the satellite pictures
    a = now.replace(minute=0, second=0, microsecond=0) - timedelta(hours=now.hour % 3); return a - timedelta(hours=3), a, a + timedelta(hours=3)


def model(raw):
    p, a, b = hours(raw.now); why = ''
    c = a - timedelta(hours=6); c = c.replace(hour=c.hour // 6 * 6)   # so that every hour used is a forecast of three hours or more (the analysis has no rain and no clouds)
    for _ in range(4):
        name = lambda t, g: f'{GFS}gfs.{c:%Y%m%d}/{c:%H}/atmos/gfs.t{c:%H}z.pgrb2.{g}.f{int((t - c).total_seconds() // 3600):03d}'
        wave = lambda t: f'{GFS}gfs.{c:%Y%m%d}/{c:%H}/wave/gridded/gfswave.t{c:%H}z.global.0p25.f{int((t - c).total_seconds() // 3600):03d}.grib2'
        try: idx = {(t, g): get(name(t, g) + '.idx').decode() for t in (p, a, b) for g in ('0p50', '1p00')}
        except (OSError, ValueError) as e: why = str(e); c -= timedelta(hours=6); continue
        run = iso(c)
        for tag, t, sfc in (('p', p, SKY), ('a', a, SFC), ('b', b, SFC)): raw.grib('model', f'sfc-{tag}.grib2', name(t, '0p50'), sfc, idx[t, '0p50'], time=iso(t), run=run, part='sfc')
        for tag, t, lev in (('p', p, COLUMN), ('a', a, COLUMN + AIR), ('b', b, AIR)): raw.grib('model', f'air-{tag}.grib2', name(t, '1p00'), lev, idx[t, '1p00'], time=iso(t), run=run, part='air')
        try:
            for tag, t in (('a', a), ('b', b)): raw.grib('sea', f'sea-{tag}.grib2', wave(t), SEA, time=iso(t), run=run)
        except (OSError, ValueError) as e: raw.errors['sea'] = str(e)
        return
    raise ValueError('no run of the model has these hours: ' + why)


def lightning(raw):   # GOES-19 (east) and GOES-18 (west): a file every 20 seconds each
    t0 = raw.now - timedelta(minutes=GLM_MINUTES + 1); names = []
    for sat in ('noaa-goes19', 'noaa-goes18'):
        for t in sorted({t0.replace(minute=0), raw.now.replace(minute=0)}):
            for k, n in keys(S3 % sat, t.strftime('GLM-L2-LCFA/%Y/%j/%H/')):
                m = re.search(r'_s(\d{13})', k); s = m and datetime.strptime(m[1], '%Y%j%H%M%S').replace(tzinfo=timezone.utc)
                if s and t0 <= s <= raw.now: names.append((sat, k, s))
    if len(names) < 6: raise ValueError(f'only {len(names)} lightning files in the last {GLM_MINUTES} minutes')
    with cf.ThreadPoolExecutor(8) as ex: got = list(ex.map(lambda n: get(S3 % n[0] + n[1]), names))
    for (sat, k, s), b in zip(names, got): raw.put('lightning', k.split('/')[-1], b, url=S3 % sat + k, time=iso(s), sat=sat[5:])


def aurora(raw): raw.put('aurora', 'aurora.json', get(AURORA), url=AURORA, time=iso(raw.now))


def last(address, folder):   # the set that is on the air now: index.json, and each file it names if its fingerprint is right
    os.makedirs(folder, exist_ok=True); b = get(address + 'index.json', limit=100_000); ix = json.loads(b); n = 0
    if ix.get('v') != 1: raise ValueError('no index of version 1')
    for f in ix['files'].values():
        p = f['path']
        if not re.fullmatch(r'[\w-]+\.(bin|json|webp)', p) or p == 'index.json': raise ValueError('a path that is none')
        d = get(address + p, limit=9_000_000)
        if hashlib.sha256(d).hexdigest() != f['sha256']: raise ValueError(p + ' is not the file the index speaks of')
        with open(os.path.join(folder, p), 'wb') as h: h.write(d)
        n += len(d)
    with open(os.path.join(folder, 'index.json'), 'wb') as h: h.write(b)   # last, so that a folder with an index is a whole set
    print(f'the last set, made {ix["made"]}: {len(ix["files"])} files, {n:,} bytes')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--raw', required=True); ap.add_argument('--now'); ap.add_argument('--last', metavar='ADDRESS'); ap.add_argument('--only', help='some of: clouds,stations,model,lightning,aurora')
    a = ap.parse_args()
    if a.last:
        try: return last(a.last.rstrip('/') + '/', a.raw)
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as e: sys.exit(f'::warning::there is no last set to go on from: {type(e).__name__}: {e}'[:300])
    now = datetime.fromisoformat(a.now.replace('Z', '+00:00')) if a.now else datetime.now(timezone.utc); raw = Raw(a.raw, now)
    for f in (clouds, stations, model, lightning, aurora):
        if a.only and f.__name__ not in a.only.split(','): continue
        t = time.time(); before = len(raw.files)
        try: f(raw); print(f'{f.__name__}: {len(raw.files) - before} files, {sum(x["bytes"] for x in raw.files[before:]) / 1e6:.1f} MB, {time.time() - t:.1f} s')
        except Exception as e: raw.errors[f.__name__] = f'{type(e).__name__}: {e}'[:300]; raw.files = [x for x in raw.files if x['group'] != f.__name__]; print(f'::warning::{f.__name__} failed: {raw.errors[f.__name__]}')
    with open(os.path.join(a.raw, 'raw.json'), 'w') as f: json.dump({'now': iso(now), 'files': raw.files, 'errors': raw.errors}, f, indent=1)
    if not raw.files: sys.exit('nothing could be fetched')


if __name__ == '__main__': main()
