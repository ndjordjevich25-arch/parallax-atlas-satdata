#!/usr/bin/env python3
"""build.py (N7): the raw files of fetch.py -> the weather the atlas reads: a dozen small files and index.json.

  python3 build.py --raw FOLDER --out FOLDER [--prev FOLDER] [--small]

Rules: every part (clouds, stations, model, sea, lightning, aurora, spots) is made and checked alone. A part that fails or fails its checks keeps the files of the last good set (--prev), with their own times,
until they are too old to be called weather (KEEP). index.json is written last, and only when the whole set passes verify(). Otherwise: exit code 1 and nothing in --out that could be published.
Files are named after their content, so what did not change keeps its address and is not downloaded again. The files of the set before stay for one more run, for pages that have just read the old index.
--small: for tests, coarse raw files and few stations are fine. The format of the files: FORMAT.md.
"""
import argparse, gzip, hashlib, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import clouds, grib2, metar, storms

V, LIMIT = 1, 8_000_000
KEEP = {'clouds': 8, 'stations': 3, 'model': 9, 'sea': 12, 'lightning': 0.75, 'aurora': 3, 'spots': 6}   # hours after its own time that a part may still be shown
NI, NJ = 720, 361   # the 0.5 degree grid: columns from 0 to 359.5 east, rows from 90 to -90, as in GFS
stamp = lambda s: datetime.fromisoformat(s.replace('Z', '+00:00')).timestamp()
iso = lambda t: datetime.fromtimestamp(t, timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


class Bad(ValueError): pass


def need(ok, why):
    if not ok: raise Bad(why)


# ---- planes of bytes -------------------------------------------------------------------------------------------------------------------------------------------------
# lin: value = o + s * byte   log: value = o * (2^(byte / s) - 1)   255 = no value where `gap` is set. `d`: each byte is the difference to its left neighbour (mod 256), which packs smooth fields better
PLANES = {'u': ('lin', -64, .5), 'v': ('lin', -64, .5), 'gust': ('lin', 0, .4), 'temp': ('lin', -90, .6), 'dep': ('lin', 0, .4), 'rain': ('log', .05, 24), 'snow': ('log', .05, 24), 'low': ('lin', 0, .02), 'base': ('lin', 0, 60),
          'vis': ('log', 50, 28), 'cape': ('lin', 0, 25), 'cover': ('lin', 0, .02), 'top': ('lin', 0, 100), 'thick': ('lin', 0, .04), 'oro': ('lin', -100, 25), 'zero': ('lin', 0, 25), 'hs': ('lin', 0, .1), 'tp': ('lin', 0, .1), 'dir': ('lin', 0, 1.5), 'air': ('lin', -127, 1), 'aurora': ('lin', 0, 1), 'snowd': ('log', .01, 25), 'ice': ('lin', 0, .01)}


def plane(name, a, kind=None, gap=False):
    f, o, s = PLANES[kind or name]; x = np.nan_to_num(a, nan=0.0).astype(np.float64); top = 254 if gap else 255
    q = np.clip(np.rint((x - o) / s if f == 'lin' else np.log2(np.maximum(x, 0) / o + 1) * s), 0, top).astype(np.uint8)
    if gap: q[~np.isfinite(a)] = 255
    d = np.diff(q, axis=1, prepend=np.zeros((q.shape[0], 1), np.uint8)); smooth = len(gzip.compress(d.tobytes(), 5)) < len(gzip.compress(q.tobytes(), 5))
    return {'k': name, 'f': f, 'o': o, 's': s, **({'gap': 1} if gap else {}), **({'d': 1} if smooth else {}), 'shape': q.shape}, (d if smooth else q).tobytes()


def grid_file(planes):
    """-> the description for index.json and the bytes of the file. Every plane has the same rows and columns."""
    sh = planes[0][0]['shape']; need(all(p[0]['shape'] == sh for p in planes), 'planes of different size in one file'); desc = [{k: v for k, v in p[0].items() if k != 'shape'} for p in planes]
    return {'grid': [sh[1], sh[0]], 'planes': desc}, gzip.compress(b''.join(p[1] for p in planes), 9, mtime=0)


def unpack(desc, data):   # the same as site/weather/grid.mjs does it; for verify() and the tests
    ni, nj = desc['grid']; raw = np.frombuffer(gzip.decompress(data), np.uint8); need(raw.size == ni * nj * len(desc['planes']), 'a grid file of the wrong length'); out = {}
    for i, p in enumerate(desc['planes']):
        q = raw[i * ni * nj:(i + 1) * ni * nj].reshape(nj, ni); q = np.cumsum(q, 1, dtype=np.uint8) if p.get('d') else q; x = p['o'] + p['s'] * q.astype(np.float64) if p['f'] == 'lin' else p['o'] * (2 ** (q / p['s']) - 1)
        out[p['k']] = np.where(q == 255, np.nan, x) if p.get('gap') else x
    return out


# ---- reading the raw files --------------------------------------------------------------------------------------------------------------------------------------------
class Raw:
    def __init__(self, folder, small):
        self.dir, self.small = folder, small; j = json.load(open(os.path.join(folder, 'raw.json'))); self.now, self.files, self.errors = stamp(j['now']), j['files'], j['errors']; self.cache = {}

    def of(self, group):
        f = [x for x in self.files if x['group'] == group]; need(f, self.errors.get(group) or self.errors.get('model' if group == 'sea' else group) or 'no raw files'); return f

    def bytes(self, f):
        with open(os.path.join(self.dir, f['file']), 'rb') as h: return h.read()

    def fields(self, part):   # the model: [(time, {(name, level): grid})] in order of time
        if part not in self.cache:
            fs = sorted((f for f in self.of('sea' if part == 'sea' else 'model') if part == 'sea' or f['part'] == part), key=lambda f: f['time'])
            self.cache[part] = [(stamp(f['time']), {(m['name'], m['level']): m['values'] for m in grib2.messages(self.bytes(f))}) for f in fs]
        return self.cache[part]


def half(a):   # any regular grid of the model -> the 0.5 degree grid (thinned, or filled in between when it is coarser: tests only)
    nj, ni = a.shape
    if (ni, nj) == (NI, NJ): return a
    if ni % NI == 0 and (nj - 1) % (NJ - 1) == 0: return a[::(nj - 1) // (NJ - 1), ::ni // NI]
    y = np.linspace(0, nj - 1, NJ); j = np.minimum(y.astype(int), nj - 2); f = (y - j)[:, None]; x = np.arange(NI) * ni / NI; i = x.astype(int); g = x - i; r = a[:, i % ni] * (1 - g) + a[:, (i + 1) % ni] * g; return (r[j] * (1 - f) + r[j + 1] * f).astype(np.float32)


def between(steps, key, t, fn=lambda x: x):   # a field at time t: straight between the two hours around it; outside, the nearest
    has = [(s, f[key]) for s, f in steps if key in f]; need(has, f'the model has no {key}'); a = max((x for x in has if x[0] <= t), key=lambda x: x[0], default=has[0]); b = min((x for x in has if x[0] >= t), key=lambda x: x[0], default=has[-1])
    if a[0] == b[0]: return fn(a[1])
    k = (t - a[0]) / (b[0] - a[0]); return fn(a[1]) * (1 - k) + fn(b[1]) * k


# ---- the parts. Each returns [(name, extension, bytes, description)] and raises when something is not right ---------------------------------------------------------------
def sky_one(args):   # one hour of the satellites; runs in its own process
    folder, small, t, lwf, visf = args; raw = Raw(folder, small); nx, ny = (1024, 512) if small else (4096, 2048); sfc, air = raw.fields('sfc'), raw.fields('air'); up = lambda a: clouds.up(a, nx, ny); H = 'surface'
    f = lambda k, s=1.0: up(between(sfc, k, t, np.nan_to_num)) * s; lev = [l for l in (850, 700, 600, 500, 400, 300, 250, 200, 150, 100) if any(('TMP', f'{l} mb') in x for _, x in air)]
    m = {'skin': f(('TMP', H)), 'air2': f(('TMP', '2 m above ground')), 'low': f(('LCDC', 'low cloud layer'), .01), 'mid': f(('MCDC', 'middle cloud layer'), .01), 'high': f(('HCDC', 'high cloud layer'), .01), 'snow': f(('SNOD', H)), 'ice': f(('ICEC', H)),
         'oro': f(('HGT', H)), 'T': [up(between(air, ('TMP', f'{l} mb'), t)) for l in lev], 'Z': [up(between(air, ('HGT', f'{l} mb'), t)) for l in lev]}
    lw, rows, _ = clouds.mosaic(raw.bytes(lwf)); lw = clouds.to_map(lw, rows, nx, ny); vis = None
    if visf: v, rows, _ = clouds.mosaic(raw.bytes(visf)); vis = clouds.to_map(v, rows, nx, ny)
    g = np.asarray(Image.open(os.path.join(HERE, 'ground.png'))).astype(np.float32) / 200; k = max(1, nx // g.shape[1]); s = max(1, g.shape[1] // nx); g = np.repeat(np.repeat(g[::s, ::s], k, 0), k, 1)
    cover, thick, top, sat = clouds.make(lw, vis, t + 300, m, g, nx, ny); w = np.cos(np.radians(90 - (np.arange(ny) + .5) * 180 / ny)); mean = float((cover.mean(1) * w).sum() / w.sum()); band = np.abs(np.arange(ny) - ny / 2) < ny / 3
    hole = float(np.isnan(lw[band]).mean()); need(hole < .03, f'{hole:.0%} of the infrared picture is missing'); need(.3 < mean < .85, f'a mean cover of {mean:.2f} is not the Earth'); warm = float(np.nanpercentile(clouds.kelvin(lw[band]), 90)); need(278 < warm < 312, f'the infrared picture is {warm:.0f} K warm')
    pts = [clouds_to_grid(x) for x in (cover, thick * cover, top * cover)]; c = np.maximum(pts[0], 1e-3); planes = [plane('cover', pts[0]), plane('top', np.where(pts[0] > .02, pts[2] / c, 0)), plane('thick', np.where(pts[0] > .02, pts[1] / c, 0))]
    return t, clouds.picture(cover, thick, top, 58), grid_file(planes), {'mean cover': round(mean, 3), 'visible': bool(visf), 'size': [nx, ny]}


def clouds_to_grid(a):   # the mean over half a degree around each point of the grid
    ny, nx = a.shape; r = nx / NI; cs = np.zeros((ny + 1, nx + 1)); cs[1:, 1:] = np.cumsum(np.cumsum(a, 0, dtype=np.float64), 1); ye = np.clip((np.arange(NJ + 1) - .5) * (ny / 360), 0, ny); xe = (np.arange(NI + 1) - .5) * r
    def row(y): j = min(int(y), ny - 1); return cs[j] + (cs[j + 1] - cs[j]) * (y - j)
    R = np.stack([row(y) for y in ye]); n = np.floor(xe / nx); x = xe - n * nx; i = np.minimum(x.astype(int), nx - 1); C = R[:, i] + (R[:, i + 1] - R[:, i]) * (x - i) + R[:, -1:] * n; box = np.diff(np.diff(C, axis=0), axis=1) / (np.diff(ye)[:, None] * r)
    return np.roll(box, -(NI // 2), 1)   # the map starts at 180 west, the grid at Greenwich


def part_clouds(raw):
    fs = raw.of('clouds'); hours = sorted({f['time'] for f in fs}); need(len(hours) == 2, 'not two hours of clouds'); pick = lambda h, b: next((f for f in fs if f['time'] == h and f['band'] == b), None)
    jobs = [(raw.dir, raw.small, stamp(h), pick(h, 'LW'), pick(h, 'VIS')) for h in hours]; need(all(j[3] for j in jobs), 'an hour without infrared'); need(raw.now - stamp(hours[-1]) < 6 * 3600, 'the newest cloud picture is over six hours old')
    with ProcessPoolExecutor(2) as ex: done = list(ex.map(sky_one, jobs))
    out = []
    for i, (t, pic, (desc, data), note) in enumerate(done):
        size = note.pop('size'); tag = 'ab'[i]
        out += [(f'clouds-{tag}', 'webp', pic, {'time': iso(t), 'size': [size[0], size[1] * 3 // 2], 'map': size, 'source': 'NOAA GMGSI, GFS', 'note': note}), (f'sky-{tag}', 'bin', data, {'time': iso(t), 'source': 'NOAA GMGSI, GFS', **desc})]
    return out


def part_stations(raw):
    rows = [r for f in raw.of('stations') for r in metar.cache_rows(raw.bytes(f))]; now = datetime.fromtimestamp(raw.now, timezone.utc); best = {}; lost = 0
    for r in rows:
        try: la, lo, el = float(r['latitude']), float(r['longitude']), float(r.get('elevation_m') or 0)
        except (ValueError, KeyError, TypeError): lost += 1; continue
        m = metar.parse(r['raw_text'] or ''); t = m and metar.when(m, now)
        if not t or not (-90 <= la <= 90 and -180 <= lo <= 180) or (la == 0 and lo == 0) or el > 6000 or raw.now - t > 7800: lost += 1; continue
        if m['id'] not in best or best[m['id']][0] < t: best[m['id']] = (t, la, lo, max(-450, el if el > -450 else 0), m)
    need(len(best) >= (40 if raw.small else 2000), f'only {len(best)} airports'); need(lost < .5 * len(rows) + 50, f'{lost} of {len(rows)} reports could not be used'); S = [best[k] for k in sorted(best)]
    model = None
    try: model = {k: between(raw.fields('sfc'), k, raw.now) for k in (('TMP', '2 m above ground'), ('HGT', 'surface'), ('UGRD', '10 m above ground'), ('VGRD', '10 m above ground'))}
    except Exception as e: print('stations: no model to compare with:', e)
    c = {k: [] for k in ('lat', 'lon', 'elev', 'min', 'dir', 'wind', 'gust', 'vis', 'cover', 'upto', 'base', 'rain', 'snow', 'thunder', 'temp', 'dew', 'wx')}; words, odd = [''], 0; r10 = lambda x: None if x is None else round(x * 10)
    for t, la, lo, el, m in S:
        T, D, W, Du = m['temp'], m['dew'], m['wind'], m['wind_dir']
        if T is not None and not -90 < T < 58 or D is not None and T is not None and D > T + 1.5: T = D = None
        if W is not None and W > 75: W = None
        if model:   # a report that has nothing in common with the air around it is a broken instrument
            g = lambda k: float(model[k][int(round((90 - la) * (model[k].shape[0] - 1) / 180)), int(round((lo % 360) * model[k].shape[1] / 360)) % model[k].shape[1]])
            if T is not None and abs(T + 273.15 - g(('TMP', '2 m above ground')) + .0065 * (el - g(('HGT', 'surface')))) > 22: T = D = None; odd += 1
            if W is not None and abs(W - np.hypot(g(('UGRD', '10 m above ground')), g(('VGRD', '10 m above ground')))) > 32: W = Du = None; odd += 1
        s = metar.summary(m); wx = ' '.join(m['wx']); words += [wx] if wx not in words else []; more = lambda v: None if v is None else -round(v) if m['vis_more'] else round(v)
        for k, v in zip(c, (round(la * 1000), round(lo * 1000), round(el), round((raw.now - t) / 60), Du, r10(W), r10(m['gust']) if W is not None else None, more(m['vis']), None if s['cover'] is None else round(s['cover'] * 100), None if s['upto'] is None else round(s['upto']),
                            None if s['base'] is None else round(s['base']), round(m['rain'] * 100), round(m['snow'] * 100), round(m['thunder'] * 2), r10(T), r10(D), words.index(wx))): c[k].append(v)
    need(np.median(c['min']) < 100, 'the reports are old'); need(sum(x is not None for x in c['temp']) > .8 * len(S), 'too few temperatures')
    data = json.dumps({'v': V, 'to': iso(raw.now), 'id': ''.join(m[4]['id'] for m in S), 'words': words, **c}, separators=(',', ':')).encode()
    return [('stations', 'json', data, {'time': iso(raw.now), 'n': len(S), 'source': 'NOAA Aviation Weather Center (METAR)', 'note': {'reports': len(rows), 'not used': lost, 'odd values left out': odd}})]


def part_model(raw):
    sfc, air = raw.fields('sfc'), raw.fields('air'); H, C = 'surface', -273.15; full = [(t, f) for t, f in sfc if ('PRATE', H) in f]; need(len(full) == 2, 'the model has not two hours'); need(full[0][0] - 600 <= raw.now <= full[1][0] + 600, 'the model is for another time'); out = []
    f0 = next(f for f in raw.files if f['group'] == 'model')
    for tag, (t, f) in zip('ab', full):
        g = lambda k, l=H: np.nan_to_num(half(f[k, l])); T, D, pr, ice = g('TMP', '2 m above ground') + C, g('DPT', '2 m above ground') + C, g('PRATE') * 3600, np.clip(g('CPOFP'), 0, 100) / 100; u, v = g('UGRD', '10 m above ground'), g('VGRD', '10 m above ground')
        need(180 < T.min() - C and T.max() < 62 and -5 < np.average(T.mean(1), weights=np.cos(np.radians(np.linspace(90, -90, NJ)))) < 30, 'temperatures that are not the Earth'); need(np.hypot(u, v).max() < 100, 'winds over 100 m/s at the ground'); need(.02 < (pr > .1).mean() < .5, 'rain nowhere or everywhere'); need(np.isfinite(f['TMP', '2 m above ground']).all(), 'holes in the model')
        base = np.maximum(g('HGT', 'cloud ceiling'), 0); base = np.where(base > 15000, np.nan, base)   # metres over the sea; 20,000 means none
        pl = [plane('u', u), plane('v', v), plane('gust', g('GUST')), plane('temp', T), plane('dep', np.maximum(T - D, 0)), plane('rain', pr * (1 - ice)), plane('snow', pr * ice), plane('low', g('LCDC', 'low cloud layer') / 100), plane('base', base, gap=True), plane('vis', g('VIS')), plane('cape', g('CAPE'))]
        d, b = grid_file(pl); out.append((f'model-{tag}', 'bin', b, {'time': iso(t), 'run': f0['run'], 'source': 'NOAA GFS', **d}))
    lv = [(t, f) for t, f in air if any(k[0] == 'UGRD' for k in f)]; t, f = min(lv, key=lambda x: abs(x[0] - raw.now)); P = [p for p in (850, 700, 500, 250, 100) if ('UGRD', f'{p} mb') in f]; need(len(P) == 5, 'winds at height are missing')
    one = lambda a: a if a.shape[1] <= 360 else a[::a.shape[1] // 360, ::a.shape[1] // 360]; w = [plane(n + str(p), one(f[k, f'{p} mb']), 'air') for p in P for n, k in (('u', 'UGRD'), ('v', 'VGRD'))]
    d, b = grid_file(w); out.append(('winds', 'bin', b, {'time': iso(t), 'run': f0['run'], 'source': 'NOAA GFS', 'heights': [1457, 3012, 5574, 10363, 16180], **d}))   # the standard atmosphere's height of each pressure
    n = lambda k, l: half(full[0][1][k, l])[::2, ::2]; d, b = grid_file([plane('oro', n('HGT', H)), plane('zero', n('HGT', '0C isotherm'))]); out.append(('ground', 'bin', b, {'time': iso(full[0][0]), 'source': 'NOAA GFS', **d}))
    t, f = full[0]; sn = np.clip(half(f['SNOD', H]), 0, 11); ic = np.clip(half(f['ICEC', H]), 0, 1)   # what lies: snow on the ground (m) and ice on the water (0..1). Land ice (Greenland, Antarctica) has a depth of its own in the model and stays as it says
    need(.03 < (np.nan_to_num(sn) > .02).mean() < .6, 'snow nowhere or everywhere'); d, b = grid_file([plane('snowd', np.nan_to_num(sn)), plane('ice', np.nan_to_num(ic))]); out.append(('lies', 'bin', b, {'time': iso(t), 'source': 'NOAA GFS', **d})); return out


def part_spots(raw):   # hurricanes: what storms.py finds in the hour of model-a
    sfc = [(t, f) for t, f in raw.fields('sfc') if ('PRATE', 'surface') in f]; need(sfc, 'the model has no hour'); t, f = sfc[0]; g = lambda k, l: np.nan_to_num(half(f[k, l])); col = [x for q, x in raw.fields('air') if ('TMP', '400 mb') in x and q <= t]; need(col, 'the warmth at height is missing')
    TT = np.mean([half(col[-1]['TMP', f'{p} mb'])[::2, ::2] for p in (500, 400, 300)], 0); s = storms.cyclones(g('PRMSL', 'mean sea level') / 100, g('UGRD', '10 m above ground'), g('VGRD', '10 m above ground'), g('TMP', '2 m above ground') - 273.15, TT); need(len(s) < 9, f'{len(s)} hurricanes at once')
    return [('spots', 'json', json.dumps({'v': V, 'hurricanes': s}, separators=(',', ':')).encode(), {'time': iso(t), 'n': len(s), 'source': 'NOAA GFS'})]


def part_sea(raw):
    st = raw.fields('sea'); need(len(st) == 2, 'the sea has not two hours'); out = []
    for tag, (t, f) in zip('ab', st):
        hs, tp, di = (thin(f[k, 'surface']) for k in ('HTSGW', 'PERPW', 'DIRPW')); gone = ~(np.isfinite(hs) & np.isfinite(tp) & np.isfinite(di)); need(.25 < gone.mean() < .7, f'waves are missing in {gone.mean():.0%} of the grid'); need(3 < np.nanmax(hs) < 25, f'the highest waves are {np.nanmax(hs):.1f} m')
        for a in (hs, tp, di): a[gone] = np.nan
        d, b = grid_file([plane('hs', hs, gap=True), plane('tp', tp, gap=True), plane('dir', (di + 180) % 360, gap=True)]); out.append((f'sea-{tag}', 'bin', b, {'time': iso(t), 'source': 'NOAA GFS-Wave', **d}))
    return out


def thin(a): k = a.shape[1] // NI; return (a[::k, ::k] if k > 1 else a).astype(np.float32).copy()


def part_lightning(raw):
    import netCDF4
    cell, files, n = {}, raw.of('lightning'), 0
    for f in files:
        d = netCDF4.Dataset('glm', memory=raw.bytes(f)); la, lo, q = np.ma.filled(d['flash_lat'][:], np.nan), np.ma.filled(d['flash_lon'][:], np.nan), np.ma.filled(d['flash_quality_flag'][:], 1); d.close(); ok = np.isfinite(la) & np.isfinite(lo) & (q == 0); t = stamp(f['time'])
        for a, b in zip(la[ok], lo[ok]): k = (round(float(a) * 5), round(float(b) * 5)); c = cell.setdefault(k, {}); c[f['sat']] = c.get(f['sat'], 0) + 1; c['t'] = max(c.get('t', 0), t); n += 1
    need(n < 200000, 'more lightning than there is'); newest = max(stamp(f['time']) for f in files); need(raw.now - newest < 1800, 'the lightning is old'); span = (newest - min(stamp(f['time']) for f in files)) / 60 + 1 / 3; rows = []
    for (a, b), c in sorted(cell.items()):   # both satellites see the middle of America: take the one that saw more, not the sum
        s = max(v for k, v in c.items() if k != 't')
        if s >= 2: rows += [a * 20, b * 20, s, round((newest - c['t']) / 60, 1)]
    data = json.dumps({'v': V, 'to': iso(newest + 20), 'minutes': round(span, 1), 'step': .2, 'cols': 'lat x 100, lon x 100, flashes, minutes since the last one', 'cells': rows}, separators=(',', ':')).encode()
    return [('lightning', 'json', data, {'time': iso(newest + 20), 'n': len(rows) // 4, 'source': 'NOAA GOES-18 and GOES-19 GLM', 'note': {'flashes': n, 'files': len(files)}})]


def part_aurora(raw):
    j = json.loads(raw.bytes(raw.of('aurora')[0])); g = np.zeros((181, 360), np.float32)
    trip = j['coordinates'] if 'coordinates' in j else list(zip(*[iter(j['cells'])] * 3)); t = j.get('Forecast Time') or j.get('forecast_time'); need(t and len(trip) > 200, 'an aurora file without cells'); t = t if t.endswith('Z') else t + 'Z'; need(raw.small or abs(raw.now - stamp(t)) < 6 * 3600, 'the aurora forecast is for another time')
    for lo, la, p in trip: g[90 - int(la), int(lo) % 360] = p
    need(0 < g.max() <= 100, 'aurora chances that are no per cent'); d, b = grid_file([plane('aurora', g)]); return [('aurora', 'bin', b, {'time': t, 'source': 'NOAA SWPC OVATION (a model)', **d})]


PARTS = {'clouds': part_clouds, 'stations': part_stations, 'model': part_model, 'spots': part_spots, 'sea': part_sea, 'lightning': part_lightning, 'aurora': part_aurora}


# ---- the set ----------------------------------------------------------------------------------------------------------------------------------------------------------
def verify(folder, small=False):
    """Reads a finished set again, as a browser would. Returns its index or raises."""
    with open(os.path.join(folder, 'index.json'), 'rb') as f: b = f.read()
    ix = json.loads(b); need(ix.get('v') == V and len(b) < 40000, 'index.json'); total = len(b)
    for name, f in ix['files'].items():
        need(os.path.basename(f['path']) == f['path'], f'{name}: a path outside the folder')
        with open(os.path.join(folder, f['path']), 'rb') as h: d = h.read()
        need(len(d) == f['bytes'] and hashlib.sha256(d).hexdigest() == f['sha256'], f'{name}: not the file the index speaks of'); total += len(d)
        if 'planes' in f: need(all(np.isfinite(p).mean() > .2 for p in unpack(f, d).values()), f'{name}: an empty field')
        elif f['path'].endswith('.json'): json.loads(d)
        elif f['path'].endswith('.webp'):
            import io
            im = Image.open(io.BytesIO(d), formats=['WEBP']); need(list(im.size) == f['size'], f'{name}: a picture of another size'); im.load()
    need(total < LIMIT, f'the set has {total:,} bytes, more than {LIMIT:,}'); need({'model-a', 'model-b', 'winds', 'ground'} <= set(ix['files']) or 'stations' in ix['files'], 'neither model nor airports: that is no weather'); return ix


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--raw', required=True); ap.add_argument('--out', required=True); ap.add_argument('--prev'); ap.add_argument('--small', action='store_true'); ap.add_argument('--only')
    a = ap.parse_args(); raw = Raw(a.raw, a.small); os.makedirs(a.out, exist_ok=True); need(not os.path.exists(os.path.join(a.out, 'index.json')), '--out holds a set already'); old = None
    if a.prev and os.path.exists(os.path.join(a.prev, 'index.json')):
        try: old = verify(a.prev, a.small)
        except (Bad, OSError, ValueError, KeyError) as e: print('::warning::the last set cannot be used:', e)
    files, parts, keep = {}, {}, {}
    def put(name, ext, data, desc): h = hashlib.sha256(data).hexdigest(); p = f'{name}-{h[:12]}.{ext}'; open(os.path.join(a.out, p), 'wb').write(data); files[name] = {'path': p, 'bytes': len(data), 'sha256': h, **desc}
    for part, make in PARTS.items():
        if a.only and part not in a.only.split(','): continue
        t = time.time()
        try: got = make(raw); [put(*x) for x in got]; parts[part] = {'ok': True, 'time': got[-1][3]['time'], 'files': [x[0] for x in got]}; print(f'{part}: {sum(len(x[2]) for x in got):,} bytes, {time.time() - t:.1f} s', json.dumps(got[-1][3].get('note', {})))
        except Exception as e:
            why = f'{type(e).__name__}: {e}'[:200]; print(f'::warning::{part}: {why}'); was = old and old['parts'].get(part)
            if was and raw.now - stamp(was['time']) < KEEP[part] * 3600:
                for n in was['files']:
                    with open(os.path.join(a.prev, old['files'][n]['path']), 'rb') as h: d = h.read()
                    put(n, old['files'][n]['path'].rsplit('.', 1)[1], d, {k: v for k, v in old['files'][n].items() if k not in ('path', 'bytes', 'sha256')})
                parts[part] = {**was, 'ok': False, 'why': why + ' (the last good files stay)'}
            else: parts[part] = {'ok': False, 'why': why, 'time': None, 'files': []}
    if old:   # for a page that has read the index before this one
        for f in old['files'].values():
            p = os.path.join(a.out, f['path'])
            if not os.path.exists(p):
                with open(os.path.join(a.prev, f['path']), 'rb') as h: d = h.read()
                open(p, 'wb').write(d)
    index = {'v': V, 'made': iso(raw.now), 'every': 30, 'credit': 'Weather: NOAA (GMGSI satellite mosaic, GFS and GFS-Wave models, GLM lightning, Aviation Weather Center reports, SWPC aurora), processed by Parallax Atlas', 'parts': parts, 'files': files}; tmp = os.path.join(a.out, 'index.json')
    with open(tmp, 'w') as f: json.dump(index, f, separators=(',', ':'))
    try: verify(a.out, a.small)
    except Exception as e: os.remove(tmp); sys.exit(f'::error::the set is broken and is not published: {e}')
    print(f'ready: {len(files)} files, {sum(f["bytes"] for f in files.values()):,} bytes; ' + ', '.join(f'{k} {"ok" if p["ok"] else "KEPT" if p["files"] else "MISSING"}' for k, p in parts.items()))


if __name__ == '__main__':
    try: main()
    except Bad as e: sys.exit(f'::error::{e}')
