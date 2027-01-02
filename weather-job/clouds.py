"""clouds.py (N7): the satellites' picture and the model's ground -> how much cloud, how thick, how high. Pure numpy; build.py calls it.

What is measured and what is guessed:
  cover  CLOSE. How much colder the picture is than the ground (d), how much brighter than the cloudless ground (b, by day), and the model's low cloud; joined by a rule fitted to half of 3,000 airports
         that reported their sky on 26 Dec 2026, 18 UTC, and tested on the other half and on the picture of 19 UTC (tests/weather/REPORT.md has the errors). Beyond 60 to 68 degrees the model takes over: the satellites
         stand over the equator and see those places edge-on.
  top    CLOSE. The height at which the model's air is as cold as the picture; low clouds: 7.1 degrees a kilometre over the ground's temperature (the usual rule for sea fog and stratocumulus).
  thick  a guess (0 thin veil .. 1 nothing shines through): brightness by day, coldness by night.
"""
import io
import numpy as np
from PIL import Image

NY, NX = 3000, 4999
_Y0, _Y1 = (np.log(np.tan(np.pi / 4 + np.radians(v) / 2)) for v in (72.71541, -72.73677))
LAT_ROWS = np.degrees(2 * np.arctan(np.exp(_Y0 + (_Y1 - _Y0) * np.arange(NY) / (NY - 1))) - np.pi / 2)   # the rows of a GMGSI file
LON0, DLON = -179.92838, 0.0720144   # its columns 1..4998; column 0 is 179.9996 east again


def mosaic(b):
    """A GMGSI NetCDF file -> counts (float32), latitudes of the rows, longitudes of the columns."""
    import netCDF4
    d = netCDF4.Dataset('gmgsi', memory=b); d.set_auto_mask(False); v, lat, lon, q = d['data'][0], d['lat'][:, 0], d['lon'][0], d['dqf'][0]; d.close()
    if v.shape[0] < 100 or abs(lat[0] - 72.7) > 1.5 or lat[-1] > -71: raise ValueError('a GMGSI file with another map')
    v = v.astype(np.float32); v[(v < 0) | (v > 255)] = np.nan
    v[(q != 0) & (v >= 254)] = np.nan   # the hole over the pole, and what the file itself calls missing
    k = 1 if lon[0] > 179 and lon[1] < -179 else 0; return v[:, k:], lat.astype(np.float64), lon[k:].astype(np.float64)


def sun(lat, lon, t):
    """The sine of the Sun's height, rows x columns, at t (seconds since 1970). Good to a few tenths of a degree (Spencer's series, 1971)."""
    d = t / 86400; day = (d - 10957) % 365.2425; h = (d % 1) * 24; g = 2 * np.pi * day / 365.2425
    dec = .006918 - .399912 * np.cos(g) + .070257 * np.sin(g) - .006758 * np.cos(2 * g) + .000907 * np.sin(2 * g); eq = 229.18 * (.000075 + .001868 * np.cos(g) - .032077 * np.sin(g) - .014615 * np.cos(2 * g) - .040849 * np.sin(2 * g))
    H = np.radians((h * 60 + eq) / 4 + np.asarray(lon) - 180); L = np.radians(np.asarray(lat)); return ((np.sin(L) * np.sin(dec))[:, None] + (np.cos(L) * np.cos(dec))[:, None] * np.cos(H)[None]).astype(np.float32)


def shrink(a, k): h, w = a.shape[0] // k * k, a.shape[1] // k * k; return a[:h, :w].reshape(h // k, k, w // k, k).mean((1, 3))


def to_map(a, lat, nx, ny):
    """Mercator rows -> an equirectangular map, north up, -180..180, pixel centres. Rows are averaged over the height of a pixel, columns interpolated. NaN outside."""
    n = len(lat); la = 90 - (np.arange(ny + 1)) * 180 / ny; edge = np.interp(-la, -lat, np.arange(n) + 0.5, left=-1, right=-1)   # where the pixel's upper and lower edge lie, in rows
    good = np.nan_to_num(a, nan=0).astype(np.float32); w = np.isfinite(a).astype(np.float32); out = np.full((ny, a.shape[1]), np.nan, np.float32)
    cs = np.concatenate([np.zeros((1, a.shape[1]), np.float64), np.cumsum(good, 0, dtype=np.float64)]); cw = np.concatenate([np.zeros((1, a.shape[1]), np.float32), np.cumsum(w, 0, dtype=np.float32)])
    at = lambda c, y: c[int(y)] + (c[min(int(y) + 1, n)] - c[int(y)]) * (y - int(y))
    for j in range(ny):
        y0, y1 = edge[j], edge[j + 1]
        if y0 < 0 or y1 < 0: continue
        if y1 - y0 < 1: m = (y0 + y1) / 2; y0, y1 = max(0, m - 0.5), min(n, m + 0.5)
        s, q = at(cs, y1) - at(cs, y0), at(cw, y1) - at(cw, y0); out[j] = np.where(q > 0.3 * (y1 - y0), s / np.maximum(q, 1e-6), np.nan)
    m = a.shape[1]; x = (-180 + (np.arange(nx) + 0.5) * 360 / nx - LON0) / (360 / 4999) if m > 4000 else (np.arange(nx) + 0.5) * m / nx - 0.5
    if m < 4999 <= m + 1: out = np.concatenate([out, out[:, :1]], 1) if m == 4998 else out
    m = out.shape[1]; i = np.floor(x).astype(int); f = (x - i).astype(np.float32); p, q = out[:, i % m], out[:, (i + 1) % m]
    return np.where(np.isfinite(p) & np.isfinite(q), p * (1 - f) + q * f, np.where(np.isfinite(p), p, q))


def up(g, nx, ny):
    """A model grid (rows from 90 to -90, columns from 0 to 360 east) -> the map, bilinear."""
    h, w = g.shape; y = (np.arange(ny) + 0.5) * (h - 1) / ny; j = np.minimum(y.astype(int), h - 2); fy = (y - j).astype(np.float32)[:, None]
    x = ((-180 + (np.arange(nx) + 0.5) * 360 / nx) % 360) * w / 360; i = x.astype(int); fx = (x - i).astype(np.float32); g = g.astype(np.float32)
    a = g[:, i % w] * (1 - fx) + g[:, (i + 1) % w] * fx; return a[j] * (1 - fy) + a[j + 1] * fy


def step(a, b, v): t = np.clip((v - a) / (b - a), 0, 1); return t * t * (3 - 2 * t)


def kelvin(count): return np.where(count > 176, 418 - count, 330 - count / 2)


def _logistic(z): return 1 / (1 + np.exp(-z))


def cover_of(d, b, low, day, snow):
    """d: K colder than the ground, b: brighter than the ground, low: the model's low cloud 0..1, day 0..1: how far the visible picture can be trusted, snow 0..1: white ground."""
    d = np.clip(d, -5, 40); seen = _logistic(-2.88 + 0.029 * d + 7.0 * b + 2.82 * low); white = _logistic(-3.68 + 0.085 * d + 3.56 * low); night = _logistic(-1.39 + 0.043 * d + 2.16 * low)
    dayp = seen + (white - seen) * snow; p = step(0.12, 0.88, night + (dayp - night) * day)
    return np.maximum(p, 0.95 * step(14, 34, d))   # so cold, there is something up there, whatever the airport below can see of it


def make(lw, vis, t, m, ground, nx=4096, ny=2048):
    """lw, vis: counts as maps (to_map; vis may be None). t: seconds. m: the model at that hour, dict of maps from field(): skin, air2, low, mid, high, snow, ice, T [..], Z [..], oro.
    -> cover, thick (0..1), top (metres over the sea), and the share that came from the satellites."""
    lat = 90 - (np.arange(ny) + 0.5) * 180 / ny; lon = -180 + (np.arange(nx) + 0.5) * 360 / nx; mu = sun(lat, lon, t); bt = kelvin(lw)
    ref = np.minimum(m['skin'], m['air2'] + 1); d = np.nan_to_num(ref - bt, nan=0)
    white = np.maximum(step(0.005, 0.03, np.nan_to_num(m['snow'])), step(0.05, 0.3, np.nan_to_num(m['ice'])))
    if vis is None: day = np.zeros_like(mu); b = np.zeros_like(mu)
    else: sea = 0.27; g = np.where(ground > 0, ground, sea); v = vis / 255 / np.sqrt(np.maximum(mu, 0.05)); b = np.nan_to_num(np.clip(v - g, -0.3, 0.7), nan=0); day = step(0.12, 0.26, mu) * np.isfinite(vis)
    sat = np.isfinite(lw) * (1 - step(60, 68, np.abs(lat)))[:, None].astype(np.float32)
    seen = cover_of(d, b, m['low'], day, white); guess = 1 - (1 - m['low']) * (1 - 0.8 * m['mid']) * (1 - 0.4 * m['high']); cover = guess + (seen - guess) * sat
    # the height: where the model's column is as cold as the picture
    gz = np.maximum(m['oro'], 0); T0, Z0 = m['air2'], gz; low_top = gz + 300 + np.clip(d, 0, 40) / 7.1 * 1000; hi = np.full(d.shape, np.nan, np.float32); btc = np.nan_to_num(bt, nan=300)
    for T1, Z1 in zip(m['T'], m['Z']):
        hit = np.isnan(hi) & (btc <= T0) & (btc > T1) & (Z1 > Z0 + 50); f = np.clip((T0 - btc) / np.maximum(T0 - T1, 0.1), 0, 1); hi = np.where(hit, Z0 + (Z1 - Z0) * f, hi)
        above = Z1 > Z0; T0 = np.where(above, T1, T0); Z0 = np.where(above, Z1, Z0)
    cold = np.min(m['T'], 0); tz = np.take_along_axis(np.stack(m['Z']), np.argmin(np.stack(m['T']), 0)[None], 0)[0]; hi = np.where(btc <= cold, tz, hi); hi = np.where(np.isnan(hi), low_top, hi)
    k = step(12, 24, d); top = low_top + (hi - low_top) * k; share = m['high'] * 0.4 + m['mid'] * 0.8 + m['low'] + 1e-3; mt = (m['high'] * 0.4 * 9500 + m['mid'] * 0.8 * 5000 + (m['low'] + 1e-3) * (1800 + gz)) / share; top = mt + (top - mt) * sat
    ir = step(8, 50, d); th = day * (1 - white) * np.maximum(step(0.10, 0.55, b), 0.6 * ir) + (1 - day * (1 - white)) * np.maximum(ir, 0.5 * m['low']); mth = np.maximum(0.5 * m['low'], 0.45 * m['mid']); thick = mth + (th - mth) * sat
    return cover.astype(np.float32), thick.astype(np.float32) * step(0, 0.25, cover), np.clip(top, 0, 18500).astype(np.float32), sat


def picture(cover, thick, top, quality=70):
    """One grey WebP that a graphics card can read without any tool: rows 0..H cover at full size, below it thick (left half) and top (right half) at half size, both 1/2 as wide. Grey = value * 255; top / 18,500 m."""
    h, w = cover.shape; b = np.zeros((h * 3 // 2, w), np.float32); b[:h] = cover; b[h:, :w // 2] = shrink(thick, 2); b[h:, w // 2:] = shrink(top, 2) / 18500
    f = io.BytesIO(); Image.fromarray(np.rint(np.clip(b, 0, 1) * 255).astype(np.uint8), 'L').save(f, 'WEBP', quality=quality, method=5); return f.getvalue()
