"""grib2.py (N7): reads the GRIB2 messages of NOAA's GFS and GFS-Wave with numpy alone (Pillow for the waves, which are packed as JPEG 2000).

  for m in messages(open('x.grib2', 'rb').read()): m['name'], m['level'], m['values'] (rows from north to south, columns from 0 to 360 east, float32, NaN = no value)
  ranges(idx_text, wanted) -> the byte ranges of the wanted messages of a file, from the .idx file NOAA puts beside it

Only what these two files use: regular latitude/longitude grids (template 3.0), forecast products (4.0, 4.8), simple packing (5.0), complex packing with and without
spatial differencing (5.2, 5.3), JPEG 2000 (5.40), bitmaps. Anything else raises. Written after WMO-No. 306 Volume I.2 (GRIB edition 2); every value was compared with
ECMWF's ecCodes (tests/weather/test_grib2.py keeps the check sums of that comparison).
"""
import io, re, struct
import numpy as np

# (discipline, category, number) -> NCEP's short name, as in the .idx files
NAMES = {(0, 0, 0): 'TMP', (0, 0, 6): 'DPT', (0, 1, 7): 'PRATE', (0, 1, 11): 'SNOD', (0, 1, 39): 'CPOFP', (0, 2, 2): 'UGRD', (0, 2, 3): 'VGRD', (0, 2, 22): 'GUST', (0, 3, 1): 'PRMSL', (0, 3, 5): 'HGT',
         (0, 6, 1): 'TCDC', (0, 6, 3): 'LCDC', (0, 6, 4): 'MCDC', (0, 6, 5): 'HCDC', (0, 7, 6): 'CAPE', (0, 7, 7): 'CIN', (0, 19, 0): 'VIS', (2, 0, 0): 'LAND', (10, 2, 0): 'ICEC',
         (10, 0, 3): 'HTSGW', (10, 0, 10): 'DIRPW', (10, 0, 11): 'PERPW', (0, 2, 0): 'WDIR', (0, 2, 1): 'WIND', (10, 0, 4): 'WVDIR', (0, 16, 196): 'REFC', (0, 1, 195): 'CSNOW', (0, 1, 192): 'CRAIN'}
SURF = {1: 'surface', 101: 'mean sea level', 215: 'cloud ceiling', 4: '0C isotherm', 10: 'entire atmosphere', 200: 'entire atmosphere', 214: 'low cloud layer', 224: 'middle cloud layer', 234: 'high cloud layer'}
MAX_POINTS = 1440 * 721 * 4


def _i(b, o, n):   # GRIB's signed integers: the first bit is the sign
    v = int.from_bytes(b[o:o + n], 'big'); s = 1 << (8 * n - 1); return -(v & (s - 1)) if v & s else v


def _u(b, o, n): return int.from_bytes(b[o:o + n], 'big')


def _bits(buf, off, width):
    """The unsigned integers of `width` bits (0..32, one or many) that start at bit `off` of buf (which ends in 8 spare bytes)."""
    off = np.asarray(off, np.int64); k = off >> 3; w = np.zeros(k.shape, np.uint64)
    for i in range(8): w = (w << np.uint64(8)) | buf[k + i].astype(np.uint64)
    width = np.broadcast_to(np.asarray(width, np.int64), k.shape); w = w << (off & 7).astype(np.uint64)
    return np.where(width > 0, w >> np.minimum(64 - width, 63).astype(np.uint64), 0).astype(np.int64)


def _complex(s5, s7, n, diff):
    miss, ng = s5[22], _u(s5, 31, 4); nbits = s5[19]; wref, wbits, lref, linc, llast, lbits = s5[35], s5[36], _u(s5, 37, 4), s5[41], _u(s5, 42, 4), s5[46]
    order, extra = (s5[47], s5[48]) if diff else (0, 0); buf = np.concatenate([np.frombuffer(s7, np.uint8), np.zeros(16, np.uint8)]); p = 5
    if miss not in (0, 1) or order > 2 or not 0 < ng <= max(n, 1): raise ValueError('GRIB2: a packing this reader does not know')
    first = []
    if order:
        for _ in range(order): first.append(_u(s7, p, extra)); p += extra
        low = _i(s7, p, extra); p += extra
    bit = p * 8; take = lambda w: (_bits(buf, bit + np.arange(ng, dtype=np.int64) * w, w), bit + (ng * w + 7) // 8 * 8)
    ref, bit = take(nbits); wid, bit = take(wbits); ln, bit = take(lbits)
    wid = wid + wref; ln = ln * linc + lref; ln[-1] = llast
    if int(ln.sum()) != n or int(wid.max(initial=0)) > 32: raise ValueError('GRIB2: the groups do not add up')
    size = wid * ln; start = bit + np.concatenate([[0], np.cumsum(size)[:-1]]); g = np.repeat(np.arange(ng), ln); inside = np.arange(n) - np.repeat(np.concatenate([[0], np.cumsum(ln)[:-1]]), ln)
    if (bit + int(size.sum()) + 7) // 8 > len(s7): raise ValueError('GRIB2: the data section is cut short')
    raw = _bits(buf, start[g] + inside * wid[g], wid[g]); x = raw + ref[g]; gone = np.zeros(n, bool)
    if miss: gone = np.where(wid[g] == 0, ref[g] == (1 << nbits) - 1, raw == (np.int64(1) << wid[g]) - 1)
    d = x[~gone]
    if order == 1: d = d + low; d[0] = first[0]; d = np.cumsum(d)
    elif order == 2:
        d = d + low; d[0] = 0; d[1] = first[1] - first[0]; d = first[0] + np.concatenate([[0], np.cumsum(np.cumsum(np.concatenate([[0], d[1:]]))[1:])])
    out = np.full(n, np.nan); out[~gone] = d; return out


def _values(s3n, s5, s6, s7):
    n, t = _u(s5, 5, 4), _u(s5, 9, 2); R = struct.unpack('>f', s5[11:15])[0]; E, D, nb = _i(s5, 15, 2), _i(s5, 17, 2), s5[19]
    if n > MAX_POINTS or s3n > MAX_POINTS: raise ValueError('GRIB2: a grid larger than any NOAA offers')
    if nb == 0 and t in (0, 40): x = np.zeros(n)
    elif t == 0: x = _bits(np.concatenate([np.frombuffer(s7, np.uint8), np.zeros(16, np.uint8)]), 40 + np.arange(n, dtype=np.int64) * nb, nb)
    elif t in (2, 3): x = _complex(s5, s7, n, t == 3)
    elif t == 40:
        from PIL import Image
        im = Image.open(io.BytesIO(s7[5:]), formats=['JPEG2000'])
        if im.size[0] * im.size[1] != n: raise ValueError('GRIB2: the JPEG 2000 picture has another size')
        if im.mode not in ('L', 'I;16') or nb > (8 if im.mode == 'L' else 16): raise ValueError('GRIB2: a JPEG 2000 picture this reader does not know')
        x = (np.asarray(im).astype(np.int64) >> ((8 if im.mode == 'L' else 16) - nb)).ravel()   # Pillow fills 8 or 16 bits from the top
    else: raise ValueError(f'GRIB2: packing 5.{t} is not read here')
    v = (R + np.asarray(x, np.float64) * 2.0 ** E) / 10.0 ** D
    if s6[5] == 255: out = v
    elif s6[5] == 0: b = np.unpackbits(np.frombuffer(s6[6:], np.uint8))[:s3n].astype(bool); out = np.full(s3n, np.nan); out[b] = v
    else: raise ValueError('GRIB2: a bitmap this reader does not know')
    if out.size != s3n: raise ValueError('GRIB2: the number of values does not fit the grid')
    return out.astype(np.float32)


def messages(b):
    p = 0
    while p + 16 <= len(b):
        if b[p:p + 4] != b'GRIB' or b[p + 7] != 2: raise ValueError('GRIB2: no message where one should start')
        end = p + _u(b, p + 8, 8); disc = b[p + 6]; q = p + 16; s = {}
        if end > len(b) or b[end - 4:end] != b'7777': raise ValueError('GRIB2: a message is cut short')
        while q < end - 4:
            ln, num = _u(b, q, 4), b[q + 4]
            if ln < 5 or q + ln > end: raise ValueError('GRIB2: a broken section')
            s[num] = b[q:q + ln]; q += ln
            if num == 7: yield _message(disc, s)
        p = end


def _message(disc, s):
    a, g, f = s[1], s[3], s[4]; ref = '%04d-%02d-%02dT%02d:%02d:%02dZ' % (_u(a, 12, 2), a[14], a[15], a[16], a[17], a[18])
    if _u(g, 12, 2) != 0 or g[71] != 0: raise ValueError('GRIB2: not a latitude/longitude grid that runs from the north to the south')
    ni, nj, la1, lo1, la2, dx = _u(g, 30, 4), _u(g, 34, 4), _i(g, 46, 4) / 1e6, _i(g, 50, 4) / 1e6, _i(g, 55, 4) / 1e6, _u(g, 63, 4) / 1e6
    if ni * nj != _u(g, 6, 4): raise ValueError('GRIB2: rows and columns do not fit the grid')
    key = (disc, f[9], f[10]); st, sc, sv = f[22], f[23], _u(f, 24, 4); val = sv / 10 ** (sc & 127) if sc < 128 else sv * 10 ** (sc & 127); unit = {0: 1 / 60, 1: 1, 11: 6, 12: 12}.get(f[17])
    lev = f'{val / 100:g} mb' if st == 100 else f'{val:g} m above ground' if st == 103 else SURF.get(st, f'{st}:{val:g}')
    return {'name': NAMES.get(key, '%d.%d.%d' % key), 'level': lev, 'ref': ref, 'hour': None if unit is None else _u(f, 18, 4) * unit, 'instant': _u(f, 7, 2) == 0, 'ni': ni, 'nj': nj, 'lat0': la1, 'lon0': lo1, 'lat1': la2, 'step': dx,
            'values': _values(ni * nj, s[5], s[6], s[7]).reshape(nj, ni)}


def ranges(idx, wanted):
    """wanted: {(name, level)}. -> {(name, level): (first byte, last byte or None)}; averages and sums over hours are left out."""
    rows = [r.split(':') for r in idx.strip().split('\n')]; out = {}
    for i, r in enumerate(rows):
        if len(r) < 6: raise ValueError('an .idx line that cannot be read: ' + ':'.join(r)[:80])
        k = (r[3], r[4])
        if k in wanted and k not in out and re.fullmatch(r'anl|\d+ hour fcst', r[5]):
            nxt = next((int(x[1]) for x in rows[i + 1:] if int(x[1]) > int(r[1])), None); out[k] = (int(r[1]), None if nxt is None else nxt - 1)
    return out
