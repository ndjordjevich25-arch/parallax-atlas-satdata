"""metar.py (N7): one airport report (METAR or SPECI, the raw text) -> numbers.

  parse('KGYY 261845Z 28013G19KT 6SM -SHSN BKN012 OVC025 M02/M04 A3001 RMK AO2 T10171044') -> { id, day, hour, minute, wind_dir, wind, gust, ... } or None

Read from the report (DATA): wind and gust (m/s), direction it comes from (degrees, None = variable or calm), visibility (m; `vis_more`: "or more"), layers of cloud (eighths, base in
m above the airport), temperature and dew point (C), the weather groups. Made from them (CLOSE): rain and snow in mm of water an hour, from the words light, moderate, heavy
(classes of the WMO's guide No. 8: rain 2.5 and 10 mm/h, snow 1 and 5 mm/h) and, where the report gives it, the sum of the last hour.
US reports speak of knots, statute miles and feet, the others of knots or m/s, metres and feet; both are read. The part after TEMPO, BECMG, NOSIG is a forecast and is left out.
"""
import csv, gzip, io, re
from datetime import datetime, timezone

KT, SM, FT = 0.514444, 1609.344, 0.3048
WIND = re.compile(r'^(\d{3}|VRB|///)(P?\d{2,3}|//)(?:G(P?\d{2,3}))?(KT|KTS|MPS|KMH)$')
WX = re.compile(r'^(\+|-|VC|RE)?((?:MI|PR|BC|DR|BL|SH|TS|FZ)*)((?:DZ|RA|SN|SG|IC|PL|GR|GS|UP|BR|FG|FU|VA|DU|SA|HZ|PY|PO|SQ|FC|SS|DS)*)$')
SKY = re.compile(r'^(FEW|SCT|BKN|OVC)(\d{3}|///)(CB|TCU|///)?$')
EIGHTHS = {'FEW': 1.5, 'SCT': 3.5, 'BKN': 6, 'OVC': 8}   # the middle of 1-2, 3-4, 5-7
STOP = {'TEMPO', 'BECMG', 'NOSIG', 'INTER', 'FM', 'TL'}
# mm of water an hour for light, moderate, heavy; a shower or a thunderstorm gives more than steady rain of the same word (CLOSE)
RAIN = {'DZ': (0.1, 0.3, 0.8), 'RA': (1.0, 4.5, 14), 'SHRA': (1.6, 6, 18), 'TSRA': (2.2, 9, 30), 'UP': (0.4, 1.5, 4), 'PL': (0.6, 2, 6), 'GR': (3, 9, 25), 'GS': (1, 3, 8)}
SNOW = {'SN': (0.5, 2, 6), 'SHSN': (0.6, 2.5, 7), 'SG': (0.1, 0.4, 1), 'IC': (0.05, 0.1, 0.2)}
LIMIT = {'rain': ((0.1, 2.5), (2.5, 10), (10, 60)), 'snow': ((0.05, 1), (1, 5), (5, 20))}


def _num(s): return float(s.lstrip('P')) if s and s[-1] != '/' else None


def _sm(a, b=None):   # "3", "1/2", "M1/4", "1" + "1/2"
    def one(x):
        x = x.lstrip('MP')
        if '/' in x: n, d = x.split('/'); return int(n) / int(d) if int(d) else 0.0
        return float(x)
    return (one(a) + (one(b) if b else 0)) * SM


def parse(raw):
    tok = raw.replace('=', ' ').replace('$', ' ').upper().split(); r = {}
    while tok and tok[0] in ('METAR', 'SPECI', 'COR', 'TAF'): tok.pop(0)
    if len(tok) < 3 or not re.match(r'^[A-Z][A-Z0-9]{3}$', tok[0]): return None
    m = re.match(r'^(\d\d)(\d\d)(\d\d)Z$', tok[1])
    if not m or 'NIL' in tok[2:4]: return None
    r = {'id': tok[0], 'day': int(m[1]), 'hour': int(m[2]), 'minute': int(m[3]), 'auto': False, 'wind_dir': None, 'wind': None, 'gust': None, 'vis': None, 'vis_more': False, 'layers': [], 'clear': None,
         'cb': False, 'temp': None, 'dew': None, 'wx': [], 'rain': 0.0, 'snow': 0.0, 'thunder': 0.0, 'fog': False, 'hour_mm': None}
    body, rem, i = tok[2:], [], 0
    if 'RMK' in body: k = body.index('RMK'); body, rem = body[:k], body[k + 1:]
    for k, t in enumerate(body):
        if t in STOP or re.match(r'^FM\d{4}', t): body = body[:k]; break
    while i < len(body):
        t = body[i]; i += 1
        if t in ('AUTO', 'COR') or t.startswith('CC') and len(t) == 3: r['auto'] |= t == 'AUTO'; continue
        m = WIND.match(t)
        if m and r['wind'] is None:
            f = {'KT': KT, 'KTS': KT, 'MPS': 1.0, 'KMH': 1 / 3.6}[m[4]]; w, g = _num(m[2]), _num(m[3]); r['wind'] = None if w is None else w * f; r['gust'] = None if g is None else g * f
            r['wind_dir'] = int(m[1]) % 360 if m[1].isdigit() and w and int(m[1]) <= 360 else None; continue
        if t == 'CAVOK': r['vis'], r['vis_more'], r['clear'] = 10000.0, True, 1500.0; continue   # nothing under 1,500 m; says nothing about higher clouds
        if r['vis'] is None:
            m = re.match(r'^([MP]?\d{1,3}(?:/\d{1,2})?)SM$', t)
            if m: r['vis'] = _sm(m[1]); r['vis_more'] = t[0] == 'P' or r['vis'] >= 9.9 * SM; continue
            if re.match(r'^\d$', t) and i < len(body) and re.match(r'^\d/\d{1,2}SM$', body[i]): r['vis'] = _sm(t, body[i][:-2]); i += 1; continue
            m = re.match(r'^(\d{4})(NDV)?$', t)
            if m: v = int(m[1]); r['vis'], r['vis_more'] = (10000.0, True) if v == 9999 else (max(v, 25) * 1.0, False); continue
            m = re.match(r'^(\d{1,2})KM$', t)
            if m: r['vis'], r['vis_more'] = int(m[1]) * 1000.0, int(m[1]) >= 10; continue
        m = SKY.match(t)
        if m: r['layers'].append((EIGHTHS[m[1]], None if m[2][0] == '/' else int(m[2]) * 100 * FT)); r['cb'] |= m[3] == 'CB'; continue
        m = re.match(r'^VV(\d{3}|///)$', t)
        if m: r['layers'].append((8, None if m[1][0] == '/' else int(m[1]) * 100 * FT)); continue
        if t in ('SKC', 'CLR', 'NSC', 'NCD'): r['clear'] = {'SKC': 20000.0, 'NSC': 1500.0}.get(t, 3650.0); continue   # CLR, NCD: a machine that looks up to 12,000 feet
        m = re.match(r'^(M?\d{2})/(M?\d{2}|//|XX)?$', t)
        if m and r['temp'] is None: n = lambda s: None if not s or not s[-1].isdigit() else -float(s[1:]) if s[0] == 'M' else float(s); r['temp'], r['dew'] = n(m[1]), n(m[2]); continue
        m = WX.match(t)
        if m and (m[2] or m[3]) and m[1] != 'RE': _weather(r, m[1], m[2], m[3], t)
    for t in rem:
        m = re.match(r'^T([01])(\d{3})([01])(\d{3})$', t)
        if m: s = lambda a, b: (-1 if a == '1' else 1) * int(b) / 10; a, b = s(m[1], m[2]), s(m[3], m[4]); r['temp'], r['dew'] = (a, b) if r['temp'] is None or abs(a - r['temp']) <= 1 else (r['temp'], r['dew'])
        m = re.match(r'^P(\d{4})$', t)
        if m: r['hour_mm'] = int(m[1]) * 0.254
    _amount(r); return r


def _weather(r, sign, desc, what, t):
    near = sign == 'VC'; k = {'-': 0, '+': 2}.get(sign, 1); parts = re.findall('..', what); d = re.findall('..', desc); r['wx'].append(t)
    if 'TS' in d: r['thunder'] = max(r['thunder'], 0.5 if near else 1.0)
    if near or 'BL' in d or 'DR' in d: return
    if 'FG' in parts and not {'MI', 'BC', 'PR'} & set(d): r['fog'] = True
    pre = 'TS' if 'TS' in d else 'SH' if 'SH' in d else ''; fall = [p for p in parts if p in RAIN or p in SNOW]
    for p in fall:   # RASN: each its half
        s = p in SNOW; tab = SNOW if s else RAIN; v = tab.get(('SH' if s and pre else pre) + p, tab.get(p))[k] / len(fall); key = 'snow' if s else 'rain'; r[key] = max(r[key], v); r['_' + key] = k


def _amount(r):   # the sum of the last hour, where a report gives one, moves the rate inside the class its word stands for
    p, kr, ks = r['hour_mm'], r.pop('_rain', None), r.pop('_snow', None)
    if not p or p > 80: return
    if kr is not None and ks is None: lo, hi = LIMIT['rain'][kr]; r['rain'] = min(hi, max(lo, p))
    if ks is not None and kr is None: lo, hi = LIMIT['snow'][ks]; r['snow'] = min(hi, max(lo, p))


def summary(r):
    """The layers as the atlas wants them: cover 0..1 as far up as the report can see (`upto`, m above the airport), the lowest base of a layer of half the sky or more, or else the lowest."""
    if not r['layers']: return {'cover': 0.0 if r['clear'] is not None else None, 'base': None, 'upto': r['clear']}
    base = [b for n, b in r['layers'] if b is not None and n >= 5] or [b for n, b in r['layers'] if b is not None]
    return {'cover': max(n for n, _ in r['layers']) / 8, 'base': min(base) if base else None, 'upto': 20000.0 if max(n for n, _ in r['layers']) >= 8 else 3650.0 if r['auto'] else 7500.0}


def when(r, now):
    """The time of a report as seconds since 1970, from its day, hour and minute: the last such moment that is not over an hour after now."""
    for k in (1, 0, -1):   # next month (at its very start), this one, the one before
        y, m = now.year + (now.month - 1 + k) // 12, (now.month - 1 + k) % 12 + 1
        try: t = datetime(y, m, r['day'], r['hour'] % 24, r['minute'], tzinfo=timezone.utc)
        except ValueError: continue
        if (t - now).total_seconds() < 3600: return t.timestamp()
    return None


def cache_rows(data):
    """aviationweather.gov's metars.cache.csv(.gz) -> dicts with raw_text, station_id, latitude, longitude, elevation_m, ... Lines before the one that starts with raw_text are notes."""
    if data[:2] == b'\x1f\x8b': data = gzip.decompress(data)
    text = data.decode('utf-8', 'replace'); k = text.find('raw_text,')
    if k < 0 or k > 4000: raise ValueError('the station file has no line that names its columns')
    return list(csv.DictReader(io.StringIO(text[k:])))
