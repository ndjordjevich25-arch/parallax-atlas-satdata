"""storms.py (N7): hurricanes in the model's fields, by what makes one: a deep low over warm sea air, wind turning round it, and a warm middle at 5 to 9 km of height with no cold side.
   cyclones(P, u, v, T2, TT) -> [{lat, lon, hpa, wind, core}]   P: hPa, u and v: m/s at 10 m, T2: deg C, all on 0.5 deg (361 x 720, from 90 N, 0 E); TT: the mean of 500, 400 and 300 hPa in K on 1 deg (181 x 360)
The limits are CLOSE: set on ten named storms of four days (Helene, John, Isaac, 26 Sep 2024; Taliah, Zelia, 14 Feb 2025; Ragasa, Neoguri, Gabrielle, 22 Sep 2025; Melissa, Montha, 28 Oct 2025), found, with no other
low taken for one on those days, nor on 26 and 30 Dec 2026, when there was none in the model. Two weak ones were missed (Sonia, 28 Oct 2025; a young one near Guam, 26 Sep 2024). The names are from memory. The model is too coarse for the eye: its wind is well under the true one."""
import numpy as np


def cyclones(P, u, v, T2, TT):
    lat = 90 - np.arange(361) * .5; wind = np.hypot(u, v); low = P < 1006
    for a in (-1, 0, 1):
        for b in (-1, 0, 1): low &= P <= np.roll(np.roll(P, a, 0), b, 1)
    low &= ((np.abs(lat) >= 4) & (np.abs(lat) <= 42))[:, None]; out = []
    for j, i in zip(*np.nonzero(low)):
        jj, ii = np.arange(j - 14, j + 15), np.arange(i - 22, i + 23); dy = (lat[jj] - lat[j])[:, None]; dx = ((ii - i) * .5 * np.cos(np.radians(lat[j])))[None, :]; R = np.hypot(dy, dx); g = lambda F: F[jj][:, ii % 720]; p = g(P)
        if P[j, i] > p[R < 3].min(): continue   # a deeper one is near
        depth = p[(R > 4.5) & (R < 6)].mean() - P[j, i]; w = g(wind)[R < 2.5].max(); spin = np.sign(lat[j]) * ((dx * g(v) - dy * g(u)) / np.maximum(R, .1))[(R > .7) & (R < 2.5)].mean(); warm = g(T2)[R < 2].mean()
        if depth < 5 or w < 17 or spin < 6 or warm < 20: continue
        a, b = np.arange(j // 2 - 8, j // 2 + 9), np.arange(i // 2 - 10, i // 2 + 11); dY = np.broadcast_to((90 - a - lat[j])[:, None], (17, 21)); Q = np.hypot(dY, ((b - i / 2) * np.cos(np.radians(lat[j])))[None, :]); X = TT[a][:, b % 360]; side = (Q > 3) & (Q < 7)
        core = X[Q < 1.6].max() - X[(Q > 5) & (Q < 7.5)].mean()
        if core < 2.2 or abs(X[side & (dY > 0)].mean() - X[side & (dY < 0)].mean()) > 3: continue
        out.append({'lat': float(lat[j]), 'lon': float((i / 2 + 180) % 360 - 180), 'hpa': round(float(P[j, i])), 'wind': round(float(w), 1), 'core': round(float(core), 1)})
    return sorted(out, key=lambda s: -s['wind'])
