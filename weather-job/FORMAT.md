# N7 · The files of the weather
One folder, about 6 MB: `index.json` (6 KB, asked for again every ten minutes) and a dozen files whose names end in the start of their SHA-256. A file never changes: new content, new name.
**index.json**: `v` 1 · `made` (UTC) · `credit` · `parts` { clouds, stations, model, sea, lightning, aurora, spots: `ok`, `time`, `files`, and `why` when the last good files had to stay } · `files` { name: `path`, `bytes`, `sha256`, `time`, `source`, … }.

| File | What | Size, 26 Dec |
|---|---|---|
| `clouds-a`, `clouds-b` `.webp` | the picture for the painter: two hours, b is the newer. Grey 4,096 × 3,072: rows 0 to 2,047 = **cover** (180° W to 180° E, 90° N to 90° S), below it at half size **thick** (left) and **top** (right, value × 18,500 m over the sea). `clouds.mjs` has the shader text that reads it | 1.2 MB each |
| `sky-a`, `sky-b` `.bin` | the same as numbers for the processor, means over 0.5° | 0.3 MB each |
| `stations.json` | about 4,000 airports in columns: `id` (four letters each, one string), `lat`, `lon` (× 1,000), `elev` m, `min` minutes before `to`, `dir` ° from, `wind`, `gust` (m/s × 10), `vis` m (negative: "or more"), `cover` %, `upto` m (as far as the report can see), `base` m over the airport, `rain`, `snow` (mm of water an hour × 100), `thunder` (× 2), `temp`, `dew` (° C × 10), `wx` (number of the words in `words`) | 0.27 MB, 80 KB on the wire |
| `model-a`, `model-b` `.bin` | GFS, 0.5°, the two hours around now, three apart: `u`, `v` (wind towards east and north at 10 m, m/s), `gust`, `temp`, `dep` (temperature less dew point), `rain`, `snow` (mm of water an hour), `low` (low cloud 0..1), `base` (m over the **sea**, gap = none), `vis` m, `cape` J/kg | 0.9 MB each |
| `winds.bin` | 1°: `u850` … `v100`, the wind at five pressures; `heights` in m | 0.25 MB |
| `ground.bin` | 1°: `oro` (the model's ground, m), `zero` (height of the 0 °C level, m over the sea) | 40 KB |
| `lies.bin` | 0.5°: `snowd` metres of snow on the ground, `ice` the share of the water that is frozen (GFS) | about 60 KB |
| `sea-a`, `sea-b` `.bin` | 0.5°: `hs` m, `tp` s, `dir` ° the waves run **towards**; gap = land or ice | 0.18 MB each |
| `lightning.json` | GOES, the last ten minutes: `cells` in fours: lat × 100, lon × 100, flashes, minutes since the last. Cells of 0.2°, two flashes or more | 20 KB |
| `spots.json` | `hurricanes`: lat, lon, `hpa` in the middle, `wind` (the strongest at 10 m in the model, m/s), `core` (how much warmer the middle is at 5 to 9 km, K). Empty most days of the winter | 0.1 KB |
| `aurora.bin` | 1°, chance of aurora in % (OVATION) | 2 KB |

**`.bin`**: gzip of one byte per point, field after field in the order of `planes`; `grid` = [columns, rows], columns from 0° eastwards, rows from 90° N to 90° S. Each plane: `f: 'lin'` value = o + s · byte, `f: 'log'` value = o · (2^(byte / s) − 1); `d: 1` each byte is the difference to its left neighbour (mod 256), the first of a row to 0; `gap: 1` 255 = no value.

**How long a part may stay** when its source is silent (hours after its own time): clouds 8, stations 3, model 9, sea 12, lightning ¾, aurora 3, spots 6. After that it is gone from the index, and the browser says `SIM` rather than show old weather as new.
