# N7 · Where the weather comes from
Read on 30 Dec 2026, before any code. All of it is made by the US government or handed on by it as open data. "From here" = from Duet's cloud session; GitHub's runners and a browser are a different network.

| Part | Source and address | Terms, as the page says them | How new | From here |
|---|---|---|---|---|
| Clouds | **NOAA GMGSI**, hourly mosaic of GOES-18, GOES-19, Himawari-9, Meteosat-9 and -10, about 8 km. `https://noaa-gmgsi-pds.s3.amazonaws.com/GMGSI_LW/…`, `GMGSI_VIS/…` (NetCDF, 3,000 × 4,999, Mercator, 72.7° N to 72.7° S). Page: https://registry.opendata.aws/noaa-gmgsi | "NOAA data disseminated through NODD are open to the public and can be used as desired." Credit asked for; no hint that NOAA endorses us; changed data may not be called original | hourly, on the server 39 min after the hour (DATA, 9 hours looked at) | read |
| Airport reports | **NOAA Aviation Weather Center**, `https://aviationweather.gov/data/cache/metars.cache.csv.gz`. Page: https://aviationweather.gov/data/api/ | "Please keep requests limited in scope and frequency", at most 100 a minute, own User-Agent wished, the cache files are meant for "larger requests". **Browsers may not ask it directly** ("Cross-origin resource sharing is not permitted"), so only the job does, once per run | made anew every minute | **refused by this session's network.** Tested with 31,886 real reports of 26 Dec from the next line |
| (test only) | **NOAA GHCNh**, `https://noaa-ghcnh-pds.s3.amazonaws.com/hourly/access/by-year/2026/psv/`. Page: https://registry.opendata.aws/noaa-ghcnh/ | CC0-1.0, "There are no restrictions on the use of the data" | days | read |
| Model | **NOAA GFS** 0.5° (surface) and 1° (heights), `https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.YYYYMMDD/HH/atmos/`, single fields by byte range from the `.idx` file beside each. Page: https://registry.opendata.aws/noaa-gfs-bdp-pds | NODD, as GMGSI | a run every 6 hours, on the server about 3.5 hours later | read |
| Sea | **NOAA GFS-Wave** 0.25°, same bucket, `…/wave/gridded/gfswave.tHHz.global.0p25.fFFF.grib2` | NODD | with the model | read |
| Lightning | **NOAA GOES-19 and GOES-18 GLM**, `https://noaa-goes19.s3.amazonaws.com/GLM-L2-LCFA/YYYY/DDD/HH/` | NODD | a file every 20 seconds, there within half a minute. Sees the Americas and the oceans beside them only | read |
| Aurora | **NOAA SWPC OVATION**, `https://services.swpc.noaa.gov/json/ovation_aurora_latest.json`. The atlas uses it already (`site/live-earth.js`) | US government; as in the atlas's Sources panel | a model, 30 to 90 minutes ahead | **refused by this session's network.** Tested with the atlas's saved copy, `site/earth/live/aurora.json` |

**Straight from the browser** (US only, each off when refused, `site/weather/live.mjs`)
| Part | Address | Terms |
|---|---|---|
| Radar | Iowa State Mesonet, `https://mesonet.agron.iastate.edu/cache/tile.py/1.0.0/nexrad-n0q-900913/{z}/{x}/{y}.png` (https://mesonet.agron.iastate.edu/ogc/; the ending -900913 as in Microsoft's Bing Maps manual, https://learn.microsoft.com/en-au/bingmaps/v8-web-control/map-control-concepts/layers/x-y-zoom-tilelayer) | "in the public domain and may be used freely by anyone for any lawful purpose"; credit "would be appreciated" (https://mesonet.agron.iastate.edu/disclaimer.php) |
| Warnings | US National Weather Service, `https://api.weather.gov/alerts/active` (https://www.weather.gov/documentation/services-web-API) | "open data, free to use for any purpose"; reasonable rate limits |

Neither page says whether other sites may read it from a browser (CORS). Both hosts are refused by this session's network, so **the HUB has to see them work once**.

**Not used, as the sheet says:** Open-Meteo's free service, RainViewer, Blitzortung.

## What the numbers mean (looked up or measured, not guessed)
- **GMGSI counts to degrees:** T = 418 − count for counts over 176, else T = 330 − count / 2 (kelvin). That is NOAA's "mode A" rule, https://www.ospo.noaa.gov/operations/goes/gvar-conversion.html. The GMGSI file itself only says "0-255 Brightness Temperature". Checked: at the cloudless ones among 1,088 airports in the night the picture is 4 K (median) colder than the model's ground, as air above it makes it (DATA).
- **GMGSI visible counts** behave like the square root of brightness; divided by √(sine of the Sun's height) they no longer change with the hour.
- **GFS cloud ceiling** counts from the sea, not from the ground: at 21 airports above 1,200 m it is 969 m over the model's ground where the reports say 1,006 m over theirs (DATA).
- **GFS-Wave directions** say where waves come *from* (its wind direction agrees with its own wind arrows to 0.01°). The contract wants where they run *to*: + 180°.
- **METAR**: visibility "10SM" and "9999" mean "that or more". CLR and NCD come from machines that look up to 12,000 feet: they do not mean "no cloud at all".

## Libraries
Python 3.11 or later, numpy, Pillow, netCDF4 (NetCDF). GRIB2 is read by our own `grib2.py` with numpy alone.
ecCodes (ECMWF) was used once here, to check that reader: 63 fields, largest difference 6 in 100 million. It is not needed to run anything.
