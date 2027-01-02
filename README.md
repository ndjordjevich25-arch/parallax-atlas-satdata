# Parallax Atlas: satellite data

Orbital elements and catalogue facts for the satellite layer of [Parallax Atlas](https://parallax-atlas.netlify.app). The files are made by a script; please don't edit them by hand.

- `index.json`: the current build. It gives the build's date (`built`, UTC), its folder (`dir`), and the SHA-256 and size of each file.
- `<build>/active.txt`: active satellites, as three-line element sets. Catalogue numbers of 100000 and up use the Alpha-5 form.
- `<build>/other.txt`: inactive satellites, rocket bodies and debris, in the same form.
- `<build>/meta.json`: owner, launch date and site, radar size and status of each object, and recent re-entries.

A build's folder is never changed once published. Read `index.json` first, then the files in the folder it names. Old builds are removed.

## Sources

- Orbital elements, satellite catalogue (SATCAT) and re-entry data: USSPACECOM, from [Space-Track.org](https://www.space-track.org). Its documentation gives "express blanket approval for transfer/redistribution of basic SSA data", with appropriate citation.
- Redistributed by [CelesTrak](https://celestrak.org) (Dr. T.S. Kelso). Objects outside its active and last-30-days groups come through [caelo-works/tle-mirror](https://github.com/caelo-works/tle-mirror), a mirror of CelesTrak's data.
- The categories in `meta.json` are assigned by Parallax Atlas from names, owners and groups, so a few objects may be misfiled.

This project is not affiliated with USSPACECOM, Space-Track.org or CelesTrak. The data comes with no guarantee: do not use it for collision avoidance or any safety purpose. For your own use, please get the data from CelesTrak or Space-Track.org.
