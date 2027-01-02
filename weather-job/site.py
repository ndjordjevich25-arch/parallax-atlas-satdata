"""site.py (N7): the folder that goes to GitHub Pages: all that the repository holds (the satellites), and weather/ with the new set, else the last good one, else none.

  python3 site.py --repo . --new NEW --last LAST --out SITE

The satellites come first: whatever is wrong with the weather, they are published. Files that begin with a dot and the job's own folder stay out.
Standard library only: it runs even when the three libraries could not be had."""
import argparse, hashlib, json, os, shutil, sys
from datetime import datetime, timezone

OWN = {'weather-job', 'weather'}; LIMIT = 900_000_000   # a GitHub Pages site may hold 1 GB
stamp = lambda s: datetime.fromisoformat(s.replace('Z', '+00:00'))


def good(folder):   # build.py has read its own set again, value by value, before it left an index; here only: is all of it there, unchanged
    try:
        with open(os.path.join(folder, 'index.json'), 'rb') as f: ix = json.load(f)
        total = 0
        for f in ix['files'].values():
            if os.path.basename(f['path']) != f['path']: raise ValueError('a path outside the folder')
            with open(os.path.join(folder, f['path']), 'rb') as h: d = h.read()
            if hashlib.sha256(d).hexdigest() != f['sha256']: raise ValueError(f['path'] + ' is not the file the index speaks of')
            total += len(d)
        if ix['v'] != 1 or not 0 < total < 8_000_000: raise ValueError(f'version {ix["v"]}, {total:,} bytes')
        ix['parts'], stamp(ix['made']); return ix, ''
    except FileNotFoundError as e: return None, 'there is none' if e.filename.endswith('index.json') else os.path.basename(e.filename) + ' is missing'
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as e: return None, f'{type(e).__name__}: {e}'[:200]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('repo', 'new', 'last', 'out'): ap.add_argument('--' + k, required=True)
    ap.add_argument('--now'); a = ap.parse_args(); os.makedirs(a.out); lines = []; now = stamp(a.now) if a.now else datetime.now(timezone.utc)
    for n in sorted(os.listdir(a.repo)):
        p = os.path.join(a.repo, n)
        if n.startswith('.') or n in OWN or os.path.islink(p): continue
        (shutil.copytree if os.path.isdir(p) else shutil.copy2)(p, os.path.join(a.out, n), **({'symlinks': True} if os.path.isdir(p) else {}))
    for word, folder in (('new', a.new), ('last good', a.last)):
        ix, why = good(folder)
        if not ix: lines.append(f'The {word} set is not used: {why}.'); continue
        if (now - stamp(ix['made'])).total_seconds() > 12 * 3600: lines.append(f'The {word} set is older than twelve hours and is taken away: old weather is no weather.'); continue
        w = os.path.join(a.out, 'weather'); os.makedirs(w); names = {f['path'] for f in ix['files'].values()}
        for n in sorted(os.listdir(folder)):   # the set, and the files of the one before it (for a page that has just read that index)
            if n == 'index.json' or n in names or n.endswith(('.bin', '.json', '.webp')): shutil.copy2(os.path.join(folder, n), os.path.join(w, n))
        lines.append(f'Weather: the {word} set, made {ix["made"]}. ' + ', '.join(f'{k}: {"new" if p["ok"] else "the last good one" if p["files"] else "missing"}' + (f' ({p["why"]})' if p.get('why') else '') for k, p in ix['parts'].items()) + '.'); break
    else: lines.append('No weather this time: the atlas shows a simulated fair day.')
    size = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(a.out) for f in fs)
    if size > LIMIT: sys.exit(f'::error::the site has {size:,} bytes, more than GitHub Pages holds; delete old satellite folders')
    lines.append(f'The whole site: {size / 1e6:.1f} MB.'); text = '\n'.join(lines).replace('::', ': :'); print(text)
    if not lines[0].startswith('Weather: the new set') or 'missing' in text or 'last good' in text: print('::warning::' + text.replace('\n', ' '))
    if os.environ.get('GITHUB_STEP_SUMMARY'):
        with open(os.environ['GITHUB_STEP_SUMMARY'], 'a') as f: f.write('```\n' + text.replace('`', "'") + '\n```\n')


if __name__ == '__main__': main()
