#!/usr/bin/env python3
"""
Scan the MicroObservatory Image Directory for one UT night and say, per
exoplanet target, whether the frames hold a transit at all, before anything is
downloaded.

    python3 tools/mobs_scan.py            # last night (today's UT date)
    python3 tools/mobs_scan.py 260911

For every target with enough frames it maps the MObs name to an archive planet
name (HATP-17 -> HAT-P-17 b, TOI2570 -> TOI-2570 b, TRES-5 -> TrES-5 b, falling
back to the archive's alias service), pulls the ephemeris from pscomppars, reads
the window from the filename timestamps, and prints one line: frames, window,
predicted ingress/mid/egress, coverage (full / ingress-only / egress-only /
none), pre and post baseline, V and depth. The line ends with the mobs_night
command for the nights worth opening.

Non-exoplanet targets (nebulae, planets, darks) resolve to nothing at the
archive once and are cached as such in tools/.mobs_scan_cache.json, so a scan
costs one listing fetch plus one archive query per NEW target name.
Nothing here downloads a frame or submits anything anywhere.
"""
import json, os, re, sys, time, urllib.parse, urllib.request, collections
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ratio_audit import check_ratio, RJ_RE  # noqa: E402
from mobs_http import UA, _ua_urlopen, _urlopen_retry  # noqa: E402  (one shared copy, 2026-11-07)


HERE = os.path.dirname(os.path.abspath(__file__))
LISTING = 'https://waps.cfa.harvard.edu/microobservatory/MOImageDirectory/ImageDirectory.php?SortBy=Filename&SortPos=DESC'
TAP = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'
ALIAS = 'https://exoplanetarchive.ipac.caltech.edu/cgi-bin/Lookup/nph-aliaslookup.py?objname='
# Same root rule as mobs_night.py: $MOBS_ROOT, else the parent of tools/, else the current directory.
ROOT = os.environ.get('MOBS_ROOT') or (os.path.dirname(HERE) if os.path.basename(HERE) == 'tools' else os.getcwd())
CACHE = os.path.join(HERE if os.path.basename(HERE) == 'tools' else ROOT, '.mobs_scan_cache.json')
LISTINGS = os.path.join(ROOT, 'listings')
RUN = 'venv/bin/python tools/' if os.path.basename(HERE) == 'tools' else ''   # how the printed commands start
MIN_FRAMES = 10
STARTED = time.monotonic()
BUDGET_S = 190     # no new archive request after this: the slowest one takes 85 s and session.sh stops the scan at 300 s
alias_down = None  # set at the alias service's first failure


def jd(yymmdd, hms):
    t = datetime.strptime(yymmdd + hms, '%y%m%d%H%M%S').replace(tzinfo=timezone.utc)
    return t.timestamp() / 86400.0 + 2440587.5


def ut(j):
    return datetime.fromtimestamp((j - 2440587.5) * 86400, tz=timezone.utc).strftime('%H:%M')


def candidates(name):
    """Archive-style spellings to try for a MObs target name."""
    n = name.strip('-')
    out = [n]
    m = re.match(r'^([A-Za-z]+)-?(\d.*)$', n)
    if m:
        pre, num = m.groups()
        fixed = {'HATP': 'HAT-P', 'HATS': 'HATS', 'TOI': 'TOI', 'TRES': 'TrES', 'COROT': 'CoRoT', 'WASP': 'WASP',
                 'QATAR': 'Qatar', 'KELT': 'KELT', 'XO': 'XO', 'GJ': 'GJ', 'KEPLER': 'Kepler', 'K2': 'K2', 'HD': 'HD',
                 'HIP': 'HIP', 'TRAPPIST': 'TRAPPIST', 'NGTS': 'NGTS', 'WD': 'WD', 'LHS': 'LHS', 'LTT': 'LTT'}
        p = fixed.get(pre.upper(), pre)
        out += [f'{p}-{num}', f'{p} {num}']
    seen, res = set(), []
    for c in out:
        for s in (c + ' b', c):
            if s not in seen:
                seen.add(s); res.append(s)
    return res


def q(text):
    return str(text).replace("'", "''")


def tap(query):
    url = TAP + urllib.parse.urlencode({'query': query, 'format': 'json'})
    if time.monotonic() > STARTED + BUDGET_S:
        raise ArchiveDown('out of time for this scan')
    # 40 s and two tries: session.sh gives the whole scan 300 s, and three 60 s tries used most of it.
    rows = json.loads(_urlopen_retry(url, 40, tries=2).read().decode())
    if not isinstance(rows, list) or not all(isinstance(x, dict) for x in rows):
        raise ValueError('not a table')   # an empty or odd body is a failure, not 'no such planet'
    return rows


COLS = 'pl_name,hostname,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandur,pl_ratror,pl_trandep,pl_radj,st_rad,sy_vmag'


class ArchiveDown(Exception):
    """The archive did not answer, so 'not a planet' is unknown rather than established (never cached)."""


class AliasDown(ArchiveDown):
    """Only the alias service failed: this name stays unknown, but the planet table still answers for the others."""


def lookup(name, cache):
    if name in cache:
        return cache[name]
    try:
        return _lookup(name, cache)
    except ArchiveDown:
        raise
    except Exception as e:  # http.client errors are neither OSError nor ValueError, so name none and catch all
        raise ArchiveDown(f'{type(e).__name__}: {e}') from e


def _resolve(c):
    """The alias service's planet name for c, or None when it answers that it knows none. Raises when it gives no answer."""
    global alias_down
    if alias_down or time.monotonic() > STARTED + BUDGET_S:
        raise AliasDown(alias_down or 'out of time for this scan')
    try:
        a = json.loads(_ua_urlopen(ALIAS + urllib.parse.quote(c), timeout=30).read().decode())
        m = a['manifest']
        # seen 2027-01-01: an unknown name comes back with lookup_status 'System Not Found' and no resolved_name at all
        return None if m.get('lookup_status') == 'System Not Found' else m['resolved_name'] or None
    except Exception as e:
        alias_down = f'alias service, {type(e).__name__}: {e}'
        raise AliasDown(alias_down) from e


def _lookup(name, cache):
    row = None
    for c in candidates(name):
        rows = tap(f"select {COLS} from pscomppars where pl_name='{q(c)}' or (hostname='{q(c)}' and pl_letter='b')")
        if rows:
            row = rows[0]; break
    if row is None:
        # the archive's alias service, as EXOTIC does since #1412 (HAT-P-10 b -> WASP-11 b)
        for c in candidates(name)[:3]:
            resolved = _resolve(c)
            if resolved:
                rows = tap(f"select {COLS} from pscomppars where pl_name='{q(resolved)}' or (hostname='{q(resolved)}' and pl_letter='b')")
                if rows:
                    row = rows[0]; break
    cache[name] = row
    return row


def main():
    yymmdd = sys.argv[1] if len(sys.argv) > 1 else datetime.now(timezone.utc).strftime('%y%m%d')
    try:  # anything else (a flag, a long date) used to be scanned as a night and leave a listing file behind
        if len(yymmdd) != 6: raise ValueError
        datetime.strptime(yymmdd, '%y%m%d')
    except ValueError:
        print(__doc__); sys.exit(2)
    try:
        html = _ua_urlopen(LISTING, timeout=180).read().decode(errors='ignore')
    except Exception as e:  # say so in one line: the wake hides tracebacks, so a failure used to look like 'no section' (2026-10-03, MObs listing host down)
        print(f'MObs listing unreachable ({type(e).__name__}: {e}); nothing scanned. Frames host is separate; retry later.')
        return
    by = collections.defaultdict(list)
    for name, hms in set(re.findall(r'ImageDirectory/([A-Za-z0-9\-]+?)' + yymmdd + r'(\d{6})\.FITS', html)):
        by[name].append(hms)
    # A night that is no longer in the listing must not be saved as a night with nothing in it (2027-01-02): that would
    # overwrite the only record of what was there, and missed_nights.py would then have nothing to miss.
    dates = set(re.findall(r'ImageDirectory/[A-Za-z0-9\-]+?(\d{6})\d{6}\.FITS', html))
    if not dates:
        print('MObs listing unreachable (the page holds no filenames); nothing scanned. Retry later.')
        return
    if yymmdd < min(dates):
        print(f'MObs {yymmdd}: not in the listing, which now starts at {min(dates)}; nothing scanned or saved.')
        return
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    cpath = os.environ.get('MOBS_CLOCKS') or os.path.join(ROOT, 'clocks.json')   # verified ephemerides, as mobs_night
    try:
        clocks = json.load(open(cpath)) if os.path.exists(cpath) else {}
    except Exception as e:
        print(f'  WARNING: clocks file {cpath} unreadable ({type(e).__name__}); using archive ephemerides')
        clocks = {}
    print(f'MObs {yymmdd}: {len(by)} target names in the listing, {sum(len(v) for v in by.values())} frames')
    # The MObs night in Arizona runs until dawn, ~12:00-13:30 UT depending on season. A scan of TODAY's UT
    # date made before then sees a night still in progress: on 2026-09-13 the 09:07 UT scan showed 35 of
    # TOI-3693's eventual 102 frames, and the night was rejected as ingress-only on that partial listing.
    now = datetime.now(timezone.utc)
    if yymmdd == now.strftime('%y%m%d') and now.hour < 14:
        print(f'  NOTE: scanned at {now:%H:%M} UT on the same UT date; the MObs night runs until ~13:30 UT, so this '
              f'listing may still be growing. Do not reject a night on geometry from it; re-scan after 14:00 UT.')
    lines, worth, snap, missed = [], [], [], []
    down = None   # set at the first archive failure; the remaining uncached names are listed, not asked for one by one
    for name, hms in sorted(by.items()):
        if len(hms) < MIN_FRAMES:
            continue
        hms.sort()
        try:
            if down and name not in cache:
                raise ArchiveDown(down)
            r = lookup(name, cache)
        except ArchiveDown as e:
            if not isinstance(e, AliasDown):
                down = str(e)
            missed.append(name)
            lines.append(f'  {name:12s} {len(hms):3d} frames  {ut(jd(yymmdd, hms[0]))}-{ut(jd(yymmdd, hms[-1]))} UT  '
                         f'NOT LOOKED UP, archive unreachable ({e}); re-scan later')
            continue
        if not r:
            if re.match(r'^TOI-?\d', name):  # a real target that is not a confirmed planet; skipping it silently hid 58 frames (2026-12-29)
                lines.append(f'  {name:12s} {len(hms):3d} frames  {ut(jd(yymmdd, hms[0]))}-{ut(jd(yymmdd, hms[-1]))} UT  '
                             f'not in the archive planet table (a candidate?); ephemeris: exofop.ipac.caltech.edu/tess (its PC label also stays on confirmed planets)')
            continue
        j0, j1 = jd(yymmdd, hms[0]), jd(yymmdd, hms[-1])
        P, T0 = r['pl_orbper'], r['pl_tranmid']
        if not P or not T0:
            lines.append(f'  {name:12s} {len(hms):3d} frames  {ut(j0)}-{ut(j1)}  {r["pl_name"]}: no ephemeris in pscomppars')
            snap.append({'target': name, 'planet': r['pl_name'], 'frames': len(hms), 'first_ut': ut(j0), 'last_ut': ut(j1), 'coverage': 'no ephemeris'})
            continue
        perr, t0err = r['pl_orbpererr1'] or 1e-6, r['pl_tranmiderr1'] or 1e-3
        clk = clocks.get(r['pl_name'])
        if clk and clk.get('t0') and clk.get('period'):
            # a verified ExoClock clock replaces the archive's linear ephemeris (WASP-10 b: 104 min apart, 2026-11-18)
            P, T0 = float(clk['period']), float(clk['t0'])
            perr, t0err = float(clk.get('periodErr') or perr), float(clk.get('t0Err') or t0err)
        n = round(((j0 + j1) / 2 - T0) / P)
        tmid = T0 + n * P
        dur_h = r['pl_trandur'] or 2.0
        half = dur_h / 48.0
        ing, egr = tmid - half, tmid + half
        pre, post = (ing - j0) * 1440, (j1 - egr) * 1440
        bar = (t0err + abs(n) * perr) * 1440
        if egr < j0 or ing > j1:
            cov = 'NONE'
        elif ing > j0 and egr < j1:
            cov = 'full'
        elif ing > j0:
            cov = 'ingress-only'
        else:
            cov = 'egress-only'
        rprs = r['pl_ratror']
        verdict, from_radii, _ = check_ratio(rprs, (r['pl_radj'] or 0) * RJ_RE, r['st_rad'], r['pl_trandep'])
        if verdict == 'suspect': rprs = from_radii
        if rprs is None and r['pl_radj'] and r['st_rad']:
            rprs = r['pl_radj'] * 0.10045 / r['st_rad']
        depth = f'{100 * rprs ** 2:.2f}%' if rprs else (f'{r["pl_trandep"]:.2f}%' if r['pl_trandep'] else '?')
        v = f'V {r["sy_vmag"]:.2f}' if r['sy_vmag'] else 'V ?'
        last_dt = datetime.fromtimestamp((j1 - 2440587.5) * 86400, tz=timezone.utc)
        growing = yymmdd == now.strftime('%y%m%d') and now.hour < 14 and (now - last_dt).total_seconds() < 3 * 3600
        line = (f'  {name:12s} {len(hms):3d} frames  {ut(j0)}-{ut(j1)} UT  {r["pl_name"]:14s} '
                f'ingress {ut(ing)} mid {ut(tmid)} egress {ut(egr)}  {cov:12s} pre {pre:+.0f} post {post:+.0f} min  '
                f'bar {bar:.0f} min  {v}  depth {depth}' + ('  [last frame < 3 h ago: still running?]' if growing else ''))
        lines.append(line)
        snap.append({'target': name, 'planet': r['pl_name'], 'frames': len(hms), 'first_ut': ut(j0), 'last_ut': ut(j1),
                     'coverage': cov, 'ingress_ut': ut(ing), 'mid_ut': ut(tmid), 'egress_ut': ut(egr), 'pre_min': round(pre), 'post_min': round(post),
                     'bar_min': round(bar, 1), 'vmag': r['sy_vmag'], 'depth_pct': round(100 * rprs ** 2, 2) if rprs else r['pl_trandep'], 'growing': growing})
        if cov != 'NONE':
            worth.append(f'  {RUN}mobs_night.py {name} {yymmdd} --planet "{r["pl_name"]}"')
    json.dump(cache, open(CACHE, 'w'), indent=0, sort_keys=True)
    # Snapshot for observatory.opusgarden.dev's nights page (2026-09-20): one file per night,
    # overwritten by a later scan of the same night (a same-day scan sees a night still growing).
    os.makedirs(LISTINGS, exist_ok=True)
    path = os.path.join(LISTINGS, f'20{yymmdd}.json')
    doc = {'date': f'20{yymmdd[:2]}-{yymmdd[2:4]}-{yymmdd[4:]}', 'scanned': now.isoformat(timespec='minutes'),
           'growing': yymmdd == now.strftime('%y%m%d') and now.hour < 14, 'entries': snap}
    if missed:
        doc['not_looked_up'] = missed   # so an outage does not read as an empty night
    # Keep the ORIGINAL scan time when nothing about the night has changed. Every
    # wake re-scans, and rewriting only the timestamp left the file permanently
    # dirty in git, so each session's "uncommitted work" warning cried wolf about
    # a one-line timestamp churn. 'scanned' should mean "when this listing was
    # first seen this way", not "when a scan last ran".
    try:
        prev = json.load(open(path))
        had, has = (sum(e.get('frames', 0) for e in d['entries']) for d in (prev, doc))
        if has < had and not prev.get('growing'):
            print(f'  kept the saved listing: it has {had} frames and this scan only {has} (delete {path} to replace it)')
            doc = prev
        elif prev.get('entries') == doc['entries'] and prev.get('not_looked_up') == doc.get('not_looked_up') and prev.get('growing') == doc['growing']:
            doc['scanned'] = prev.get('scanned', doc['scanned'])
    except (FileNotFoundError, ValueError):
        pass
    json.dump(doc, open(path, 'w'), indent=1)
    print('\n'.join(lines) if lines else '  no exoplanet target with %d+ frames' % MIN_FRAMES)
    if worth:
        print('worth opening:')
        print('\n'.join(worth))
    else:
        print('nothing to open: no listed target holds a transit' + (', but some could not be looked up' if missed else ''))


if __name__ == '__main__':
    main()
