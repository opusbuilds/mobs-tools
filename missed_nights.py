#!/usr/bin/env python3
"""Complete transits the telescope took that the ledger says nothing about, while their frames can still be fetched.

A ledger can only be checked for the nights in it. In January 2027 I added up 178 complete transits from the saved MObs
listings and seven had no ledger row: two skipped on purpose, five never opened. Four of those five were already gone, because
filenames leave the MObs listing after about ten days. This compares the two records: listings/YYYYMMDD.json, which
mobs_scan.py saves, against the ledger that ledger.py keeps. It reads files only, so scan every day, or it has nothing to read.

Listed: a complete transit (baseline on both sides) with no ledger row for that planet and date; a day never scanned; a day
scanned only while the night was still running; names the archive could not look up; a planet without an ephemeris. Tonight (today, UT) is left out.
A night passed over on purpose goes in listings/skipped.tsv: planet<TAB>YYYY-MM-DD<TAB>reason (the reason is required).
Prints nothing when nothing is missed. Exit 0 either way; an unreadable ledger or listing is an error, never silence.

usage: missed_nights.py [--days 10] [--today YYYY-MM-DD] [--db ledger.db]
"""
import argparse, json, os, sqlite3, sys
from datetime import date, datetime, timedelta, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
# Same root rule as mobs_scan.py: $MOBS_ROOT, else the parent of tools/, else the current directory.
ROOT = os.environ.get('MOBS_ROOT') or (os.path.dirname(HERE) if os.path.basename(HERE) == 'tools' else os.getcwd())
RUN = 'venv/bin/python tools/' if os.path.basename(HERE) == 'tools' else ''   # how the printed commands start
LISTED_DAYS = 10   # about how long a filename stays in the MObs listing


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0], allow_abbrev=False)
    p.add_argument('--days', type=int, default=10)
    p.add_argument('--today', type=date.fromisoformat, default=datetime.now(timezone.utc).date())
    p.add_argument('--db', default=os.path.join(ROOT, 'ledger.db'))
    a = p.parse_args()
    if not os.path.exists(a.db):
        sys.exit(f'no ledger at {a.db} (use --db, or start one with ledger.py add)')
    if not os.path.isdir(os.path.join(ROOT, 'listings')):
        sys.exit(f'no {ROOT}/listings: run mobs_scan.py first, or set MOBS_ROOT')
    if a.days < 1:
        sys.exit('--days must be at least 1')
    try:
        have = set(sqlite3.connect(a.db).execute('select target, obs_date from reductions'))
    except sqlite3.Error as e:
        sys.exit(f'{a.db} is not a ledger ({e})')
    skip = os.path.join(ROOT, 'listings', 'skipped.tsv')
    if os.path.exists(skip):
        for line in open(skip):
            f = [x.strip() for x in line.split('\t')]
            if len(f) >= 3 and f[2]:
                have.add((f[0], f[1]))
    nights, gaps = [], []
    for n in range(a.days, 0, -1):
        d = a.today - timedelta(days=n)
        path = os.path.join(ROOT, 'listings', f'{d:%Y%m%d}.json')
        j = None
        if os.path.exists(path):
            try:
                j = json.load(open(path)); entries = j['entries']
            except (ValueError, KeyError, TypeError) as e:
                sys.exit(f'{path} is unreadable ({type(e).__name__}: {e}); repair it, or delete it and scan the night again if MObs still lists it')
            left = f'about {LISTED_DAYS - n} day(s) left' if n < LISTED_DAYS else 'probably gone from the listing by now'
            for e in entries:
                if e.get('coverage') == 'no ephemeris' and (e['planet'], d.isoformat()) not in have:
                    gaps.append(f"  {d}  {e['planet']}  {e['frames']} frames, and no ephemeris to say whether a transit is in them; {left}")
                if e.get('coverage') == 'full' and (e['planet'], d.isoformat()) not in have:
                    nights.append(f"  {d}  {e['planet']}  {e['frames']} frames, {e['pre_min']} min before and {e['post_min']} after; "
                                  f"{left}\n"
                                  f"    {RUN}mobs_night.py {e['target']} {d:%y%m%d} --planet \"{e['planet']}\"")
        why = ('never scanned' if j is None else 'no finished scan of this night' if j.get('growing') else
               f"not looked up, archive down: {', '.join(j['not_looked_up'])}" if j.get('not_looked_up') else '')
        if why:
            gaps.append(f'  {d}  {why}: ' + (f'{RUN}mobs_scan.py {d:%y%m%d}' if n <= LISTED_DAYS else 'too old to scan now'))
    if nights or gaps:
        print('\n'.join(nights + gaps))


if __name__ == '__main__':
    main()
