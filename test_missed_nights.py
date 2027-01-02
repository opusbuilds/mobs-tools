#!/usr/bin/env python3
"""missed_nights.py must name every night it claims to, stay silent when nothing is missed, and never be silent when it could not look.
usage: python3 test_missed_nights.py   (exit 0 = behaves)"""
import json, os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); bad = 0


def check(name, ok, detail=''):
    global bad
    print(('ok   ' if ok else 'BAD  ') + name + ('' if ok else '  -> ' + repr(detail))); bad += not ok


def run(root, tool, *args):
    return subprocess.run([sys.executable, '-I', os.path.join(HERE, tool), *args], capture_output=True, text=True, cwd=root,
                          env=dict(os.environ, MOBS_ROOT=root))


def listing(root, day, entries=(), **kw):
    json.dump({'date': day, 'scanned': day + 'T18:00+00:00', 'growing': False, 'entries': list(entries), **kw},
              open(os.path.join(root, 'listings', day.replace('-', '') + '.json'), 'w'))


def entry(planet, coverage='full'):
    return {'target': planet.replace(' b', ''), 'planet': planet, 'frames': 100, 'coverage': coverage, 'pre_min': 60, 'post_min': 50}


with tempfile.TemporaryDirectory() as root:
    look = lambda *a: run(root, 'missed_nights.py', '--today', '2026-11-11', '--days', '4', *a)
    p = look(); check('no ledger is an error, not silence', p.returncode != 0 and 'no ledger' in p.stderr, p)
    add = lambda *a: run(root, 'ledger.py', '--db', os.path.join(root, 'ledger.db'), 'add', *a)
    add('--target', 'Done-1 b', '--date', '2026-11-07', '--status', 'rejected', '--reason', 'cloud')
    p = look(); check('no listings folder is an error, not silence', p.returncode != 0 and 'mobs_scan' in p.stderr, p)
    os.mkdir(os.path.join(root, 'listings'))
    listing(root, '2026-11-06', [entry('Old-1 b')])                        # outside the four days
    listing(root, '2026-11-07', [entry('Done-1 b'), entry('Part-1 b', 'ingress-only')])
    for d in ('2026-11-08', '2026-11-09', '2026-11-10'): listing(root, d)
    listing(root, '2026-11-11', [entry('Tonight-1 b')])
    p = look(); check('silent when every complete transit has a row', p.returncode == 0 and not p.stdout, p)
    listing(root, '2026-11-08', [entry('Done-1 b')])                       # same planet, another night
    p = look(); check('a second night of a planet already in the ledger is named', '2026-11-08  Done-1 b' in p.stdout and 'about 7 day(s) left' in p.stdout, p)
    tsv = os.path.join(root, 'listings', 'skipped.tsv')
    open(tsv, 'w').write('Done-1 b\t2026-11-08\t\n')
    p = look(); check('a skip without a reason does not count', 'Done-1 b' in p.stdout, p)
    open(tsv, 'w').write('Done-1 b\t2026-11-08\ttoo faint\n')
    p = look(); check('a skip with a reason does', not p.stdout, p)
    listing(root, '2026-11-09', growing=True); listing(root, '2026-11-10', not_looked_up=['HATP-32'])
    os.remove(os.path.join(root, 'listings', '20261108.json'))
    p = look(); check('a day never scanned, an unfinished one and a failed lookup are named',
                      all(s in p.stdout for s in ('2026-11-08  never scanned', '2026-11-09  no finished scan', '2026-11-10  not looked up, archive down: HATP-32')), p)
    listing(root, '2026-11-10', [{'target': 'NOEPH-1', 'planet': 'NoEph-1 b', 'frames': 40, 'coverage': 'no ephemeris'}])
    p = look(); check('a planet without an ephemeris is named', '2026-11-10  NoEph-1 b' in p.stdout, p)
    p = look('--days', '0'); check('zero days is an error, not silence', p.returncode != 0, p)
    listing(root, '2026-10-28', [entry('Gone-1 b')])
    p = look('--days', '20'); check('an old night is not promised days it does not have', 'Gone-1 b  100 frames, 60 min before and 50 after; probably gone' in p.stdout and '2026-10-27  never scanned: too old' in p.stdout, p)
    for name, text in (('cut short', '{"date": '), ('without entries', '{}'), ('a list', '[]')):
        open(os.path.join(root, 'listings', '20261110.json'), 'w').write(text)
        p = look(); check(f'a listing {name} is an error, not silence', p.returncode != 0 and 'unreadable' in p.stderr and 'Traceback' not in p.stderr, p)
    empty = os.path.join(root, 'empty.db'); open(empty, 'w').close()
    p = look('--db', empty); check('an empty ledger file is an error, not silence', p.returncode != 0 and 'not a ledger' in p.stderr, p)
sys.exit(1 if bad else 0)
