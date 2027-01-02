#!/usr/bin/env python3
"""mobs_scan.py must never replace a saved night with less than it had. The MObs page and the archive are stubbed; no network.
usage: python3 test_mobs_scan.py   (exit 0 = behaves)"""
import contextlib, io, json, os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); bad = 0
root = tempfile.mkdtemp(); os.environ['MOBS_ROOT'] = root; os.environ.pop('MOBS_CLOCKS', None)
import mobs_scan
ROW = {'pl_name': 'HAT-P-32 b', 'pl_orbper': 2.150008, 'pl_tranmid': 2456819.856194, 'pl_orbpererr1': 1e-7, 'pl_tranmiderr1': 1e-4, 'pl_trandur': 3.1,
       'pl_ratror': 0.15, 'pl_radj': None, 'st_rad': None, 'pl_trandep': None, 'sy_vmag': 11.4}
mobs_scan.lookup = lambda name, cache: ROW
path = os.path.join(root, 'listings', '20261203.json')


def scan(names, night='261203'):
    mobs_scan._ua_urlopen = lambda *a, **k: io.BytesIO(' '.join(f'ImageDirectory/{n}.FITS' for n in names).encode())
    sys.argv = ['mobs_scan.py', night]; o = io.StringIO()
    with contextlib.redirect_stdout(o): mobs_scan.main()
    return o.getvalue()


def check(name, ok, detail=''):
    global bad
    print(('ok   ' if ok else 'BAD  ') + name + ('' if ok else '  -> ' + repr(detail))); bad += not ok


frames = [f'HATP-32261203{6 + i // 12:02d}{i % 12 * 5:02d}00' for i in range(60)]; later = [f'M-31261210{i:02d}0000' for i in range(12)]
o = scan(frames + later); first = open(path).read()
check('a night is saved', json.loads(first)['entries'][0]['frames'] == 60, first)
o = scan(later); check('a night that has left the listing is not overwritten', open(path).read() == first and 'not in the listing' in o, o)
o = scan([]); check('a page without filenames is not an empty night', open(path).read() == first and 'unreachable' in o, o)
o = scan(frames[:20] + later); check('a scan with fewer frames does not replace the saved one', open(path).read() == first and 'kept the saved' in o, o)
o = scan(frames + ['HATP-32261203110100'] + later); check('a scan with more frames does', json.load(open(path))['entries'][0]['frames'] == 61, o)
o = scan(['M-31261201010000'] + later); check('a night inside the listing with no planet is not taken for a lost one', 'kept the saved' in o, o)
o = scan(['M-31261201010000'] + later, '261205'); check('and is saved as empty when nothing was saved before', json.load(open(path.replace('1203', '1205')))['entries'] == [], o)
sys.exit(1 if bad else 0)
