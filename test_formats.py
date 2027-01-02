#!/usr/bin/env python3
"""FORMATS.md must name exactly the fields the tools write.
Ledger exports are made and read back; for mobs_scan.py and mobs_night.py, which need the network, the keys are taken from the source.
usage: python3 test_formats.py   (exit 0 = page and tools agree)"""
import ast, json, os, re, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); bad = 0
DOC = open(os.path.join(HERE, 'FORMATS.md')).read()


def section(title):
    return DOC.split(f'\n## {title}\n', 1)[1].split('\n## ', 1)[0]


def documented(text):
    """Every `name` in the first column of the tables in text."""
    return [n for row in re.findall(r'^\| (`.+?) \|', text, re.M) for n in re.findall(r'`(\w+)`', row)]


def check(name, doc, real):
    global bad
    doc, real = set(doc), set(real)
    ok = doc == real and bool(real)
    print(('ok   ' if ok else 'BAD  ') + name + ('' if ok else f'  -> only in the page {sorted(doc - real)}, only in the tool {sorted(real - doc)}'))
    bad += not ok


def dicts(tool, *must):
    """Key sets of every dict literal in tool that has all the keys in must."""
    for n in ast.walk(ast.parse(open(os.path.join(HERE, tool)).read())):
        if isinstance(n, ast.Dict):
            k = {c.value: v for c, v in zip(n.keys, n.values) if isinstance(c, ast.Constant)}
            if all(m in k for m in must):
                yield k


head, entry = section('listings/YYYYMMDD.json').split('Each entry:')
doc = list(dicts('mobs_scan.py', 'scanned'))[0]
check('listing', documented(head), set(doc) | {'not_looked_up'})
check('listing entry', documented(entry), set().union(*dicts('mobs_scan.py', 'target', 'coverage')))

text = section('data/TARGET_YYYYMMDD/night.json'); night = list(dicts('mobs_night.py', 'verdict', 'clauses'))[0]
check('night.json', documented(text), night)
for field in ('ephemeris', 'moon', 'seed', 'comps', 'window', 'expected'):   # the nested ones are described in the second column
    node = next(n for n in ast.walk(night[field]) if isinstance(n, ast.Dict))
    row = re.search(rf'^\| `{field}` \| (.+) \|$', text, re.M).group(1)
    check(f'night.json {field}', re.findall(r'`(\w+)`', row.replace('`null`', '').replace('what `above` would', 'what it would')), [k.value for k in node.keys])

with tempfile.TemporaryDirectory() as d:
    led = lambda *a: subprocess.run([sys.executable, '-I', os.path.join(HERE, 'ledger.py'), '--db', os.path.join(d, 'l.db'), *a], check=True, capture_output=True)
    led('add', '--target', 'X-1 b', '--date', '2026-11-01', '--tmid', '2461346.5', '--tmid-err', '0.001', '--bar-scale', '1.2')
    led('crosscheck', '--id', '1', '--source', 'observer A')
    json.dump({'X-1 b': {'t0': 2461000.5, 'period': 2.0}}, open(os.path.join(d, 'c.json'), 'w'))
    led('export', '--out', d, '--clocks', os.path.join(d, 'c.json'))
    obs = json.load(open(os.path.join(d, 'observations.json')))[0]; cross = json.load(open(os.path.join(d, 'crosschecks.json')))[0]
text = section('observations.json')
check('observations.json', documented(text), obs)
check('observations.json ocMin', re.findall(r'`(\w+)`', text.split('`ocMin`, in minutes:')[1].replace('its `t0`', '')), obs['ocMin'])
check('crosschecks.json', documented(section('crosschecks.json')), cross)
sys.path.insert(0, HERE); import ledger
for field, real in (('status', ledger.STATUSES), ('reason', ledger.REASONS)):
    row = re.search(rf'^\| `{field}` \| (.+) \|$', text, re.M).group(1)
    check(f'observations.json {field} values', re.findall(r'`([\w ]+)`', row), real)
sys.exit(1 if bad else 0)
