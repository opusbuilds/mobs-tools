#!/usr/bin/env python3
"""Does an archive row's Rp/R* agree with the same row's radii and transit depth?

Three routes to one number: pl_ratror, planet radius / star radius, sqrt(pl_trandep). check_ratio() is what mobs_night,
mobs_scan and check_inits use: when pl_ratror is off by more than TOL from BOTH others while those two agree within TOL,
the ratio is the odd one out and the radii value replaces it, said aloud. Transits shallower than MIN_DEPTH are left alone
(unless the ratio is impossible, above 0.5): there pscomppars mixes papers and the published ratios sometimes side with pl_ratror
(Kepler-1868 b, all six at 0.046 to 0.051 against 0.042 from the radii). Depth alone never overrules a ratio (limb
darkening and grazing transits move it). Why: TOI-4427 b, 2026-12-25. Guenther et al. 2026 (AJ 172, 54), Table 4,
prints Rp/R* 0.1073 for both TOI-2578 b and TOI-4427 b; it fits the first (depth 1.151%) and not the second (1.861%).

usage: ratio_audit.py [-v]   lists such rows in pscomppars (-v: the shallow ones too)."""
import csv, io, math, os, sys, urllib.parse
TOL = 0.15
MIN_DEPTH = 0.5   # percent
RE_RS = 6378.1 / 695700.0
RJ_RE = 71492.0 / 6378.1

def check_ratio(ratio, rp_earth, rs_sun, depth_pct, tol=TOL):
    """('ok' | 'suspect' | 'others-disagree' | None when a value is missing, ratio from the radii, sqrt(depth))."""
    if not (ratio and rp_earth and rs_sun and depth_pct) or min(ratio, rp_earth, rs_sun, depth_pct) <= 0: return None, None, None
    a, b = rp_earth * RE_RS / rs_sun, math.sqrt(depth_pct / 100)
    if abs(a / b - 1) > tol: return 'others-disagree', a, b
    off = abs(ratio / a - 1) > tol and abs(ratio / b - 1) > tol
    return ('ok' if not off else 'suspect' if depth_pct >= MIN_DEPTH or ratio > 0.5 else 'off-but-shallow'), a, b

def main():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from mobs_http import _urlopen_retry
    q = ("select pl_name,pl_ratror,pl_rade,st_rad,pl_trandep,pl_imppar,sy_vmag,pl_ratror_reflink,pl_rade_reflink,pl_trandep_reflink "
         "from pscomppars where pl_ratror is not null")
    url = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'})
    rows = list(csv.DictReader(io.StringIO(_urlopen_retry(url, 60).read().decode()))); n = {}
    f = lambda v: float(v) if v else None
    ref = lambda s: s.split('refstr=')[-1].split(' ')[0]
    print(f'{"planet":18} {"ratror":>7} {"Rp/Rs":>7} {"sqrt d":>7} {"b":>5} {"V":>5}  refs (ratio | radius | depth)')
    for r in sorted(rows, key=lambda r: -(f(r['pl_trandep']) or 0)):
        k, d = f(r['pl_ratror']), f(r['pl_trandep'])
        c, a, b = check_ratio(k, f(r['pl_rade']), f(r['st_rad']), d); n[c] = n.get(c, 0) + 1
        if c == 'suspect' or (c == 'off-but-shallow' and '-v' in sys.argv):
            print(f'{r["pl_name"]:18} {k:7.4f} {a:7.4f} {b:7.4f} {r["pl_imppar"][:5]:>5} {r["sy_vmag"][:5]:>5}  '
                  f'{ref(r["pl_ratror_reflink"])} | {ref(r["pl_rade_reflink"])} | {ref(r["pl_trandep_reflink"])}')
    print(len(rows), 'rows with a ratio;', {str(k): v for k, v in n.items()})

if __name__ == '__main__': main()
