#!/usr/bin/env python3
"""How much a neighbour's light shrinks a planet's transit in MicroObservatory frames.

EXOTIC does not correct for other stars inside the aperture. Published Rp/R* values usually are corrected. For each planet this
sums the Gaia DR3 G flux of every other star within --radius arcsec of the host and prints the size the telescope should see:
Rp/R* seen = published / sqrt(1 + F_others / F_host). G is close to MObs's Clear filter, not equal to it.
The host is the source within 12 arcsec of the archive position whose G matches the archive's (0.5 mag), not simply the brightest:
HAT-P-1 b orbits the fainter star of its pair. No match means no answer. Gaia's epoch 2016 is ignored: fast stars need care.

usage: dilution.py [--radius 15] [--min 0.02] PLANET [PLANET ...]   |   --ledger [--db FILE]   (every target in a ledger)"""
import argparse, csv, io, math, os, sqlite3, sys, urllib.parse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mobs_http import _urlopen_retry

def tap(tries, timeout, url, **q):
    return list(csv.DictReader(io.StringIO(_urlopen_retry(url + urllib.parse.urlencode(q), timeout, tries).read().decode())))

def companions(ra, dec, radius, gmag, tries=3, timeout=90):
    """(host flux, [(sep arcsec, flux ratio, G)]) from Gaia DR3 at IRSA."""
    r = max(radius, 12) + 12
    rows = tap(tries, timeout, 'https://irsa.ipac.caltech.edu/TAP/sync?', FORMAT='csv', QUERY='select ra,dec,phot_g_mean_mag,phot_g_mean_flux from gaia_dr3_source '
               f"where contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},{r / 3600}))=1")
    s = [((float(x['ra']) - ra + 180) % 360 - 180 + ra, float(x['dec']), float(x['phot_g_mean_mag']), float(x['phot_g_mean_flux'])) for x in rows if x['phot_g_mean_flux'] and x['phot_g_mean_mag']]
    sep = lambda a, b: 3600 * math.hypot((a[0] - b[0]) * math.cos(math.radians(b[1])), a[1] - b[1])
    near = [x for x in s if sep(x, (ra, dec)) <= 12 and gmag is not None and abs(x[2] - gmag) <= 0.5]
    if not near: return None, []
    host = min(near, key=lambda x: sep(x, (ra, dec)))
    return host[3], sorted((sep(x, host), x[3] / host[3], x[2]) for x in s if x is not host and sep(x, host) <= radius)

def note(ra, dec, rprs, gmag, floor=0.03, radius=6):
    """One line for a night's log when close neighbours add more than `floor` of the host's light, else ''. mobs_night uses it.
    6 arcsec is about one MObs pixel: such a star is inside any aperture. Farther ones depend on the aperture; see the table."""
    host, comp = companions(ra, dec, radius, gmag, 1, 60); tot = sum(x[1] for x in comp)
    if host is None: return '  (no Gaia star of matching brightness at the archive position; companion light not checked)'
    if tot <= floor: return ''
    return (f'  COMPANION LIGHT: other stars within {radius:g} arcsec add {tot:.3f} of the host\'s light (Gaia G). EXOTIC does not correct for it: a true '
            f'Rp/R* {rprs:.4f} looks like {rprs / math.sqrt(1 + tot):.4f} here (depth x {1 / (1 + tot):.2f}), if the archive value is the corrected one')

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('planet', nargs='*'); ap.add_argument('--radius', type=float, default=15); ap.add_argument('--min', type=float, default=0.0)
    ap.add_argument('--ledger', action='store_true')
    ap.add_argument('--db', default=next((d for d in ('ledger.db', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ledger.db')) if os.path.exists(d)), 'ledger.db'))
    a = ap.parse_args()
    names = a.planet
    if a.ledger:
        db = sqlite3.connect('file:' + os.path.abspath(a.db) + '?mode=ro', uri=True)
        names = [r[0] for r in db.execute("select distinct target from reductions order by target")]
    print(f'{"planet":16} {"others/host":>11} {"Rp/R* publ":>10} {"seen":>7} {"depth x":>8}  neighbours within {a.radius:g} arcsec (sep, G, flux ratio)')
    for n in names:
        c = tap(3, 90, 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?', format='csv', query="select ra,dec,pl_ratror,sy_gaiamag from pscomppars where pl_name='%s'" % n.replace("'", "''"))
        if not c: print(f'{n:16} not in the archive'); continue
        c = c[0]; host, comp = companions(float(c['ra']), float(c['dec']), a.radius, float(c['sy_gaiamag']) if c['sy_gaiamag'] else None)
        if host is None: print(f'{n:16} no Gaia star of matching brightness at the archive position'); continue
        tot = sum(x[1] for x in comp)
        if tot < a.min: continue
        k = float(c['pl_ratror']) if c['pl_ratror'] else None
        print(f'{n:16} {tot:11.3f} {f"{k:.4f}" if k else "-":>10} {f"{k / math.sqrt(1 + tot):.4f}" if k else "-":>7} {1 / (1 + tot):8.3f}  ' +
              '; '.join(f'{s:.1f}" G{g:.1f} {f:.3f}' for s, f, g in comp if f >= 0.003))

if __name__ == '__main__': main()
