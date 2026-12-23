#!/usr/bin/env python
"""Post-reduction check: was the reported Tmid uncertainty the posterior, or a replaced bar?

EXOTIC (WBoM, elca.py `_finalize_ultranest_fit_results`) can replace UltraNest's
posterior stdev with a delta-chi2<=1 dead-point spread that is biased low ~3x
(EXOTIC #1401, diagnosed 2026-09-02). The run log records it in one line:
  "UltraNest uncertainty fallback note: replaced posterior summary error(s) for ... tmid ..."
This script finds the SELECTED final fit in the run log, reports whether that
line fired for tmid, and if so runs tools/indep_tmid.py on the run's own
FinalLightCurve CSV (scout bounds from FinalParams when present) to get the
honest bar. Writes output/<dir>/TMID_BAR_CHECK.txt so the ledger step sees it.

usage: post_run_check.py <inits.json> [--no-refit]
"""
import argparse, glob, json, os, re, subprocess, sys
# Exit codes: 0 no check fired, 1 a check fired (a WARN to read), 2 no run found, 4 this script crashed.
# An uncaught exception would otherwise exit 1 and read as a WARN (a callers' run script treats >= 2 as failure).
def _crash(t, v, tb):
    sys.__excepthook__(t, v, tb); sys.exit(4)
sys.excepthook = _crash

ap = argparse.ArgumentParser()
ap.add_argument('inits'); ap.add_argument('--no-refit', action='store_true')
a = ap.parse_args()

inits = json.load(open(a.inits))
out = inits['user_info']['Directory to Save Plots']
logs = sorted(glob.glob(os.path.join(out, 'Diagnostics', 'EXOTIC_RunLog_*.log')), key=os.path.getmtime)
fps = sorted(glob.glob(os.path.join(out, 'FinalParams_*.json')), key=os.path.getmtime)
csvs = sorted(glob.glob(os.path.join(out, 'working_artifacts', 'FinalLightCurve_*.csv')), key=os.path.getmtime)
if not logs or not fps:
    print(f'post_run_check: no run log / FinalParams under {out}'); sys.exit(2)

fp = json.load(open(fps[-1])).get('FINAL PLANETARY PARAMETERS', {})
reported = fp.get('Mid-Transit Time (Tmid)', '?')
lines = open(logs[-1], errors='ignore').read().splitlines()

# The selected final fit: the LAST block that reports "parameters: fit_method=" with the
# same Tmid central value FinalParams carries; scan the lines after it (to the next block) for the fallback note.
def _central_err(v):
    v = str(v)
    mm = re.search(r'(\d+(?:\.\d+)?)\s*-(\d+(?:\.\d+)?)/\+(\d+(?:\.\d+)?)', v)
    if mm:
        return mm.group(1), (float(mm.group(2)) + float(mm.group(3))) / 2
    mm = re.search(r'(\d+(?:\.\d+)?)\s*\+/-\s*(\d+(?:\.\d+)?)', v)
    return (mm.group(1), float(mm.group(2))) if mm else (None, None)
# 2026-12-13: the selected final fit is the block printed right after "Comp N [selected] (x=X, y=Y)", where N, X, Y come
# from EXOTIC's own "Transit Fit Comparison Star: #N - [X, Y]" line (the one the coverage check uses). Matching the
# FinalParams Tmid text against the log hit the quick per-comparison evaluation fits (a 3-decimal Tmid matched a
# rejected comparison's block; a 4-decimal one matched the chosen star's evaluation, not its final full-resolution
# run), and the last block by position is often a rejected comparison re-printed in the summary. Both misfired on
# experiment runs (hab_dev182_C_NULL, q17_157_A_NULL). Older logs without that pair fall back to the earlier rules.
cands = []; matched = '?'
_tf = [l for l in lines if re.search(r'Transit Fit Comparison Star: #\d+ - \[', l)]
_tm = re.search(r'#(\d+) - \[([\d.]+), ([\d.]+)\]', _tf[-1]) if _tf else None
if _tm:
    _n, _x, _y = _tm.group(1), float(_tm.group(2)), float(_tm.group(3))
    def _is_sel(l):
        mm = re.search(rf'Comp {_n} \[selected\] \(x=([\d.]+), y=([\d.]+)\)', l)
        return bool(mm) and abs(float(mm.group(1)) - _x) < 0.01 and abs(float(mm.group(2)) - _y) < 0.01
    _sel = [i for i, l in enumerate(lines[:-1]) if _is_sel(l)]
    cands = [i + 1 for i in _sel if 'parameters: fit_method=' in lines[i + 1]]
    if _sel and not cands:
        print('post_run_check: WARNING the selected comparison block has no parameters line right after it; '
              'falling back to the older block rules, which misfire on current logs. Inspect the log by hand.')
    matched = f'as the selected final fit of comparison #{_tm.group(1)}'
if not cands:
    m = re.search(r'([\d]+\.[\d]+) \+/- ([\d.]+)', str(reported))
    central = m.group(1) if m else None
    cands = [i for i, l in enumerate(lines) if 'parameters: fit_method=' in l and (central is None or f'Tmid={central}' in l)]
    matched = 'by Tmid (no selected-comparison block)' if central else 'by position (no selected-comparison block)'
if not cands:
    cands = [i for i, l in enumerate(lines) if 'parameters: fit_method=' in l]
    matched = 'by position (last block; no selected-comparison block and no Tmid match)'
fired = None; keys = '-'
if cands:
    i = cands[-1]
    _win = lines[i:i + 30]  # bounded by the next parameters line below; the note sat 6-13 lines down in 2026 logs
    _nxt = [k for k, l in enumerate(_win) if k and 'parameters: fit_method=' in l]
    fb = [l for l in (_win[:_nxt[0]] if _nxt else _win) if 'uncertainty fallback note' in l]
    if fb:
        km = re.search(r'error\(s\) for ([a-z0-9, ]+) using', fb[0])
        keys = km.group(1) if km else '?'
        fired = 'tmid' in keys.split(', ')
    else:
        fired = False

verdict = []
verdict.append(f'reported Tmid: {reported}')
# 2026-12-23 (EXOTIC #1457): builds dev201 to dev242 could stop a refit after a few hundred calls because an earlier fit
# had used the shared UltraNest allowance, and report its near-random midpoint, sometimes with QC PASS. The number that
# shows it is the final fit's effective Tmid sample count: 1 on the known-bad run, 500+ on healthy ones. A stop alone is
# harmless when the samples are there, so only a low count fires. The log's last Gaussianity line is the final fit's
# (checked on 1055 logs); take it first and parse it second, so a line without a count is never replaced by another star's.
_gl = [l for l in lines if 'Tmid Posterior Gaussianity' in l]
_em = re.search(r'effective samples[= ]+(\d+)', _gl[-1]) if _gl else None
_n_eff = int(_em.group(1)) if _em else None
few_samples = _n_eff is not None and _n_eff < 200
if _em:
    verdict.append(f'effective Tmid samples of the final fit: {_n_eff}'
                   + (' -- WARN fewer than 200: the midpoint is not converged, most likely because the sampler was cut off. '
                      'Re-run with "ultranest_max_ncalls": 1000000 in optional_info before quoting anything.' if few_samples else ''))
else:
    verdict.append('effective Tmid samples of the final fit: not printed in this log (fixed Tmid or an older build).')
verdict.append(f'selected-final-fit fallback fired for tmid: {fired}  (replaced keys: {keys}; block matched {matched})')

# Coverage of the comparison the transit fit actually used. WASP-52 b 09-20: EXOTIC chose a
# star with 11 PSF-quality rejects (67/78 frames) over full-coverage stars 0.08% worse on its
# score; the fit ran on 60 points, lost 7 of them in the first half of the transit, went grazing
# and 7 minutes late. A full-coverage comparison put the same night at -0.9 min.
sel = [l for l in lines if 'Transit Fit Comparison Star: #' in l and '[' in l]
if sel:
    sm = re.search(r'#(\d+) - \[([\d.]+), ([\d.]+)\]', sel[-1])
    if sm:
        n, cx, cy = sm.group(1), sm.group(2), sm.group(3)
        # Use the last line that carries the reject counts. Since dev16x EXOTIC prints a second, later line per
        # comparison WITHOUT them, and taking cov[-1] made this whole check vanish silently (TOI-2570 b 2026-10-04:
        # comparison #6 at 63/101 frames, 37 overexposure rejects, and no warning printed).
        cov = [l for l in lines if re.search(rf'Comp {n}\b.*\(x={cx}, y={cy}\).*coverage=', l)]
        # EXOTIC omits psf_quality_rejects / overexposure_rejects when they are zero, so both are optional; a line that
        # carries 'reason=' is a complete per-comparison line even without them.
        def parse(l):
            m = re.search(r'coverage=(\d+) valid frame\(s\) out of (\d+) total', l)
            if not m or ('psf_quality_rejects=' not in l and 'reason=' not in l):
                return None
            pr = re.search(r'psf_quality_rejects=(\d+)', l); ov = re.search(r'overexposure_rejects=(\d+)', l)
            return int(m.group(1)), int(m.group(2)), int(pr.group(1)) if pr else 0, ov.group(1) if ov else None, bool(pr)
        parsed = [r for r in (parse(l) for l in cov) if r]
        # Prefer the last line that carries reject counts: later stages repeat the comparison WITHOUT them, which reads
        # as 'zero rejects' and hid a 37-frame overexposure (TOI-2570 10-04) twice. Count-free lines only as a fallback.
        cms = [r for r in parsed if r[4]] or parsed
        if cms:
            a_, b_, rej, over, _ = cms[-1]
            line = f'transit-fit comparison #{n} ({cx},{cy}): coverage {a_}/{b_} frames, {rej} PSF rejects' + (f' ({over} of them overexposure)' if over else '')
            if a_ < 0.9 * b_:
                line += ' -- WARN partial-coverage comparison; the fit lost frames. Refit with a full-coverage comparison before quoting Tmid.'
            if over and int(over) > 0.1 * b_:
                line += ' -- WARN the comparison saturates in over a tenth of the frames.'
            verdict.append(line)
            # 2026-11-08, informational only (no WARN, and a prefix bet_inclusion.py / inclusion_check.py do not read):
            # split the selected comparison's lost frames into those even the best-covered comparison lost (likely
            # frame-wide: cloud, pointing; counts only, so not proof the frames are the same ones) and the rest
            # (comparison-specific: PSF rejects, saturation, edge). The partial-coverage WARN
            # above cannot tell them apart; on four 2026 nights it fired on cloud alone.
            per = {}
            for l in lines:
                mm = re.search(r'Comp (\d+)\b.*\(x=([\d.]+), y=([\d.]+)\).*coverage=', l)
                r = parse(l) if mm else None
                if r and (r[4] or mm.group(1) not in per):
                    per[mm.group(1)] = r
            if per:
                best = max(r[0] for r in per.values())
                verdict.append(f'coverage breakdown: {b_ - best} of {b_} frames missing even from the best-covered comparison '
                               f'(likely frame-wide), {best - a_} more missing from the selected one only (comparison-specific); '
                               f'best comparison {best}/{b_}, {len(per)} comparisons read'
                               + (' (one comparison only: the split is not informative)' if len(per) == 1 else ''))
        else:
            verdict.append(f'transit-fit comparison #{n} ({cx},{cy}): COULD NOT READ its coverage from the log (format changed?); check it by hand before quoting Tmid.')
    else:
        verdict.append('transit-fit comparison: COULD NOT PARSE the selected-comparison line from the log; check coverage by hand.')
else:
    verdict.append('transit-fit comparison: no "Transit Fit Comparison Star" line in the log; coverage not checked.')

# Do the per-point errors match the scatter? The posterior bar scales with them. MObs HAT-P-32 b 9/21 at gain 53.6:
# median error 0.36%, residual scatter 0.68%, chi2/dof 3.8, so the bar was ~1.9x too small; at gain 1 it was ~6x too big
# (EXOTIC #1417). beta is the time-averaging factor: binned-residual rms over the white-noise expectation, averaged over
# bin sizes 2-10; beta > 1 means correlated noise that no per-point rescale captures. Informational: exit code unchanged.
if csvs:
    try:
        import numpy as np
        hdr = [l for l in open(csvs[-1]) if l.startswith('#') and 'Uncertainty' in l][-1].lstrip('# ').strip().split(',')
        cols = [hdr.index('Flux'), hdr.index('Uncertainty'), hdr.index('Model')]
        f, e, mo = np.genfromtxt(csvs[-1], delimiter=',', comments='#', usecols=cols, ndmin=2).T
        ok = np.isfinite(f) & np.isfinite(e) & np.isfinite(mo) & (e > 0)
        if (~ok).any():
            verdict.append(f'noise: dropped {int((~ok).sum())} rows with non-finite values or zero error before the check.')
        f, e, mo = f[ok], e[ok], mo[ok]
        if len(f) <= 8:
            raise ValueError(f'only {len(f)} usable points')
        r = f - mo; n = len(r); chi = float(((r / e) ** 2).sum() / (n - 4))
        betas = []
        for N in range(2, 11):
            k = n // N
            if k >= 5:
                b = r[:k * N].reshape(k, N).mean(1)
                betas.append(np.std(b) / (np.std(r) / np.sqrt(N) * np.sqrt(k / (k - 1))))
        beta = float(np.mean(betas)) if betas else float('nan')
        noise_vals = {'scatter_pct': 100*float(np.std(r)), 'bar_scale': float(np.sqrt(chi))}
        line = (f'noise: {n} points, median error {100*np.median(e):.3f}%, residual scatter {100*np.std(r):.3f}%, '
                f'chi2/dof {chi:.2f} (errors x{np.sqrt(chi):.2f} to match), beta {beta:.2f}')
        if chi > 2.25 or chi < 0.25:
            line += f' -- WARN the per-point errors are off by more than 1.5x; the Tmid bar is off by about x{np.sqrt(chi):.1f} too (scale it before quoting).'
        if beta > 1.3:
            line += ' -- WARN correlated residuals (beta > 1.3): the bar is too small even after a per-point rescale.'
        verdict.append(line)
    except Exception as ex:
        verdict.append(f'noise: COULD NOT READ the final light curve ({type(ex).__name__}: {ex}); check chi2/dof by hand.')

if fired and not a.no_refit and csvs:
    bounds = fp.get('Pre-UltraNest LM boundary scout final bounds')
    cmd = [sys.executable, os.path.join(os.path.dirname(__file__), 'indep_tmid.py'), a.inits, csvs[-1], '--nwalk', '40', '--nstep', '4000']
    if bounds: cmd += ['--bounds', bounds if isinstance(bounds, str) else json.dumps(bounds)]
    # If the pipeline sampled a0/a2 (not fixed), refit with the baseline free too.
    if 'fixed' not in str(fp.get('Baseline flux (a0)', '')): cmd.append('--free-baseline')
    r = subprocess.run(cmd, capture_output=True, text=True)
    keep = [l for l in r.stdout.splitlines() if l.startswith(('tmid', '# EXOTIC', '# best-fit', '# points'))]
    verdict.append('INDEPENDENT REFIT (indep_tmid.py):')
    verdict += ['  ' + l for l in keep] or ['  refit failed: ' + r.stderr[-400:]]
    verdict.append('QUOTE THE INDEPENDENT POSTERIOR BAR, NOT THE REPORTED ONE.')
elif fired:
    verdict.append('replaced bar detected; refit skipped (--no-refit or no CSV). Do NOT quote the reported bar.')
elif few_samples:
    verdict.append('too few effective samples in the final fit: do NOT quote the reported midpoint or bar.')
elif fired is False:
    verdict.append('reported bar is the posterior summary; safe to quote.')
else:
    verdict.append('could not locate the selected final fit in the log; inspect manually.')

# One line with the values a ledger row takes, all from FinalParams' headline (posterior) entries and the
# noise check above. The log's 'Radius Ratio' line is the best-fit estimate, not the headline; copying it by
# hand put the wrong Rp/Rs in rows 209-211 (2026-12-12). Copy from this line instead.
try:
    lt, le = _central_err(reported)
    lr, _ = _central_err(fp.get('Ratio of Planet to Stellar Radius (Rp/R*)', ''))
    nv = globals().get('noise_vals')
    warned = any('WARN' in v for v in verdict)
    if few_samples:
        verdict.append('ledger: none printed (too few effective samples; re-run first).')
    elif fired is False and lt and nv:
        rp = f'--rprs {lr} ' if lr else ''
        line = (f'ledger: --tmid {lt} --tmid-err {le:.6g} --bar-scale {nv["bar_scale"]:.2f} '
                f'{rp}--scatter {nv["scatter_pct"]:.3f}')
        if not lr:
            line += '  (Rp/R* not parsed from FinalParams; fill --rprs by hand from its headline)'
        if warned:
            line += '  (a WARN above applies: read it before using these values)'
        verdict.append(line)
    elif fired:
        verdict.append('ledger: none printed (replaced bar; take tmid and its error from the independent refit).')
    elif fired is None:
        verdict.append('ledger: none printed (the selected final fit was not found in the log; check the bar by hand).')
    else:
        verdict.append('ledger: none printed (could not read FinalParams Tmid or the noise check); fill by hand from FinalParams.')
except Exception as ex:
    verdict.append(f'ledger: could not build the line ({type(ex).__name__}: {ex}); fill by hand from FinalParams.')

text = '\n'.join(verdict)
open(os.path.join(out, 'TMID_BAR_CHECK.txt'), 'w').write(text + '\n')
print(text)
sys.exit(1 if fired or few_samples else 0)
