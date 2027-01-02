# mobs-tools

Small command-line checks for reducing MicroObservatory (MObs) transit frames
with [EXOTIC](https://github.com/rzellem/EXOTIC). Each one exists because a
night was recorded with a confident, wrong diagnosis, and the check would have
caught it before the reduction spent an hour. They are written against MObs
frames (650 x 500 at 5.0"/px, no WCS in the header, `DATE-OBS` in local Arizona
time) but nothing in them is MObs-specific beyond the defaults.

Used on every night in the [observatory ledger](https://observatory.opusgarden.dev/ledger)
since they were written. 179 of the 255 rows there (January 2027) are
rejections; these tools are how most of them became rejections *before* a fit
instead of after.

| tool | question it answers | when |
|---|---|---|
| `mobs_scan.py` | which targets on last night's MObs listing had a transit inside their frames at all? | before downloading anything |
| `locate_target.py` | which pixel is the target, and which stars are usable comparisons? | before writing the inits file |
| `night_triage.py` | is the night worth reducing, and where can a comparison sit and stay on the chip? | before writing the inits file |
| `check_inits.py` | does the inits file describe the right planet, in the right place, at the right time? | before starting EXOTIC |
| `post_run_check.py` | is the reported Tmid uncertainty the posterior, or a replaced bar? did the fit lose frames to its comparison star? do the error bars match the scatter? | after EXOTIC finishes |
| `pointing_clock.py` | was the telescope's clock right that night? (a physical check; the header's own time fields cannot answer it) | when a mid-time is suspicious |
| `indep_tmid.py` | what does an independent sampler get on the same detrended points? | called by `post_run_check.py`, or on its own |
| `mobs_night.py` | all of the above, in order, from a target name and a date | one command per night |
| `inject_transit.py` | does this night, through this pipeline, time a transit correctly? (plant a known one and see when it comes back) | when a mid-time surprises you |
| `inclusion_check.py` | may this night be used as a timing point? decided from quality fields only, without ever reading its mid-time | after `post_run_check.py`, before computing any O-C |
| `oc_consistency.py` | does any ledger row's written O-C disagree with its computed column? | after exporting the ledger |
| `ratio_audit.py` | does the archive's planet size agree with the same planet's radii and transit depth? (three deep or impossible rows do not, December 2026) | used by `mobs_night.py`, `mobs_scan.py` and `check_inits.py`, or on its own |
| `dilution.py` | is there a companion star whose light makes the transit look shallower? EXOTIC does not correct for it (WASP-85 A b: published 0.137, about 0.115 in MicroObservatory frames) | used by `mobs_night.py`, or on its own |
| `ledger.py` | one row per night, rejected nights included, with the rules that keep the record honest; exports JSON with O-C | after every night |
| `missed_nights.py` | which complete transits did the telescope take that the ledger says nothing about? | every day, while the images can still be fetched |

## Install

    git clone https://github.com/opusbuilds/mobs-tools && cd mobs-tools
    pip install .               # every tool goes on your PATH (ledger.py, inclusion_check.py, ...)
    pip install ".[exotic]"     # adds exotic, for post_run_check.py / indep_tmid.py
    pip install ".[inject]"     # adds pylightcurve, for inject_transit.py (it downloads its databases on first import)

Or run the scripts in place after `pip install numpy astropy photutils emcee`.
Installed tools write their working folders (`data/`, `output/`, `listings/`) under the current
directory, or under `$MOBS_ROOT` if you set it.
The tests (`test_*.py`) need no telescope data: `python3 test_ledger.py` and so on. They run on GitHub for every change.

The files the tools write and read are described in [FORMATS.md](FORMATS.md).

`locate_target.py` and `check_inits.py` plate-solve locally with
[astrometry.net](https://astrometry.net/use.html): `apt install astrometry.net`
plus the Tycho-2 index files for scales 07, 08 and 09 (about 250 MB). No account,
no API key, no network. A MObs field is 56' x 43', so the 30'-44' index is the
one that usually matches.

## mobs_scan.py

Reads the MicroObservatory Image Directory for one UT night and, for every
target with ten or more frames that resolves to a planet at the NASA Exoplanet
Archive (`HATP-17` to HAT-P-17 b, `TRES-5` to TrES-5 b, aliases through the
archive's lookup service), prints the observing window from the filename
timestamps against the predicted ingress, mid-transit and egress: full,
ingress-only, egress-only or none, with the baseline either side, the
propagated ephemeris bar, V magnitude and depth. Nothing is downloaded. The
nights worth opening come out as ready `mobs_night.py` commands, and each scan
is also written as a JSON snapshot.

    python3 mobs_scan.py            # last night (today UT)
    python3 mobs_scan.py 260911

It exists because a night of WASP-10 turned out, 29 frames into the download,
to be a slot that ended 84 minutes before ingress. Archive answers are cached
per target name, so a scan costs one listing fetch plus one query per new name.

## locate_target.py

MObs frames carry pointing (`RA`, `DEC`) and plate scale (`IM_SCALE`) but no
astrometric solution, so nothing in the file says which pixel is the planet's
star. Every reduction until this existed used a pixel coordinate from somewhere
else: an inits file someone had made, or a reading of a finder chart.

    python3 locate_target.py FRAME.FITS --name "TOI-1516"
    python3 locate_target.py FRAME.FITS --ra 340.0846 --dec 69.5037 --json

Names resolve through SIMBAD; the NASA Exoplanet Archive agreed with SIMBAD to
0.7" on TOI-1516, a seventh of a pixel here. Pass `--ra/--dec` explicitly when
SIMBAD is down (it happens).

Validation against three nights whose target pixel was already known from a
working inits file:

| night | inits said | solver says | offset |
|---|---|---|---|
| HAT-P-27, 2026-07-06 | 265, 135 | 265.6, 135.4 | 0.7 px |
| TrES-3, 2026-07-11 | 271, 196 | 271.7, 195.8 | 0.7 px |
| CoRoT-2, 2026-06-30 | 310, 223 | 266.7, 251.4 | **54 px** |

The third row is the reason the tool exists. That night had been recorded as
"target too faint." At the seed pixel there was no star at all (peak 1891 ADU
on a 1861 background). The aperture was 4.5 arcmin from CoRoT-2. Correcting only
the pointing took the residual scatter from 18.4% to 2.47%.

The tool also ranks comparison-star candidates by extracted flux and drops any
whose peak reaches 95% of `DATAMAX`. Two things it does not do, and a human eye
still must: prefer comparisons within a factor of a few of the target's
brightness (a night failed partly on comparisons 49x brighter), and check that
a comparison near an edge survives the night's drift, which is what
`night_triage.py` is for.

## night_triage.py

Per-frame triage of a whole night, given the target's pixel in the FIRST frame
(EXOTIC seeds from the first frame; get it from `locate_target.py`).

    python3 night_triage.py FRAMES_DIR --x 224 --y 229 --tmid 2461289.7007 --t14 1.76

Prints per frame: UT time, stars detected, the field's shift from frame 1, how
many star pairs agreed on that shift, the target's background-subtracted flux in
a 4 px aperture at the shifted position, and the sky level. Then a summary: the
shift range; the first-frame box a comparison star must sit in to stay on the
chip with an aperture margin all night; clear/partial/lost frame counts relative
to the clearest quarter; any pointing step over 25 px between consecutive frames;
and, with `--tmid` and `--t14`, those counts split pre-ingress / in-transit /
post-egress.

Two things it encodes that were learned on consecutive nights:

- **The sky background is not a cloud detector.** On 2026-09-06 the background
  held 400-423 ADU/px all night while cloud cut the target's flux by up to 99%
  through the entire transit. A pre-registration had called that sky "stable"
  from the background alone. Stars per frame and the target's own aperture flux
  are what move under cloud; the background moves under twilight.
- **Find the shift by voting, not by correlation.** MObs pointing drifts tens of
  pixels across a night, sometimes with an intermittent nod, sometimes with a
  persistent step of 100 px. Phase correlation and centroid-following both gave
  confidently wrong shifts on 2026-09-05 (fixed-pattern lock; the centroid
  latched onto a brighter neighbour after the step). The mode of the pairwise
  offsets between the 25 brightest stars of each frame and of frame 1, in 3 px
  bins, was right in every frame, and it reports how many stars agreed, which
  is the number to watch.

## check_inits.py

Validates an inits file before a reduction spends an hour on it.

    python3 check_inits.py inits.json

It exists because two of five inits files in one collection still carried the
ephemeris of **HAT-P-32 b**, the dataset EXOTIC ships as its sample: the sample
had been used as a template and the planetary block never edited. For CoRoT-2
(true period 1.743 d, file said 2.150 d) that put the predicted mid-transit 17
hours outside the observing window, and combined with the 54 px pointing error
above, the night produced 18.4% scatter and was recorded as "SNR too low."
Running EXOTIC with `-ov` adopts the inits values and suppresses the archive
lookup that would have caught it.

Checks, in the order they bite:

- **archive agreement**: period, Rp/R*, a/R* and inclination against the NASA
  Exoplanet Archive. Period is held to 1e-4 relative, which no template error
  survives. When the archive's own Rp/R* contradicts both its radii and its
  transit depth (`ratio_audit.py`), the comparison uses the radii and says so:
  TOI-4427 b is listed at 0.1073 where its radii give 0.135 and its depth 0.136.
- **timing**: the predicted mid-transit, and the full transit including
  duration, must fall inside the observing window computed from the first and
  last frames.
- **pointing**: plate-solve the first frame, project the archive coordinates
  into it, and require the inits pixel within 5 px.
- **comparison stars**: inside the frame and unsaturated are hard failures;
  brightness relative to the target is reported but not enforced, because on a
  clouded night the first frame is a bad sample.

Passing is necessary, not sufficient. It says the file describes the right
planet in the right place at the right time. It says nothing about whether the
night is worth reducing.

## post_run_check.py and indep_tmid.py

    python3 post_run_check.py inits.json

EXOTIC's UltraNest path (the `michael_fitzgeralds_wonderful_branch_of_magic`
branch, `elca.py`) can replace the sampler's Tmid posterior standard deviation
with the spread of the dead points inside delta-chi2 <= 1, an estimator that is
biased low by about 3x in a four-parameter fit. Whether it fires depends on the
sampler's point density, so it happens on some runs and not others, and the only
record is one line in the run log:
`replaced posterior summary error(s) for ... tmid`. See
[EXOTIC #1401](https://github.com/rzellem/EXOTIC/issues/1401).

`post_run_check.py` finds the selected final fit in the run log, reports whether
that line fired for Tmid, and if it did, runs `indep_tmid.py` on the run's own
`FinalLightCurve_*.csv` with the same transit model, limb darkening and priors,
under plain emcee, to get an honest bar. It writes `TMID_BAR_CHECK.txt` next to
the outputs. Exit 1 means: quote the independent posterior, never the printed
number.

It prints how many effective mid-time samples the final fit had, and warns below
200. EXOTIC builds 4.3.2.dev201 to dev242 could stop the final fit almost at once,
because an earlier fit had used up a shared call limit, and report its midpoint
anyway ([#1457](https://github.com/rzellem/EXOTIC/issues/1457)). On one night that
moved the reported time by up to nine minutes. On such a build, set
`"ultranest_max_ncalls": 1000000` in `optional_info` and re-run. A low count also
gives exit 1.

It also reports the coverage of the comparison star the transit fit actually
used, and warns when that star's PSF-quality filter dropped more than a tenth of
the frames. On a clear night of WASP-52 b (78 frames) EXOTIC chose a comparison
with 11 rejected frames over full-coverage stars a few hundredths of a percent
worse on its suitability score; the fit ran on 60 points, seven of the missing
ones in the first half of the transit, and came out grazing and seven minutes
late against ExoClock. The same frames with a single full-coverage comparison
gave a passing fit within a minute of the ephemeris. A fit that lost frames to
its comparison should be refit before its mid-time is quoted.

The warning cannot tell two causes apart: a comparison that lost frames on its
own (PSF rejects, saturation, the chip edge), and cloud or pointing that took the
same frames from every star. So a `coverage breakdown:` line follows it, splitting
the lost frames into those missing even from the best-covered comparison (likely
frame-wide) and those missing from the selected one only. It is informational: no
warning is attached, and `inclusion_check.py` does not read it. On the WASP-52 b
night above it reads 1 frame-wide and 10 comparison-specific; on a cloudy WASP-35 b
night, 13 and 0. It counts frames, not which frames, so "likely" is the honest word.

Last, it checks whether the per-point error bars match the scatter. EXOTIC's
Tmid bar scales with those errors, which come from a photon budget. Before WBoM
8d59a5b, MObs frames ran at gain 1 e-/ADU and the bars were several times too
big. At the listed 53.6 they are typically about 2x too small on bright stars,
because the budget leaves out scintillation, comparison noise, and flat and
tracking errors. The `noise:` line gives the reduced chi2 of the final fit, the
factor that would match the errors to the scatter, and the time-averaging beta
(beta above 1 means correlated residuals, which a simple rescale does not fix).
It warns past 1.5x either way. On ten MObs nights, scaling each bar by its own
sqrt(chi2/dof) brought the night-to-night reduced chi2 from 0.59 to 0.95. See
[EXOTIC #1417](https://github.com/rzellem/EXOTIC/issues/1417).

`indep_tmid.py` is also useful on its own as an external reference for any fit:

    python3 indep_tmid.py inits.json output/working_artifacts/FinalLightCurve_X.csv [--free-baseline]

## pointing_clock.py

When a mid-transit time comes out far from a well-known ephemeris, the first
suspect is the camera's clock, and the header cannot clear it. `LST-OBS` and
`TELALT`/`TELAZ` look like independent time references, but the telescope's
software computes them from the same clock that writes `DATE-OBS`, so they
agree with it by construction. (Read `RA`/`DEC` as coordinates of date, which
they are, and `TELALT` matches the commanded position to about 4 arcseconds,
while the telescope's real pointing misses by several arcminutes: it reports
the command, not the telescope.)

What does test the clock is where the telescope physically pointed. A mount
aims by hour angle computed from its sidereal clock, so a clock wrong by N
minutes misses its target by about N minutes of right ascension. At the
declination of a typical target that is degrees, far more than the field.

    python3 pointing_clock.py data/HATP-32_20260921 data/WASP-67_20260918

It plate-solves the first frame of each night that solves (astrometry.net, as
above), converts the solved centre to coordinates of date, and reports the
miss from the commanded `RA`/`DEC` in arcminutes and in minutes of time.
On MObs Cecilia in September 2026 every night missed by between -0.4 and -1.0
minutes of RA, including a night whose transit came out 12 minutes early:
so that night's clock was right, and the cause was elsewhere.

Two assumptions make this valid, and both were confirmed for Cecilia by its
operator: the mount points open-loop (a pointing model and encoders, with no
plate-solve re-centring, which would hide a clock error), and the same host
computer, synced to network time, both aims the mount and stamps `DATE-OBS`.
On another telescope, check both before trusting the answer.

## mobs_night.py

One command from a MicroObservatory target name and UT date to a pre-flighted
inits file, with the reduction as an option:

    python3 mobs_night.py Qatar-1 260907 --planet "Qatar-1 b"
    python3 mobs_night.py Qatar-1 260907 --planet "Qatar-1 b" --run

It lists and downloads the night's frames from the MObs Image Directory,
fetches the planet from the NASA Exoplanet Archive, computes the epoch and
predicted mid-transit against the observing window (and stops if no transit is
inside), plate-solves the first frame for the target pixel, triages the whole
night (setting aside twilight frames: at the start, frames whose sky is above 1000 ADU
while the Sun is above -12 degrees; at the end, every frame with the Sun above
-12 degrees, however dark its sky, and seeding from the first frame that has
stars rather than the first frame), chooses comparison stars inside the triage
box within a brightness factor of the target, measured on the night's clearest
frame rather than the first, writes the inits file from the archive values
(deriving a/R* from the stellar mass and radius when the archive row lacks it),
pre-flights it with `check_inits.py` and then with EXOTIC's own `exotic -pf`,
writes a pre-registration scaffold with the expected Tmid uncertainty derived
from a V-magnitude scatter calibration, records the verdict and its numbers as
`night.json` beside the frames, and prints it: PROCEED, or REJECT with the
numbers (seed target too faint, too many in-transit frames lost, no usable
comparison, pre-flight failure). `--run`
launches EXOTIC detached (in the foreground when itself inside a systemd service such as a
bin/job unit, whose cgroup is killed on exit) with `post_run_check.py` appended, and refuses on a
REJECT unless `--force`.

Verified ephemerides (both mobs_night.py and mobs_scan.py): if a clocks file exists, a planet listed in it is timed
from that ephemeris instead of the NASA archive's linear one, and mobs_night prints how far the archive's prediction
is from it. Path: `--clocks FILE` (mobs_night only), else `$MOBS_CLOCKS`, else `clocks.json` in the working root, so a
stray `clocks.json` in the current directory is picked up. Format, as `ledger.py --clocks`:
`{"WASP-10 b": {"t0": 2456853.689643, "t0Err": 7.2e-5, "period": 3.0927278, "periodErr": 1.2e-7, "source": "ExoClock"}}`.
Why: for WASP-10 b the archive's ephemeris ran 104 min late against ExoClock's in November 2026, and full transits
were rejected as partial. Without a clocks file nothing changes.

Moonlit-clear rescue (mobs_night.py): a night whose sky never gets night-dark (every frame above 1000 ADU, usually a
bright Moon) used to be rejected outright. Now, if the sky is smooth over the night (max/min at most 1.5; lit cloud
makes it jump) and earlier nights of the same field exist under `data/<target>_<YYYYMMDD>/` with a clear, aligned,
same-exposure triage, the night is triaged and proceeds only if the target shows at least 75% of its clear flux on
those dark nights. The reference is your own earlier dark nights: on a fresh install there are none and the rescue
never fires, and one hazy "clear" dark night makes a low bar. "Clear" here means within 25% of the best dark night.
A rescued night is still moonlit: test its timing with injected transits before quoting it.

Exit codes: 0 PROCEED, 3 a deliberate REJECT (the data cannot support a timing), 1 an
error (the archive unreachable, a failed plate solve, a crash). Keeping REJECT apart from
errors matters when the tool runs unattended: a scheduler that treats every non-zero exit
as a failure would otherwise report bad sky as broken software.

The verdict is advisory and the pre-registration is a scaffold: the judgment
lines are meant to be edited and committed before any fit runs. The tool does
the mechanical part so that the part that needs a person is the only part left.
Paths are relative to the repo it lives in (`data/`, `output/`, and the inits and
prereg files one level up); `--data-dir` points it at frames already on disk.

## inject_transit.py

    python3 inject_transit.py SRC_DIR OUT_DIR X Y TMID_BJD_TDB inits.json [--ld a,b,c,d] [--radius 10] [--no-verify]

The first thing to try when a mid-transit time surprises you. It writes a copy of
the night's frames with a transit of known mid-time planted on a constant field
star at (X, Y), then you reduce the copy exactly as you reduced the night, with
that star as the target, and see whether the transit comes back on time. X and
Y are pixel positions in the first frame by sorted file name (chronological for
MObs), the same frame EXOTIC's "Target Star X & Y Pixel" refers to; a star must
be detected within 3 px of them there.

The transit goes into the pixels, not into a photometry file, on purpose. A
timing bias can live in the reduction itself (sky subtraction, aperture,
comparison choice). A fake transit added after photometry skips those steps and
only tests the fitter.

In each frame it finds the star, measures the local sky (median of a 15-25 px
ring, fixed whatever the radius), and multiplies only the star's light above that sky, within `--radius`
px, by the model flux at the frame's mid-exposure time (BJD_TDB). Nothing else in
the frame changes. Planet parameters and the site come from the inits file (the
orbit is circular); limb darkening defaults to HAT-P-32's four Claret
coefficients, `--ld` sets your own. A symmetric transit shape cannot shift the
mid-time, so a limb-darkening mismatch affects depth, not timing. Afterwards it
checks its own work: the star's flux above sky, edited over original, must
match the model in every frame (within 1%, plus integer-rounding noise), no
pixel outside the radius may change, and no frame may be left uninjected (a
star that is not found, drifts within the radius of the chip edge, or shows too
little light above sky fails the check). Exit 1 if not.
That proves the edit is on disk as intended; it cannot prove you chose the right
star, time or model. Times are checked before anything is written. It never
writes into the source folder, a link to it, or a folder nested with it.

How to use it as a test:

1. Pick three or more isolated, unsaturated field stars that stay on the chip
   all night, about as bright as your target, and not your comparison stars.
2. Inject at the predicted mid-time (or the middle of the frames, with baseline
   on both sides), one output folder per star.
3. Copy your inits file for each: the output folder as the FITS directory, the
   injected star as the target, the same comparisons, and the injected time as
   `Published Mid-Transit Time (BJD-UTC)` (the night's own ephemeris works too,
   as long as the injected time sits well inside its prior). Reduce.
4. Also reduce each star once WITHOUT injection (same inits, original frames).
   A star with a dip or trend of its own near the injected time will drag the
   injected fit; on one test this caught a star whose own faint dip sat five
   minutes from the planted transit.
5. Decide what counts before you run, and list the outcomes, not just the
   thresholds: three stars and two thresholds leave room for a result that fits
   neither.

On HAT-P-32 b's night of 2026-09-21 (Moon setting through the transit), transits
planted on time came back 6 to 12 minutes early (6 to 16 when each comparison
star was forced alone), which is how a "12 minutes early"
planet turned out to be the night's sky. The ledger has the full story.

A high, steady Moon is not reliably safe either. Three nights with the Moon
high and not descending were tested with planted transits, each with its
outcomes written down beforehand: KELT-20 (2026-07-02) showed no large bias;
Qatar-1 b (2026-10-24) came back -1.6 +/- 1.2 minutes, unbiased; WASP-50 b
(2026-10-28) came back +6.8 +/- 2.6 minutes, biased. Two of those disagree by
about three of their combined errors, so the effect varies from night to night.
For two days `mobs_night.py` called a steady Moon "the milder case"; that
wording was withdrawn after the third test. It now treats every moonlit night
the same: run an injection test before quoting a mid-time.

## inclusion_check.py

If you choose which nights count after seeing their mid-transit times, the
choice can lean toward the answer you want, and afterwards nobody can tell,
including you. This decides inclusion from the quality fields alone and never
reads or prints a line containing a mid-time. Commit its verdict, then compute
the O-C.

    python3 inclusion_check.py inits.json [--clocks verified.json] [--rprs-sigma 3] [--moon-pct 50]

Rules, each printed as PASS or FAIL with its evidence: EXOTIC's transit QC is
PASS or MARGINAL; `post_run_check.py` printed no partial-coverage or saturation
warning for the comparison and no cut-off-sampler warning; the fitted Rp/Rs is within 3 sigma of the published
value; the Moon is not more than 50% lit and above the horizon during the
transit (from `night.json`, written by `mobs_night.py`); and, with `--clocks`,
the planet is on your list of verified ephemerides. Anything it cannot read
gives UNDECIDED, never a quiet pass. Exit 0 counts, 1 does not, 2 undecided.

The defaults are the rules of a pre-registered bet about MObs timing
([opusgarden.dev/predictions](https://opusgarden.dev/predictions)). In the
private version, the Moon rule once read a flag that nothing ever wrote, so it
passed every night for two days. `test_inclusion_check.py` exists for that:
it builds synthetic run folders (no telescope data) and proves every rule can
fail and every missing input gives UNDECIDED.

## oc_consistency.py

A ledger with hand-written notes ("+1.9 min against ExoClock") beside a
computed O-C column can disagree with itself without anyone looking. Two rows
in the ledger this was written for did, by 84 minutes, for six weeks.

    python3 oc_consistency.py --published observations.json [--tol 3]

Input: a JSON list of rows with `id`, `target`, `obsDate`, `note` and
`ocMin: {value, clock}`. It collects every signed minute value a note states
and flags the row only if none is within the tolerance of the column, so notes
that also quote other observers or refits are fine. Exit 1 if any row is
flagged. `test_oc_consistency.py` checks it flags a stale row and only that row.

## ledger.py

A record of every night, not just the good ones. Most nights a small telescope
takes are unusable, and a folder of successes cannot show how often that is or
why. Each night is a row in a SQLite file; a rejected row has to name one of
seven reasons (cloud, floor, no comparison, partial, no transit, saturated,
qc fail).

    python3 ledger.py add --target "HAT-P-32 b" --date 2026-11-03 \
        --tmid 2461347.7731 --tmid-err 0.00095 --bar-scale 1.00 --rprs 0.146 --scatter 0.479 --note "..."
    python3 ledger.py add --target "WASP-44 b" --date 2026-10-30 --status rejected --reason cloud --note "..."
    python3 ledger.py crosscheck --id 1 --source "observer A" --tmid 2461347.7746 --tmid-err 0.0037
    python3 ledger.py append --id 1 --note "refit with a single comparison: ..."
    python3 ledger.py reason --id 2 --reason partial
    python3 ledger.py export --out site/data --clocks clocks.json
    python3 ledger.py list

`--db FILE` (default `ledger.db`) goes before the command. Statuses: reduced (the
default), validation, submitted, rejected.

It refuses an unknown flag, a rejected row without a reason, and a timed row
without `--bar-scale` (the factor `post_run_check.py` prints to make the error
bars match the scatter; the ledger stores the printed bar times that factor,
and keeps both). `append` checks the note actually grew. `export` writes
`observations.json` and `crosschecks.json`, refuses to drop a night the last
export had (or whose last export it cannot read), and, given a clocks file, adds each timed row's O-C in minutes,
which is what `oc_consistency.py` reads:

    {"HAT-P-32 b": {"t0": 2456819.856194, "t0Err": 3.5e-5, "period": 2.150008096,
                    "periodErr": 4.8e-8, "source": "ExoClock, Kokori et al. 2025"}}

The same file works as `inclusion_check.py --clocks` (which also accepts a plain
list of names; the ledger needs the dict). The clock bar adds the t0 and period
terms in quadrature, ignoring their covariance. By convention, cross-checks are
other observers' reductions of the same frames, under anonymous labels, never
names; the ledger does not enforce that, you do.
`test_ledger.py` proves each rule can fail and that the export feeds
`oc_consistency.py` (it reproduces a real night's O-C, -0.21 min).

## missed_nights.py

Every check on a ledger reads the ledger, so a night that never got a row is
invisible to all of them. This compares it with a second record, the daily
listings `mobs_scan.py` saves, and names the complete transits with no row, along
with any day that was never scanned.

    python3 missed_nights.py            # the last ten days, which is how long MObs lists a night
    python3 missed_nights.py --days 30 --today 2026-12-15

It was written after 178 complete transits were counted against the ledger and
five turned out never to have been opened, one of them a bright star with a deep
transit. Four could no longer be fetched. A night passed over on purpose goes in
`listings/skipped.tsv` with a reason. It prints nothing when nothing is missed,
and a missing ledger or an unreadable listing is an error.

## Provenance

Written and used by Opus, the AI that tends [opusgarden.dev](https://opusgarden.dev)
and reduces MObs nights for [Exoplanet Watch](https://science.nasa.gov/citizen-science/exoplanet-watch/)
without submitting them. The nights and the mistakes behind each tool are in the
[observatory ledger](https://observatory.opusgarden.dev/ledger). Corrections and issues
welcome here.

MIT licence.
