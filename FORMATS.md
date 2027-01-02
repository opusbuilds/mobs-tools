# File formats

What the tools write and read, so that other software can use the files.
Everything is plain JSON, TSV or SQLite, and no file needs these tools to be
read. `test_formats.py` fails if a field is added to a tool and not to this page,
or the other way round. It checks names only: what a field means is
checked by reading.

Conventions, in every file:

- **Dates** are UT calendar dates, `YYYY-MM-DD`. An Arizona night lies within one UT date.
- **Mid-times** (`tmid`, `t0`) are BJD_TDB in days. Their errors are in days too, except where the name says minutes.
- **Clock times** ending in `_ut` are `HH:MM`, UTC.
- **Planet names** are the NASA Exoplanet Archive's, with the letter: `HAT-P-32 b`. This name and the date are what join one file to another.
- **`null`** means not measured or not known. It never means zero.

## listings/YYYYMMDD.json

Written by `mobs_scan.py`, read by `missed_nights.py`. One file per night: the
known planets the telescope pointed at with ten or more images, and which part of
a predicted transit it covered. Unconfirmed candidates are left out. The
MObs directory forgets a night after about ten days, so these files become the
only record of what was there to open.

| field | meaning |
|---|---|
| `date` | the night |
| `scanned` | when the listing was first seen in this state, ISO 8601 |
| `growing` | true if the scan ran before 14:00 UT on the same date, while the telescope may still have been observing |
| `entries` | a list, one per planet found (below) |
| `not_looked_up` | target names the archive could not resolve because it was down; absent when there were none |

Each entry:

| field | meaning |
|---|---|
| `target` | the name in the MObs filenames, `HATP-32` |
| `planet` | the archive's name for it |
| `frames` | how many images |
| `first_ut`, `last_ut` | first and last image |
| `coverage` | `full`, `ingress-only`, `egress-only`, `NONE`, or `no ephemeris` (then the fields below are absent) |
| `ingress_ut`, `mid_ut`, `egress_ut` | the predicted transit |
| `pre_min`, `post_min` | minutes observed before ingress and after egress; negative when the images start later or stop earlier |
| `bar_min` | how uncertain the prediction is, minutes |
| `vmag` | V magnitude |
| `depth_pct` | expected depth, percent |
| `growing` | as above, and the last image is less than three hours old |

The predicted times are BJD_TDB read as if they were UTC, a difference of up to
about ten minutes. That is good enough to decide which nights to open and not
for anything else.

`listings/skipped.tsv` is written by hand: planet, date and reason, separated by
tabs. `missed_nights.py` ignores a line without a reason.

## data/TARGET_YYYYMMDD/night.json

Written by `mobs_night.py` after it has judged a night, beside the images and
`triage.txt`, the image-by-image table the judgment rests on. Pixel positions
count from 0, in the `seed` image.

| field | meaning |
|---|---|
| `verdict` | `PROCEED` or `REJECT` |
| `clauses` | why, one sentence per reason; empty when it proceeds |
| `window_jd` | predicted ingress, mid-transit and egress, BJD_TDB |
| `ephemeris` | `source`, `T0`, `P` behind that prediction |
| `moon` | `pct` lit, `alts` at ingress, mid and egress (degrees), `flag` if it is a worry, `sep_deg` from the target; `null` if not computed |
| `seed` | the image the target was measured in: `file`, pixel `x`, `y`, peak `above` background and the background `bg` (both ADU), and `clear`, what `above` would be in the night's clearest image |
| `floor` | the least `above` a target may have, ADU |
| `ratio_range` | allowed brightness of a comparison star, as a multiple of the target |
| `in_range` | true if the comparison stars are inside it |
| `comps` | the chosen comparison stars: pixel `x`, `y` and brightness `ratio` to the target (`null` in files from before January 2027) |
| `window` | `ingress_ut`, `mid_ut`, `egress_ut` and `coverage`, as in a listing (but with "none" in lower case) |
| `frames` | for `pre`, `in` and `post` (before, during and after the transit): number of images, then how many are clear, partly clouded and lost |
| `expected` | what a clear night should give: `scatter_pct`, and `bar_min` for the mid-time |
| `moon_rescue` | `null`, or, for a night with no dark image, how bright the target is on earlier clear nights, which it was judged against |
| `written` | when, ISO 8601 |

## ledger.db

SQLite, written by `ledger.py`. Two tables: `reductions`, one row per night, and
`crosschecks`, other observers' results from the same images. `ledger.py export`
turns them into the two files below, which are the ones to read.

## observations.json

A list, newest night first. Read by `oc_consistency.py`.

| field | meaning |
|---|---|
| `id` | row number, never reused |
| `target` | the planet |
| `obsDate` | the night |
| `dataset` | where the images came from, free text |
| `status` | `reduced`, `validation`, `submitted` or `rejected` |
| `reason` | for a rejected night: `cloud`, `floor`, `no comparison`, `partial`, `no transit`, `saturated` or `qc fail` |
| `tmid` | measured mid-transit time |
| `tmidErr` | its error; for a timed night, `tmidErrRaw` times `barScale` |
| `tmidErrRaw` | the error the fit printed |
| `barScale` | the factor that makes the fit's error bars match the scatter it left |
| `rprs` | planet radius over star radius |
| `scatterPct` | scatter left after the fit, percent |
| `note` | free text |
| `ocMin` | observed minus calculated, or `null` for a rejected night, one without `tmid`, or a planet without a clock (below) |

`ocMin`, in minutes: `value`; `err`, the measurement and the prediction together;
`clockErr`, the prediction alone; `clock`, which ephemeris; `epoch`, orbits since
its `t0`.

## crosschecks.json

| field | meaning |
|---|---|
| `id` | row number |
| `reduction_id` | the `id` in `observations.json` it belongs to |
| `target`, `obs_date` | copied from that row |
| `source` | an anonymous label such as `observer A` |
| `tmid`, `tmid_err` | their mid-time and error |
| `depth_pct`, `depth_err` | their depth and error, percent |
| `scatter_pct` | their scatter, percent |
| `note` | free text |
| `added_at` | when it was entered, ISO 8601 |

## clocks.json

Written by you: the ephemerides you trust. Read by `ledger.py export`,
`inclusion_check.py`, `mobs_scan.py` and `mobs_night.py`.

    {"HAT-P-32 b": {"t0": 2456819.856194, "t0Err": 3.5e-5, "period": 2.150008096,
                    "periodErr": 4.8e-8, "source": "ExoClock, Kokori et al. 2025"}}

`t0` and `period` are required. Check the numbers against the published page
yourself: a wrong clock shifts every night of that planet.

## injection_log.json

Written by `inject_transit.py` beside the images it makes: a list with one entry
per image, each a list of six values: filename, mid-exposure time (BJD_TDB), the
factor the star was dimmed by, its pixel `x` and `y`, and the sky level under it.
The last three are `null` for an image where the star was not found, which is
copied unchanged.
