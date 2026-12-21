# Pythonic numerical orbit propagator

A numerical orbit propagator in Python, started in 2015 and revived in December 2026. For now it's a
playground script (`NumericalPropagator.py`, split into `#%%` cells), not a package; it may become one later.
Run it from the repository folder (`EGM96coefficients` is opened with a relative path).

## Working on this project
- The user fixes the maths of the remaining roadmap steps (3: geopotential, 4: diagnostics, 5: drag)
  themselves, to learn where the old code was wrong. Review their code, explain problems and suggest
  checks; don't implement those fixes unless asked.
- The roadmap is at the top of `NumericalPropagator.py`. Detailed notes are in `TODO(step N)` comments:
  search for `TODO(step`. Keep them up to date when something they describe changes.
- `nrlmsise_00*.py` is a third-party port of NRLMSISE-00: don't restyle it. `nrlmsise_00_test.py` must
  keep reproducing the C reference output.

## Design decisions (and why)
- **Dependencies:** standard library and numpy only; matplotlib for plotting only. No astropy (it forces
  downgrades of other packages, and goes against the "vanilla Python" idea). scipy is still imported for
  the old Legendre code and goes away in step 3.
- **Portable to C/C++ later:** the force model uses plain arithmetic, `<cmath>`-level functions, 3-vectors,
  3x3 matrices and 2D coefficient tables, written as plain loops (numpy array operations are fine where
  they're a one-line equivalent of a loop, as in `frames.evaluateSeries`). Numpy conveniences are fine in
  plotting and post-processing.
- **No run-time globals in force functions:** settings and data are passed in the `forceModel` and
  `satellite` dicts, bound for RK4 with `functools.partial`. Inputs that change with time are looked up
  at each epoch, never stored as fixed numbers: space weather (`spaceWeather.getSpaceWeather`),
  geopotential coefficients (`getGeopotentialCoefficients`, static EGM96 for now), Earth orientation
  (`frames.gcrsToItrsMatrix`). `epoch_0` is still read as a global.
- **Constants** live in `constants.py`. Coefficients of published formulas stay inline next to their
  equation references, so each formula can be checked line by line against its source.
- **Time:** float SI seconds since `epoch_0` (a timezone-aware UTC datetime). UTC is derived from TAI,
  so leap seconds are handled.
- **Frames:** propagation in GCRS. GCRS <-> ITRS with the full IERS Conventions 2010 CIO-based
  transformation (IAU 2006/2000A, EOP, polar motion) in `frames.py`, not a simplified rotation.
- **Data are read from files, not invented:** outside the data's coverage, functions raise a clear error
  instead of assuming values.
- **Data updates are manual:** `python3 updateData.py [FILE ...] [--dest DIR]` downloads, checks each file
  with the project's own readers (plus strict structure and key-value checks of the leap seconds, done in
  `updateData.py` only) and replaces it only if it passes and its measured data end strictly later (EOP:
  last 'I' day; space weather: last OBS day; leap seconds: expiry date), so same-day revisions of
  predictions are discarded. Never run automatically, so every data change is a deliberate, reviewable
  git diff. No backups: git is the undo (`git checkout data/<file>`).
- **Gravity field:** `EGM96coefficients` is fully normalised and truncated at degree 305 (order 264),
  so keep `maxDegree` <= 304.

## Data files (`data/`, committed; refresh with `updateData.py`)
| File | Content | Coverage when downloaded (2026-12-11) | Update from |
|---|---|---|---|
| `finals2000A.all` | IERS EOP | 1973-01-02 to 2027-12-17 (predictions after 2026-12-10) | https://datacenter.iers.org/data/9/finals2000A.all |
| `Leap_Second.dat` | TAI-UTC | expires 2027-06-28 | https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat |
| `SW-All.csv` | F10.7, Kp/ap, Ap | daily data to 2027-01-24 | https://celestrak.org/SpaceData/SW-All.csv |
| `tab5.2a/b/d.txt` | IAU 2006/2000A X, Y, s series | fixed | IERS Conventions 2010, Chapter 5 |

## Verification
- There are no unit tests yet; new ones use pytest. Until then, check changes with a short headless run
  (`MPLBACKEND=Agg`, `NO_ORBITS` reduced) and `python3 nrlmsise_00_test.py`.
- `frames.py` was checked against ERFA (pyerfa, installed only in a throwaway virtual environment, not a
  dependency): X, Y, s within 1.2 microarcsec, the full matrix within 13 micrometres at LEO.
