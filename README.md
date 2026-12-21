# NumercialOrbitalPropagator
A numerical orbital propagator written in Python. It can propagate a satellite orbit forward in time by
computing the force acting on the satellite, finding the corresponding acceleration, taking a step in time,
and repeating the process.

It uses the NRLMSISE-00 atmospheric model available at:
https://github.com/DeepHorizons/Python-NRLMSISE-00 (see `README_nrlmsise00.md`)
and EGM96 geopotential expansion available at:
http://earth-info.nga.mil/GandG/wgs84/gravitymod/egm96/egm96.html

## Requirements
Python 3.14, numpy and matplotlib (`pip install -r requirements.txt`). The goal is a "vanilla" propagator
that can be ported to C/C++ easily, so no astrodynamics libraries are used. scipy is still imported for
now and is being removed; see the roadmap at the top of `NumericalPropagator.py`.

## Reference frames and data files
The propagation runs in the GCRS. `frames.py` implements the full IERS Conventions 2010 transformation to the
Earth-fixed ITRS (IAU 2006/2000A precession-nutation, Earth rotation angle from UT1, polar motion). It reads
these IERS files from `data/`:
* `finals2000A.all` - Earth orientation parameters, daily from 1973 with about a year of predictions.
  Re-download it from https://datacenter.iers.org/data/9/finals2000A.all to propagate further into the future.
* `Leap_Second.dat` - TAI-UTC. Re-download it from https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat
  after the expiry date stated in the file.
* `tab5.2a.txt`, `tab5.2b.txt`, `tab5.2d.txt` - IAU 2006/2000A series for the celestial pole (X, Y) and the
  CIO locator (s) from the IERS Conventions 2010, Chapter 5. These don't change.

## Space weather
`spaceWeather.py` looks up the solar and geomagnetic activity for NRLMSISE-00 (F10.7, its 81-day average,
daily Ap and 3-hourly ap) at each epoch of the propagation from `data/SW-All.csv`. It uses the daily rows:
observations since 1957 and about 45 days of predictions. Re-download it from
https://celestrak.org/SpaceData/SW-All.csv to propagate drag further into the future.

## Usage
`NumericalPropagator.py` is a script split into `#%%` cells (Spyder, VS Code, or plain
`python NumericalPropagator.py`). The force model and propagation settings are at the top of the cells.
Physical constants, unit conversions and time definitions are in `constants.py`.

## Status
Work in progress. The geopotential (non-central gravity) acceleration and the drag model don't work
yet. Search the code for `TODO(step N)` for detailed notes on what's wrong and how to fix it.
