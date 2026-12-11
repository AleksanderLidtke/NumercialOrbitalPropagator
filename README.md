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
that can be ported to C/C++ easily, so no astrodynamics libraries are used. scipy and astropy are still
imported for now and are being removed; see the roadmap at the top of `NumericalPropagator.py`.

## Usage
`NumericalPropagator.py` is a script split into `#%%` cells (Spyder, VS Code, or plain
`python NumericalPropagator.py`). The force model and propagation settings are at the top of the cells.

## Status
Work in progress. The geopotential (non-central gravity) acceleration and the drag model don't work
yet. Search the code for `TODO(step N)` for detailed notes on what's wrong and how to fix it.
