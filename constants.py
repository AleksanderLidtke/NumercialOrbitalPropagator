# -*- coding: utf-8 -*-
"""
Constants used by the propagator: unit conversions, time-scale and epoch
definitions, physical constants of the Earth models, and file locations.

What is NOT here: the coefficients of published formulas (e.g. the fundamental
arguments of nutation, the Earth Rotation Angle polynomial or the TIO locator
rate) stay inline in the functions that implement them, next to the reference
to the equation, so that each formula can be checked against its source line
by line. Settings of a particular run (MAX_DEGREE, satellite properties, time
step...) are in NumericalPropagator.py.

Created on Fri Dec 11 2026
"""

import math
import os
from datetime import datetime, timezone

#%% UNIT CONVERSIONS.
ARCSEC_TO_RAD = math.pi/(180.0*3600.0) # Arcseconds to radians.
MILLIARCSEC_TO_RAD = 1e-3*ARCSEC_TO_RAD # Milliarcseconds (mas) to radians.
MICROARCSEC_TO_RAD = 1e-6*ARCSEC_TO_RAD # Microarcseconds (uas) to radians.
ARCSEC_PER_TURN = 1296000.0 # Arcseconds in 360 degrees.

#%% TIME.
SECONDS_PER_DAY = 86400.0 # SI seconds in a day (without leap seconds).
DAYS_PER_JULIAN_CENTURY = 36525.0
MJD_J2000 = 51544.5 # Modified Julian Date of the J2000.0 epoch (2000-01-01 12:00 TT).
MJD_EPOCH = datetime(1858, 11, 17, tzinfo=timezone.utc) # Calendar date of MJD 0.0.
TT_MINUS_TAI = 32.184 # s, exact by definition (IAU 1991 Resolution A4).

#%% SPACE WEATHER.
SECONDS_PER_AP_INTERVAL = 3*3600.0 # The geomagnetic ap index is given for 3-hour intervals, s.
AP_INTERVALS_PER_DAY = 8

#%% EARTH: GRAVITY FIELD (EGM96). Use these with the EGM96 coefficients.
GM = 3986004.415E8 # Earth's gravitational parameter from EGM96, m^3/s^2.
EARTH_EQUATORIAL_RADIUS = 6378136.3 # Reference radius (scale factor) of EGM96, m.

#%% EARTH: ROTATION AND SHAPE.
# Nominal mean angular velocity of the Earth (IERS Conventions 2010, Table 1.1),
# rad/s. Needed for the velocity relative to the co-rotating atmosphere (drag).
EARTH_ROTATION_RATE = 7.292115e-5
# WGS-84 reference ellipsoid, for geodetic latitude and altitude (NRLMSISE-00).
WGS84_SEMI_MAJOR_AXIS = 6378137.0 # m.
WGS84_FLATTENING = 1.0/298.257223563 # Dimensionless.

#%% FILES.
# Folder with the IERS data files used by frames.py (see its docstring).
DATA_DIRECTORY = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
