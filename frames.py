# -*- coding: utf-8 -*-
"""
Transformation between the Geocentric Celestial Reference System (GCRS, the
inertial frame of the propagation) and the International Terrestrial Reference
System (ITRS, Earth-fixed), following the IERS Conventions 2010 (IERS Technical
Note 36), Chapter 5, CIO-based approach with the IAU 2006/2000A
precession-nutation model:

    [ITRS] = W(t) * R(t) * Q(t) * [GCRS],  i.e. the inverse of eq. (5.1),

where
    Q(t) - celestial motion of the Celestial Intermediate Pole (CIP), from the
           CIP coordinates X, Y in the GCRS and the CIO locator s. It contains
           frame bias, precession and nutation. X, Y and s come from the IERS
           series in tables 5.2a, 5.2b and 5.2d, plus the observed corrections
           dX, dY from the IERS EOP file.
    R(t) - Earth rotation about the CIP axis by the Earth Rotation Angle (ERA),
           which is a linear function of UT1.
    W(t) - polar motion (xp, yp from the IERS EOP file) and the TIO locator s'.

Data files (in data/, committed to the repository):
    finals2000A.all - IERS Earth orientation parameters (EOP): polar motion,
        UT1-UTC and celestial pole offsets dX, dY. Daily values from
        1973-01-02, including about a year of predictions after the file was
        downloaded. Source: https://datacenter.iers.org/data/9/finals2000A.all
        Format: https://maia.usno.navy.mil/ser7/readme.finals2000A
        Re-download it to extend the predictions, or to replace predicted values
        with observed ones.
    Leap_Second.dat - TAI-UTC (leap seconds), needed for TT. Source:
        https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat
        The file says until when it is valid. Re-download it after that date.
    tab5.2a.txt, tab5.2b.txt, tab5.2d.txt - series for X, Y and s+XY/2 from the
        IERS Conventions 2010, Chapter 5. Source:
        https://iers-conventions.obspm.fr/content/chapter5/additional_info/
        These don't change.

Time scales: the propagation time "elapsedSecs" is in SI seconds since the
initial epoch, i.e. a uniform time scale (TT or TAI; the difference doesn't
matter for time differences). The initial epoch is a UTC datetime. Leap seconds
are handled properly: UTC is derived from TAI, not the other way round.

Accuracy: the IAU 2006/2000A series are good to about 0.1 milliarcsecond (mas)
before adding dX, dY, and to the EOP accuracy after (sub-mas). Linear
interpolation of the daily EOP between the tabulated days adds up to about
0.1 ms of UT1 error because of the unmodelled diurnal/semi-diurnal ocean tide
and libration terms (IERS Conventions 2010 Sections 5.5.1 and 5.5.3, not
implemented; ~5 cm at the equator). The overall position error of the
transformation at LEO altitude is therefore a few cm.

Portability to C/C++: the series are evaluated with numpy array operations
for speed, but each one is a plain sum over terms: for every term,
ARG = sum_k(multiplier[k]*fundamentalArgument[k]), value += (a_s*sin(ARG) +
a_c*cos(ARG))*t^j. Everything else is 3x3 matrix arithmetic, sin, cos, atan2
and sqrt.

Created on Fri Dec 11 2026
"""

import bisect
import functools
import math
import os
import re
from datetime import datetime, timezone

import numpy

" Constants. "
ARCSEC_TO_RAD = math.pi/(180.0*3600.0)
MICROARCSEC_TO_RAD = 1e-6*ARCSEC_TO_RAD
MILLIARCSEC_TO_RAD = 1e-3*ARCSEC_TO_RAD
SECONDS_PER_DAY = 86400.0
MJD_J2000 = 51544.5 # Modified Julian Date of J2000.0 (2000-01-01 12:00 TT).
DAYS_PER_JULIAN_CENTURY = 36525.0
TT_MINUS_TAI = 32.184 # s, exact by definition.
MJD_EPOCH = datetime(1858, 11, 17, tzinfo=timezone.utc) # MJD 0.0.

DATA_DIRECTORY = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')

#%% ROTATION MATRICES.
# Passive rotations (they rotate the coordinate frame, not the vector), the same
# convention as SOFA's iauRx, iauRy and iauRz and as Vallado's ROT1, ROT2, ROT3.
def R1(angle):
    """ Passive rotation by angle (radians) about the x-axis. """
    c = math.cos(angle); s = math.sin(angle)
    return numpy.array([[1.0, 0.0, 0.0],
                        [0.0,   c,   s],
                        [0.0,  -s,   c]])

def R2(angle):
    """ Passive rotation by angle (radians) about the y-axis. """
    c = math.cos(angle); s = math.sin(angle)
    return numpy.array([[  c, 0.0,  -s],
                        [0.0, 1.0, 0.0],
                        [  s, 0.0,   c]])

def R3(angle):
    """ Passive rotation by angle (radians) about the z-axis. """
    c = math.cos(angle); s = math.sin(angle)
    return numpy.array([[  c,   s, 0.0],
                        [ -s,   c, 0.0],
                        [0.0, 0.0, 1.0]])

#%% LEAP SECONDS AND TIME SCALES.
def readLeapSeconds(fileName=os.path.join(DATA_DIRECTORY, 'Leap_Second.dat')):
    """ Read the IERS table of TAI-UTC.

    Returns
    ----------
    2-tuple of lists: MJDs (UTC) from which each value of TAI-UTC applies, and
        the TAI-UTC values in seconds. Sorted by MJD.
    """
    mjds = []; taiMinusUtcs = []
    with open(fileName, 'r') as leapFile:
        for line in leapFile:
            fields = line.split()
            if not fields or fields[0].startswith('#'): # Skip comments.
                continue
            # Columns: MJD, day, month, year, TAI-UTC.
            mjds.append( float(fields[0]) )
            taiMinusUtcs.append( float(fields[4]) )
    return mjds, taiMinusUtcs

LEAP_SECOND_MJDS, LEAP_SECOND_VALUES = readLeapSeconds()

def getTaiMinusUtc(mjdUtc):
    """ TAI-UTC in seconds at the given UTC Modified Julian Date. Only valid
    from 1972-01-01 (the start of the current leap-second system). """
    if mjdUtc < LEAP_SECOND_MJDS[0]:
        raise ValueError("Epochs before 1972-01-01 aren't supported (no leap seconds before then).")
    index = bisect.bisect_right(LEAP_SECOND_MJDS, mjdUtc) - 1
    return LEAP_SECOND_VALUES[index]

def datetimeToMjd(epoch):
    """ Convert a timezone-aware datetime to a two-part Modified Julian Date:
    the integer day and the seconds of that day. Two parts keep the full
    precision: a single float MJD (~6e4 days) resolves only ~1 microsecond,
    which is ~0.5 mm of Earth rotation at the equator. Harmless here, but
    the two-part form costs nothing.

    Note: datetime can't represent a leap second (23:59:60). That's fine for an
    initial epoch.
    """
    if epoch.tzinfo is None:
        raise ValueError("Use a timezone-aware datetime, e.g. tzinfo=timezone.utc.")
    sinceMjdEpoch = epoch - MJD_EPOCH
    return sinceMjdEpoch.days, sinceMjdEpoch.seconds + 1e-6*sinceMjdEpoch.microseconds

def normaliseDaySeconds(day, seconds):
    """ Move whole days from seconds to day so that 0 <= seconds < 86400. """
    wholeDays = math.floor(seconds/SECONDS_PER_DAY)
    return day + wholeDays, seconds - wholeDays*SECONDS_PER_DAY

def getTimeScales(epoch0Utc, elapsedSecs):
    """ Compute TAI, UTC and TT, as two-part MJDs, at elapsedSecs SI seconds
    after the UTC epoch epoch0Utc.

    Returns
    ----------
    dict with keys 'TAI', 'UTC' and 'TT', each a 2-tuple of (integer MJD,
        seconds of day).
    """
    day0, seconds0 = datetimeToMjd(epoch0Utc)
    # TAI at the initial epoch, then add the elapsed (uniform) time.
    taiDay, taiSeconds = normaliseDaySeconds(day0,
        seconds0 + getTaiMinusUtc(day0 + seconds0/SECONDS_PER_DAY) + elapsedSecs)
    # UTC from TAI. TAI-UTC has to be looked up with a UTC date, so iterate once:
    # the first guess is off by at most one leap second.
    taiMjd = taiDay + taiSeconds/SECONDS_PER_DAY
    taiMinusUtc = getTaiMinusUtc(taiMjd - getTaiMinusUtc(taiMjd)/SECONDS_PER_DAY)
    utc = normaliseDaySeconds(taiDay, taiSeconds - taiMinusUtc)
    tt = normaliseDaySeconds(taiDay, taiSeconds + TT_MINUS_TAI)
    return {'TAI':(taiDay, taiSeconds), 'UTC':utc, 'TT':tt}

#%% EARTH ORIENTATION PARAMETERS.
def readFinals2000A(fileName=os.path.join(DATA_DIRECTORY, 'finals2000A.all')):
    """ Read the IERS finals2000A.all file with daily Earth orientation
    parameters. Uses the IERS Rapid Service/Prediction Center (Bulletin A)
    columns, which include observed values and predictions. Days without a
    UT1-UTC value (the empty lines at the end) are skipped. If dX and dY are
    missing (far predictions), they're set to zero.

    Fixed-width columns (1-based, from readme.finals2000A, linked in the
    module docstring):
        8-15 MJD, 19-27 PM-x (arcsec), 38-46 PM-y (arcsec),
        59-68 UT1-UTC (s), 98-106 dX (mas), 117-125 dY (mas).

    Returns
    ----------
    dict of numpy.ndarrays with keys:
        'MJD' - UTC MJD at 0h of each day,
        'xp', 'yp' - polar motion in radians,
        'UT1-TAI' - UT1-TAI in seconds. UT1-UTC jumps by 1 s at every leap
            second, but UT1-TAI is continuous, so it can be interpolated.
        'dX', 'dY' - celestial pole offsets w.r.t. IAU 2006/2000A in radians.
    """
    mjds = []; xps = []; yps = []; ut1MinusTais = []; dXs = []; dYs = []
    with open(fileName, 'r') as finalsFile:
        for line in finalsFile:
            if len(line) < 68 or not line[58:68].strip(): # No UT1-UTC.
                continue
            mjd = float(line[7:15])
            mjds.append( mjd )
            xps.append( float(line[18:27])*ARCSEC_TO_RAD )
            yps.append( float(line[37:46])*ARCSEC_TO_RAD )
            ut1MinusTais.append( float(line[58:68]) - getTaiMinusUtc(mjd) )
            dX = line[97:106].strip(); dY = line[116:125].strip()
            dXs.append( float(dX)*MILLIARCSEC_TO_RAD if dX else 0.0 )
            dYs.append( float(dY)*MILLIARCSEC_TO_RAD if dY else 0.0 )

    eop = {'MJD':numpy.array(mjds), 'xp':numpy.array(xps), 'yp':numpy.array(yps),
           'UT1-TAI':numpy.array(ut1MinusTais), 'dX':numpy.array(dXs),
           'dY':numpy.array(dYs)}
    # interpolateEOP relies on exactly one entry per day.
    if not numpy.all(numpy.diff(eop['MJD']) == 1.0):
        raise ValueError(f"{fileName} doesn't have one entry per day.")
    return eop

EOP = readFinals2000A()

def interpolateEOP(mjdUtc):
    """ Linearly interpolate the daily Earth orientation parameters to the
    given UTC Modified Julian Date (a float is precise enough here).

    Returns
    ----------
    dict with the same keys as readFinals2000A, apart from 'MJD', with floats.
    """
    firstMjd = EOP['MJD'][0]; lastMjd = EOP['MJD'][-1]
    if not firstMjd <= mjdUtc <= lastMjd:
        raise ValueError(f"MJD {mjdUtc:.3f} is outside the EOP data ({firstMjd:.0f} to "
                         f"{lastMjd:.0f}). Download a newer finals2000A.all to data/.")
    # One entry per day, so the index of the preceding day is simple to find.
    index = min(int(mjdUtc - firstMjd), len(EOP['MJD'])-2)
    fraction = mjdUtc - EOP['MJD'][index] # Between 0 and 1.
    return {key: (1.0-fraction)*EOP[key][index] + fraction*EOP[key][index+1]
            for key in ('xp', 'yp', 'UT1-TAI', 'dX', 'dY')}

#%% PRECESSION-NUTATION: X, Y, s SERIES.
def readXYsSeries(fileName):
    """ Read one of the IERS Conventions 2010 tables 5.2a (X), 5.2b (Y) or
    5.2d (s+XY/2).

    Each table has a polynomial part (6 coefficients for t^0...t^5) and a
    non-polynomial part, which is a sum of terms
        (a_s*sin(ARG) + a_c*cos(ARG)) * t^j,  j = 0...4,
    where ARG = sum_k(N_k*F_k), with integer multipliers N_k of the 14
    fundamental arguments F_k (see fundamentalArguments). All amplitudes are in
    microarcseconds, t is in Julian centuries of TT since J2000.0.

    Returns
    ----------
    dict with keys:
        'polynomial' - numpy.ndarray of shape (6,), microarcseconds,
        'a_s', 'a_c' - numpy.ndarrays of shape (N,), microarcseconds,
        'power' - numpy.ndarray of shape (N,) with j for each term,
        'multipliers' - numpy.ndarray of shape (N,14) with N_k for each term.
    """
    polynomial = None; a_s = []; a_c = []; powers = []; multipliers = []
    power = None
    with open(fileName, 'r') as seriesFile:
        lines = seriesFile.readlines()

    for i, line in enumerate(lines):
        if line.startswith('Polynomial part'):
            # The polynomial is on the next non-empty line, e.g.
            # " - 16617. + 2004191898. t - 429782.9 t^2 - ... + 5.9285 t^5".
            polynomialLine = next(l for l in lines[i+1:] if l.strip())
            terms = re.findall(r'([+-]?)\s*([0-9.]+)\s*(t(?:\^(\d))?)?',
                               polynomialLine)
            polynomial = numpy.zeros(6)
            for sign, value, tPart, exponent in terms:
                j = int(exponent) if exponent else (1 if tPart else 0)
                polynomial[j] = float(sign + value)
            continue
        fields = line.split()
        if len(fields) >= 2 and fields[0] == 'j' and fields[1] == '=':
            power = int(fields[2]) # Start of the block of terms with t^j.
            continue
        if power is not None and len(fields) == 17:
            # Term number, a_s, a_c, then 14 integer multipliers.
            a_s.append( float(fields[1]) )
            a_c.append( float(fields[2]) )
            powers.append( power )
            multipliers.append( [int(x) for x in fields[3:]] )

    if polynomial is None or not a_s:
        raise ValueError(f"Couldn't parse {fileName}.")
    return {'polynomial':polynomial, 'a_s':numpy.array(a_s), 'a_c':numpy.array(a_c),
            'power':numpy.array(powers), 'multipliers':numpy.array(multipliers, dtype=float)}

SERIES_X = readXYsSeries(os.path.join(DATA_DIRECTORY, 'tab5.2a.txt'))
SERIES_Y = readXYsSeries(os.path.join(DATA_DIRECTORY, 'tab5.2b.txt'))
SERIES_S = readXYsSeries(os.path.join(DATA_DIRECTORY, 'tab5.2d.txt')) # s+XY/2

def fundamentalArguments(t):
    """ The 14 fundamental arguments of the IAU 2000A nutation theory, in the
    order of the columns of tables 5.2a-d: l, l', F, D, Omega (lunisolar,
    Delaunay arguments) and L_Me, L_Ve, L_E, L_Ma, L_J, L_Sa, L_U, L_Ne, p_A
    (planetary longitudes and general precession in longitude).

    IERS Conventions 2010, eqs. (5.43) and (5.44). Identical to SOFA's
    iauFal03, iauFalp03, iauFaf03, iauFad03, iauFaom03, iauFame03 ... iauFapa03.

    Arguments
    ----------
    t - float, Julian centuries of TT since J2000.0 (TDB in principle; the
        difference is negligible here).

    Returns
    ----------
    numpy.ndarray of shape (14,) with the arguments in radians.
    """
    t2 = t*t; t3 = t2*t; t4 = t3*t
    TURN_ARCSEC = 1296000.0 # 360 deg in arcseconds.
    # Delaunay arguments in arcseconds (eq. 5.43), reduced modulo 360 deg first
    # to keep precision.
    l   = math.fmod(485868.249036  + 1717915923.2178*t + 31.8792*t2 + 0.051635*t3 - 0.00024470*t4, TURN_ARCSEC)
    lp  = math.fmod(1287104.793048 +  129596581.0481*t -  0.5532*t2 + 0.000136*t3 - 0.00001149*t4, TURN_ARCSEC)
    F   = math.fmod(335779.526232  + 1739527262.8478*t - 12.7512*t2 - 0.001037*t3 + 0.00000417*t4, TURN_ARCSEC)
    D   = math.fmod(1072260.703692 + 1602961601.2090*t -  6.3706*t2 + 0.006593*t3 - 0.00003169*t4, TURN_ARCSEC)
    Om  = math.fmod(450160.398036  -    6962890.5431*t +  7.4722*t2 + 0.007702*t3 - 0.00005939*t4, TURN_ARCSEC)
    # Planetary arguments in radians (eq. 5.44).
    L_Me = 4.402608842 + 2608.7903141574*t
    L_Ve = 3.176146697 + 1021.3285546211*t
    L_E  = 1.753470314 +  628.3075849991*t
    L_Ma = 6.203480913 +  334.0612426700*t
    L_J  = 0.599546497 +   52.9690962641*t
    L_Sa = 0.874016757 +   21.3299104960*t
    L_U  = 5.481293872 +    7.4781598567*t
    L_Ne = 5.311886287 +    3.8133035638*t
    p_A  = 0.02438175*t + 0.00000538691*t2
    return numpy.array([l*ARCSEC_TO_RAD, lp*ARCSEC_TO_RAD, F*ARCSEC_TO_RAD,
                        D*ARCSEC_TO_RAD, Om*ARCSEC_TO_RAD,
                        L_Me, L_Ve, L_E, L_Ma, L_J, L_Sa, L_U, L_Ne, p_A])

def evaluateSeries(series, t, arguments):
    """ Evaluate one of the X, Y or s+XY/2 series (see readXYsSeries) at t
    (Julian centuries of TT since J2000.0), given the fundamental arguments at
    t. Returns the value in radians.

    In C, this is one loop over the terms; see the module docstring.
    """
    polynomial = series['polynomial']
    value = polynomial[0] + t*(polynomial[1] + t*(polynomial[2] + t*(polynomial[3]
            + t*(polynomial[4] + t*polynomial[5])))) # Horner's scheme.
    ARG = series['multipliers'] @ arguments
    value += numpy.sum((series['a_s']*numpy.sin(ARG) + series['a_c']*numpy.cos(ARG))
                       * t**series['power'])
    return value*MICROARCSEC_TO_RAD

def celestialPoleXYs(t):
    """ CIP coordinates X, Y in the GCRS and the CIO locator s, from the
    IAU 2006/2000A series (IERS Conventions 2010, Section 5.5.4 and tables
    5.2a, 5.2b, 5.2d). Doesn't include the observed corrections dX, dY.

    Arguments
    ----------
    t - float, Julian centuries of TT since J2000.0.

    Returns
    ----------
    3-tuple of floats X, Y, s in radians.
    """
    arguments = fundamentalArguments(t)
    X = evaluateSeries(SERIES_X, t, arguments)
    Y = evaluateSeries(SERIES_Y, t, arguments)
    s = evaluateSeries(SERIES_S, t, arguments) - 0.5*X*Y # The table gives s+XY/2.
    return X, Y, s

#%% EARTH ROTATION ANGLE.
def earthRotationAngle(ut1Day, ut1Seconds):
    """ Earth Rotation Angle (IERS Conventions 2010, eq. 5.15) from a two-part
    UT1 MJD:
        ERA = 2*pi*(0.7790572732640 + 1.00273781191135448*Du),
        Du = JD_UT1 - 2451545.0.
    Written as Du + 0.00273781191135448*Du, where the fractional part of Du
    comes straight from the seconds of day, so no precision is lost to the
    large number of whole turns (the same trick as SOFA's iauEra00).

    Returns
    ----------
    float, ERA in radians in [0, 2*pi).
    """
    dayFraction = ut1Seconds/SECONDS_PER_DAY
    Du = (ut1Day - MJD_J2000) + dayFraction
    # frac(Du) = frac(dayFraction - 0.5) = frac(dayFraction + 0.5).
    turns = math.fmod(dayFraction + 0.5 + 0.7790572732640 + 0.00273781191135448*Du, 1.0)
    return 2.0*math.pi*(turns % 1.0) # % 1.0 also maps negative values to [0, 1).

#%% THE COMPLETE TRANSFORMATION.
@functools.lru_cache(maxsize=16)
def gcrsToItrsMatrix(epoch0Utc, elapsedSecs):
    """ Rotation matrix from GCRS (inertial) to ITRS (Earth-fixed) at
    elapsedSecs SI seconds after the UTC epoch epoch0Utc:
        r_ITRS = M @ r_GCRS,  and back: r_GCRS = M.T @ r_ITRS.
    The same matrices transform accelerations. Velocities need the Earth's
    rotation as well: v_ITRS = M @ v_GCRS - omega x r_ITRS (not implemented).

    Results are cached: RK4 evaluates the same epoch twice per step
    (k1 and k2 at t+dt/2), and the next step starts where the previous one
    ended, so about half of the calls are cache hits.

    Arguments
    ----------
    epoch0Utc - timezone-aware datetime, the UTC epoch at elapsedSecs = 0.
    elapsedSecs - float, SI seconds since epoch0Utc.

    Returns
    ----------
    numpy.ndarray of shape (3,3).
    """
    times = getTimeScales(epoch0Utc, elapsedSecs)
    utcDay, utcSeconds = times['UTC']
    taiDay, taiSeconds = times['TAI']
    ttDay, ttSeconds = times['TT']

    " Earth orientation parameters, interpolated to this epoch. "
    eop = interpolateEOP(utcDay + utcSeconds/SECONDS_PER_DAY)

    " Q(t): celestial pole and CIO locator, incl. observed pole offsets. "
    t = ((ttDay - MJD_J2000) + ttSeconds/SECONDS_PER_DAY)/DAYS_PER_JULIAN_CENTURY
    X, Y, s = celestialPoleXYs(t)
    X += eop['dX']; Y += eop['dY']
    # GCRS -> CIRS matrix, the transpose of Q(t) (IERS 2010 eq. 5.10, written
    # with the spherical angles E, d of the CIP as in SOFA's iauC2ixys).
    E = math.atan2(Y, X) if (X != 0.0 or Y != 0.0) else 0.0
    d = math.atan(math.sqrt((X*X + Y*Y)/(1.0 - X*X - Y*Y)))
    gcrsToCirs = R3(-(E + s)) @ R2(d) @ R3(E)

    " R(t): Earth rotation angle from UT1 = TAI + (UT1-TAI). "
    ut1Day, ut1Seconds = normaliseDaySeconds(taiDay, taiSeconds + eop['UT1-TAI'])
    cirsToTirs = R3(earthRotationAngle(ut1Day, ut1Seconds))

    " W(t): polar motion and the TIO locator s' (IERS 2010 eqs. 5.3 and 5.13). "
    sPrime = -47e-6*ARCSEC_TO_RAD*t
    tirsToItrs = R1(-eop['yp']) @ R2(-eop['xp']) @ R3(sPrime)

    return tirsToItrs @ cirsToTirs @ gcrsToCirs
