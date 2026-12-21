# -*- coding: utf-8 -*-
"""
Created on Sat Feb 28 22:08:40 2015

@author: alek

"""

#%% ROADMAP (December 2026). Search for "TODO(step N)" to find the notes.
"""
Step 1 - DONE: Python 3.14 modernisation. pytz and pandas removed; Matplotlib
    API updated; EGM96 file parsing made robust.
Step 2 - DONE: time as float seconds since epoch_0; reference frames without
    astropy; geocentric latitude. See calculateGeocentricLatLon and frames.py.
Step 3 - TODO: geopotential acceleration rewrite, which also removes scipy.
    See calculateGravityAcceleration.
Step 4 - TODO: diagnostics (orbital energy, orbital elements, inclined test
    orbit). See the "COMPUTE DERIVED QUANTITIES" and initial-state cells.
Step 5 - TODO: atmospheric drag fixes. See calculateDragAcceleration.
Step 6 - DONE (together with step 2): full IERS 2010 GCRS <-> ITRS
    transformation with IAU 2006/2000A precession-nutation, IERS EOP (UT1-UTC,
    polar motion, dX/dY from data/finals2000A.all) and leap seconds. See
    frames.py, which documents the data files and how to update them.

Target dependencies: Python standard library, numpy and matplotlib only, so
that the propagator core can be ported to C/C++ with nothing but <cmath>.
Keep the force model code to plain arithmetic, trigonometry and small
fixed-size arrays (3-vectors, 3x3 matrices, 2D coefficient tables); keep numpy
conveniences such as broadcasting and fancy indexing in plotting and
post-processing.
"""

import functools
import math
from datetime import datetime, timedelta, timezone

import numpy
import matplotlib.pyplot

import nrlmsise_00_header, nrlmsise_00
import frames
import spaceWeather
from constants import GM, EARTH_EQUATORIAL_RADIUS
from utilities import Arrow3D

# TODO(step 3): scipy is only used for scipy.special.legendre in
#   calculateGravityAcceleration, which is the wrong function anyway (see the
#   notes there). Delete this import once the geopotential is rewritten.
#   Before this change, scipy.special was never imported explicitly. It only
#   worked because "import scipy.integrate" imports it internally.
import scipy.special

#%% Helper functions.
def readEGM96Coefficients():
    """ Read the EGM96 gravitational field model coefficients from the
    EGM96coefficients file, to be used in calculateGravityAcceleration.

    The file is opened with a relative path, so run the script from the
    repository folder. It contains degrees 2 to 304 complete, but degree 305
    only up to order 264, and nothing above it: the file is truncated (the
    full EGM96 model goes to degree and order 360). So use
    forceModel['maxDegree'] <= 304.
    Degrees 0 and 1 are added here: C_00 = 1 (the central term) and C_10 = C_11 = S_11 = 0
    (because the origin is at the Earth's centre of mass).

    Arguments
    ----------
    None.

    Returns
    ----------
    2-tuple of dicts (Ccoeffs, Scoeffs) with the FULLY NORMALISED, dimensionless
        coefficients C-bar_nm and S-bar_nm. The keys are the degrees n (int,
        0 to 305), and each value is a list of floats of length n+1 (except
        for the truncated degree 305) indexed by the order m, so C-bar_nm is Ccoeffs[n][m]. S-bar_n0 is always 0.
    
    Reference
    ----------
    EGM96 coefficients have been downloaded from:
        ftp://cddis.gsfc.nasa.gov/pub/egm96/general_info/readme.egm96

    TODO(step 3): these coefficients are FULLY NORMALISED (C-bar_nm, S-bar_nm).
        Any formula that uses them must therefore use fully normalised
        associated Legendre functions P-bar_nm, or convert the coefficients
        to un-normalised values first:
            C_nm = N_nm * C-bar_nm,   S_nm = N_nm * S-bar_nm,
            N_nm = sqrt( (2 - delta_0m) * (2n+1) * (n-m)! / (n+m)! ),
        where delta_0m = 1 if m == 0, else 0. The factorials overflow or lose
        precision above degree ~60. For high degrees, stay normalised and use
        normalised recursions, e.g. Holmes & Featherstone (2002), J. Geodesy 76.
        Sanity check: J2 = -sqrt(5) * C-bar_20 = 1.0826e-3.
    TODO(step 3): for portability to C/C++, consider storing the coefficients
        in two 2D arrays C[n][m] and S[n][m] of size
        (maxDegree+1) x (maxDegree+1), lower triangle used, instead of a
        dict of lists. Only read degrees up to maxDegree.
    """
    " Read the coefficients. "
    # Each line is: degree, order, C, S, sigma C, sigma S, separated by one or
    # more spaces. str.split() with no argument handles any amount of
    # whitespace (the old csv.reader with delimiter=" " did not).
    degrees = []; orders = []; CcoeffsTemp = []; ScoeffsTemp = [];
    with open("EGM96coefficients", "r") as egm96file:
        for line in egm96file:
            fields = line.split()
            if not fields: # Skip empty lines, if any.
                continue
            degrees.append( int(fields[0]) )
            orders.append( int(fields[1]) )
            CcoeffsTemp.append( float(fields[2]) )
            ScoeffsTemp.append( float(fields[3]) )

    " Parse C and S coefficients to an easily usable format. "
    # Store a list of coefficients corresponding to the given degree of len( no. orders corresponding to this degree ).
    Ccoeffs = {0:[1],1:[0,0]}; Scoeffs ={0:[0],1:[0,0]}; # Initial coefficients for spherical Earth. C_10, C_11, and S_11 are 0 if the origin is at the geocentre.
    for i in range(len(degrees)): # Initialise emoty lists.
        Ccoeffs[degrees[i]] = []
        Scoeffs[degrees[i]] = []
    
    for i in range(len(degrees)): # Store the coefficients.
        Ccoeffs[degrees[i]].append( CcoeffsTemp[i] )
        Scoeffs[degrees[i]].append( ScoeffsTemp[i] )
        
    return Ccoeffs, Scoeffs

def getGeopotentialCoefficients(gravityField, elapsedSecs, maxDegree):
    """ Get the geopotential coefficients that apply at a given epoch.

    The Earth's gravity field changes with time, so the force model asks for
    the coefficients at every epoch instead of using a fixed set. For now this
    returns the static EGM96 coefficients unchanged.

    TODO(step 3, after the geopotential works): add the time-variable part of
    the field, as corrections Delta-C_nm(t), Delta-S_nm(t) to the static
    coefficients, following the IERS Conventions 2010, Chapter 6:
        - Secular rates of the low-degree zonals (C20, C30, C40), mostly from
          post-glacial rebound. EGM96 refers to epoch 1986.0, so they're
          needed to bring it to the propagation epoch (Section 6.1).
        - Solid Earth tides from the Sun and the Moon (Section 6.2). Usually
          the largest time-variable term. Needs the Sun and Moon positions,
          which luni-solar gravity needs anyway.
        - Ocean tides (Section 6.3).
        - Solid Earth and ocean pole tides, from polar motion, mostly in C21
          and S21 (Sections 6.4 and 6.5). Uses xp, yp from frames.EOP.
    Watch the tide system: the IERS models assume a particular permanent-tide
    convention for C20 ("zero tide" or "tide free"); check which one EGM96
    uses before adding the solid Earth tides, or the permanent tide is
    counted twice or not at all.

    Arguments
    ----------
    gravityField - dict with keys 'C' and 'S', the static, fully normalised
        coefficients as returned by readEGM96Coefficients (dicts keyed by
        degree n, with lists indexed by order m).
    elapsedSecs - float, SI seconds elapsed since the initial epoch, epoch_0.
        Unused until the time-variable terms are added.
    maxDegree - int, highest degree needed. Unused for now; useful to compute
        only the corrections that are needed.

    Returns
    ----------
    2-tuple (C, S) of the fully normalised coefficients at the epoch, in the
        same format as gravityField['C'] and gravityField['S'].
    """
    return gravityField['C'], gravityField['S']

# Old note: "RK4 causes some numerical oscillation and dissipation in
#   propagation, even in two-body problem. Need something better."
# TODO(step 4): this RK4 is NOT the cause. Tested in December 2026 on the
#   two-body problem with the same initial state, a 10 s step and 50 orbits:
#   the relative error in specific orbital energy was 1.4e-9 and the radius
#   error was 1 cm. The apparent dissipation comes from (a) the energy formula
#   in the "COMPUTE DERIVED QUANTITIES" cell, which is wrong, and (b) the wrong
#   geopotential acceleration (step 3), which makes the "circular" orbit
#   non-circular. Keep RK4 for now. Later options: an adaptive embedded
#   Runge-Kutta method such as RKF45 or Dormand-Prince DOP853, which is easy
#   to port to C, with step-size control based on a position error tolerance.
def RungeKutta4(X, t, dt, rateOfChangeFunction):
    """ Use the classical fourth-order Runge-Kutta method to propagate a system
    of ordinary differential equations dX/dt = f(X, t) from state X at time t
    by one fixed time step dt. The local truncation error is O(dt^5), the
    global error O(dt^4).

    Arguments
    ----------
    X - numpy.ndarray of shape (6,) with three Cartesian positions and three
        velocities in the inertial frame (GCRS), in m and m/s, respectively.
    t - float, time at which X is defined, in SI seconds elapsed since the
        initial epoch, epoch_0.
    dt - float, time step in seconds. May be negative to propagate backwards.
    rateOfChangeFunction - callable f(X, t) that takes a state like X and a
        time like t, and returns a numpy.ndarray of shape (6,) with the rates of
        change of X: three velocities (m/s) and three accelerations (m/s^2)
        in the same frame as X. E.g. computeRateOfChangeOfState.

    Returns
    ----------
    numpy.ndarray of shape (6,), the state propagated to time t+dt, in the
        same frame and units as X.
    """
    dxdt = rateOfChangeFunction(X, t)
    k0 = dt*dxdt
    k1 = dt*rateOfChangeFunction(X+k0/2., t+dt/2.)
    k2 = dt*rateOfChangeFunction(X+k1/2., t+dt/2.)
    k3 = dt*rateOfChangeFunction(X+k2, t+dt)
    return X + (k0+2.*k1+2.*k2+k3)/6.

#%%  PROPAGATION FUNCTIONS.
def calculateGeocentricLatLon(stateVec, elapsedSecs):
    """ Calculate the geocentric co-latitude (measured from the north pole, not
    the equator), longitude and radius corresponding to the state vector given
    in the inertial frame (GCRS) at a certain epoch.

    The position is rotated from GCRS to the Earth-fixed ITRS with the full
    IERS 2010 / IAU 2006/2000A transformation (precession, nutation, Earth
    rotation from UT1, polar motion), see frames.py. Then, in ITRS:
        lat = atan2(z, sqrt(x^2 + y^2)),  colat = pi/2 - lat,
        lon = atan2(y, x).
    atan2 is used instead of asin(z/r), because asin loses precision near the
    poles (its derivative is infinite there).

    These are GEOCENTRIC (spherical) coordinates, as needed by the spherical-
    harmonic geopotential. They're not the GEODETIC latitude and altitude of
    maps, GNSS receivers and atmosphere models such as NRLMSISE-00 (step 5).

    Arguments
    ----------
    stateVec - numpy.ndarray of shape (6,) with three Cartesian positions and
        three velocities in the GCRS in metres and metres per second,
        respectively.
    elapsedSecs - float, SI seconds elapsed since the initial propagation
        epoch, epoch_0 (a global UTC datetime set in the settings cells).

    Returns
    ----------
    3-tuple of floats:
        - geocentric co-latitude in radians, in [0, pi] (0 at the north pole),
        - longitude in radians, in (-pi, pi], positive east of Greenwich,
        - geocentric radius in the distance units of stateVec.

    TODO(step 3): the gravity acceleration computed in ITRS has to be rotated
        back to GCRS with the transpose of the same matrix:
            M = frames.gcrsToItrsMatrix(epoch_0, elapsedSecs)
            a_gcrs = M.T @ a_itrs
        (M is cached, so calling gcrsToItrsMatrix again with the same
        arguments is cheap.) The Cunningham V/W recursion needs r_itrs itself,
        not colat/lon, so it may be simpler to call M @ stateVec[:3] directly
        in calculateGravityAcceleration.
    TODO(step 5): NRLMSISE-00 needs GEODETIC latitude and altitude above the
        WGS-84 ellipsoid (constants.WGS84_SEMI_MAJOR_AXIS and
        constants.WGS84_FLATTENING). Add a small
        ITRS -> geodetic function: Bowring's method, or the iterative
        ECEF -> lat/lon algorithm in Vallado, Chapter 3. Both use only sqrt,
        atan2, sin and cos.
    """
    rotationMatrix = frames.gcrsToItrsMatrix(epoch_0, elapsedSecs) # GCRS -> ITRS.
    x, y, z = rotationMatrix @ stateVec[:3] # Earth-fixed position.

    r = math.sqrt(x*x + y*y + z*z) # Same as the norm of the GCRS position: rotations preserve length.
    colat = math.pi/2.0 - math.atan2(z, math.sqrt(x*x + y*y))
    lon = math.atan2(y, x)

    return colat, lon, r

def calculateDragAcceleration(stateVec, elapsedSecs, forceModel, satellite):
    """ Calculate the acceleration due to atmospheric drag acting on the
    satellite at a given state (3 positions and 3 velocities) and epoch,
    using the NRLMSISE-00 atmospheric density model.

    The space weather (F10.7, its 81-day average, daily Ap and the 3-hourly ap
    history) is looked up at the epoch from data/SW-All.csv with
    spaceWeather.getSpaceWeather, so it changes during the propagation.

    Arguments
    ----------
    stateVec - numpy.ndarray of shape (6,) with three Cartesian positions and
        three velocities in the inertial frame (GCRS), in m and m/s,
        respectively.
    elapsedSecs - float, SI seconds elapsed since the initial epoch, epoch_0,
        at which the acceleration is to be computed. Used for the space
        weather; the epoch-dependent NRLMSISE-00 inputs (day of year, time of
        day, local solar time) are still missing, see the TODO below.
    forceModel - dict with the force model settings (see the "FORCE MODEL
        SETTINGS" cell). Uses 'nrlmsiseFlags', a
        nrlmsise_00_header.nrlmsise_flags with the model switches.
    satellite - dict with the satellite properties (see the "SATELLITE" cell):
        'mass' - float, mass in kg,
        'Cd' - float, dimensionless drag coefficient,
        'dragArea' - float, cross-sectional area exposed to the flow, in m^2.

    Returns
    ----------
    numpy.ndarray of shape (3,) with the three Cartesian components of the
        drag acceleration in m/s^2 in the inertial frame (GCRS). NB the
        current implementation is wrong, see TODO(step 5) below.

    TODO(step 5): fix the drag model. It has four bugs, then missing inputs.
    -------------------------------------------------------------------------
    BUG 1 - altitude: alt=norm(r)/1000 is the geocentric RADIUS (~6878 km), not
        the altitude (~500 km). NRLMSISE-00 then returns almost no density.
        Use the geodetic altitude above WGS-84 from the ECEF -> geodetic
        function (see TODO(step 5) in calculateGeocentricLatLon). The quick
        fix is the altitude above a
        spherical Earth, norm(r) - EARTH_EQUATORIAL_RADIUS.
    BUG 2 - units: output d[5] is in g/cm^3 when flags.switches[0] == 0.
        Since 1 g/cm^3 = 1000 kg/m^3, the conversion is *1000, not /1000.
        Alternatively, set nrlmsiseFlags.switches[0] = 1 for SI output
        (kg/m^3), and then don't convert at all.
    BUG 3 - flags: nrlmsise_flags() initialises ALL switches to 0, which turns
        OFF every variation in the model (F10.7, time-independent and
        annual/semiannual variations, diurnal, geomagnetic activity ...).
        The standard setting is switches[0] = 0 (or 1 for SI, see above) and
        switches[1..23] = 1; see nrlmsise_00_test.py. Set it once where
        nrlmsiseFlags is created. switches[9] = -1 makes the model use the
        3-hourly ap history (filled from data/SW-All.csv) instead of the daily
        Ap, which models geomagnetic storms better.
    BUG 4 - force direction: numpy.power(v, 2) squares each COMPONENT, so the
        sign is lost and the "drag" always points along -x, -y and -z,
        whatever the direction of motion. The drag acceleration is
            a_drag = -0.5 * rho * (Cd*A/m) * |v_rel| * v_rel,
        with the velocity relative to the co-rotating atmosphere:
            v_rel = v - omega_E x r,
        |omega_E| = constants.EARTH_ROTATION_RATE = 7.292115e-5 rad/s.
        The propagation frame is now GCRS, where the Earth's rotation axis
        (the CIP) is NOT the z-axis: it's tilted by precession-nutation, by
        ~0.15 deg in the 2020s. Either compute v_rel in ITRS, where omega_E is
        along z to well within polar motion:
            v_rel_itrs = M @ v - [0, 0, omega_E] x (M @ r),
            M = frames.gcrsToItrsMatrix(epoch_0, elapsedSecs),
        then rotate the drag acceleration back with M.T. Or use
        omega_E_gcrs = M.T @ [0, 0, omega_E] in GCRS. The 0.15 deg tilt
        changes v_rel by only ~1 m/s, but it costs nothing to get right.
        Wind models are ignored.
    Missing inputs (fill them from epoch and the ECEF state):
        - doy (day of year) and sec (UT seconds of day) from the epoch. The
          function now gets elapsedSecs, so get UTC from
          frames.getTimeScales(epoch_0, elapsedSecs)['UTC'], which is a
          (MJD, seconds of day) pair and handles leap seconds. Then the day
          of year is the MJD minus the MJD of 1 January of that year, + 1.
        - g_lat and g_long: GEODETIC latitude and longitude in DEGREES
          (see calculateGeocentricLatLon). The model expects longitude in
          degrees, either
          -180..180 or 0..360.
        - lst: lstCalc() computes lst = sec/3600 + g_long/15 hours. That's
          correct only once sec and g_long are filled in; with zeros it gives
          0. Note the "local apparent solar time" caveat in
          nrlmsise_00_header.py.
    Use gtd7d() instead of gtd7() for drag. gtd7d's d[5] includes anomalous
        oxygen, which matters above ~500 km (see the nrlmsise_output
        docstring).
    Checks: rho at 400 km should be ~1e-12 to ~1e-11 kg/m^3, depending on
        solar activity. For a 500 km circular orbit with Cd*A/m = 0.011 m^2/kg
        (the default 2.2*5/1000), the semi-major axis should decay by roughly
        tens to hundreds of metres per day, depending on F10.7.
        da/dt = -rho * (Cd*A/m) * sqrt(GM*a) is a good first-order check for
        a circular orbit.
    """
    #    " Prepare the atmospheric density model inputs. "
#    #TODO - calculate the altitude, latitude, longitude in drag calculation
    altitude_km = numpy.linalg.norm(stateVec[:3])/1000.0 #TODO this isn't altitude in km, but radius in km. Is this OK?

    currentSpaceWeather = spaceWeather.getSpaceWeather(epoch_0, elapsedSecs) # Solar and geomagnetic activity at this epoch.
    apHistory = nrlmsise_00_header.ap_array()
    apHistory.a = currentSpaceWeather['apArray']
    NRLMSISEinput = nrlmsise_00_header.nrlmsise_input(year=0, doy=0, sec=0.0, #TODO should account for the actual epoch in drag calculation...
                                        alt=altitude_km, g_lat=0.0, g_long=0.0, #TODO should account for the geodetic latitude and longitude in the drag calculation...
                                        lst=0.0, f107A=currentSpaceWeather['F10.7A'], f107=currentSpaceWeather['F10.7'], #TODO should account for the local solar time in the drag calculation...
                                        ap=currentSpaceWeather['Ap'], ap_a=apHistory)
    nrlmsise_00_header.lstCalc( NRLMSISEinput ) # Calculate the local solar time.
    
    " Use the calculated atmospheric density to compute the drag force. "
    NRLMSISEoutpt = nrlmsise_00_header.nrlmsise_output(); nrlmsise_00.gtd7(NRLMSISEinput, forceModel['nrlmsiseFlags'], NRLMSISEoutpt);
    atmosphericDensity = NRLMSISEoutpt.d[5]/1000.0 # Change from gm/cm3 to kg/m3
    dragForce = -0.5*atmosphericDensity*satellite['dragArea']*satellite['Cd']* numpy.power(stateVec[3:],2) # Drag foce in Newtons.
    return dragForce/satellite['mass']

def calculateGravityAcceleration(stateVec, elapsedSecs, forceModel):
    """ Calculate the acceleration due to the Earth's gravity acting on the
    satellite at a given state (3 positions and 3 velocities). The satellite's
    mass is neglected, i.e. this is the restricted two-body problem plus,
    optionally, the non-spherical part of the Earth's gravity field.

    Uses GM and EARTH_EQUATORIAL_RADIUS from constants.py, and epoch_0
    (through calculateGeocentricLatLon). The geopotential coefficients are
    looked up at the epoch with getGeopotentialCoefficients.

    Arguments
    ----------
    stateVec - numpy.ndarray of shape (6,) with three Cartesian positions and
        three velocities in the inertial frame (GCRS), in m and m/s,
        respectively. Only the positions are used.
    elapsedSecs - float, SI seconds elapsed since the initial epoch, epoch_0,
        at which the acceleration is to be computed. Needed for the
        Earth-fixed position and the coefficients when 'useGeoid' is True.
    forceModel - dict with the force model settings (see the "FORCE MODEL
        SETTINGS" cell). Uses:
        'useGeoid' - bool, whether to use the EGM96 geopotential expansion
            up to 'maxDegree' (True) or only the central, point-mass term
            (False),
        'maxDegree' - int, highest degree of the expansion,
        'gravityField' - dict with the static coefficients 'C' and 'S'.

    Returns
    ----------
    numpy.ndarray of shape (3,) with the three Cartesian components of the
        gravitational acceleration in m/s^2 in the inertial frame (GCRS).
        NB the useGeoid=True branch is wrong, see TODO(step 3) below.

    TODO(step 3): rewrite the geopotential acceleration. Problems found:
    -------------------------------------------------------------------
    The potential (e.g. Montenbruck & Gill, "Satellite Orbits", Section 3.2) is
        U = GM/r * sum_{n=0}^{N} (R/r)^n * sum_{m=0}^{n}
                P-bar_nm(sin(lat)) * (C-bar_nm*cos(m*lon) + S-bar_nm*sin(m*lon)),
    with geocentric latitude lat (sin(lat) = cos(colat)) and fully normalised
    associated Legendre functions P-bar_nm.
    BUG 1 - wrong function: scipy.special.legendre(n) returns a numpy.poly1d
        for the ordinary Legendre polynomial P_n(x). Indexing it,
        legendreCoeffs[order], gives the polynomial COEFFICIENT of x^order,
        not P_nm evaluated at anything. That number is then multiplied by
        cos(colat), instead of the polynomial being evaluated at cos(colat).
        Example for n=2, m=0 at colat = 10, 45 and 80 deg:
            current code:  -0.4924, -0.3536, -0.0868
            P-bar_20:      +2.1349, +0.5590, -1.0169
        (P-bar_20(x) = sqrt(5)*(1.5*x^2 - 0.5).) Orders m > 0 need the
        ASSOCIATED functions P_nm, which carry a factor (1-x^2)^(m/2) = sin(colat)^m.
    BUG 2 - normalisation: EGM96 coefficients are fully normalised (see
        readEGM96Coefficients), so P_nm must be normalised the same way.
    BUG 3 - acceleration is not U/r along -r_hat: the code computes
        a = U/r * (-r/|r|). That's only correct for the central (n=0) term.
        The acceleration is the gradient, a = grad(U), and the non-central
        terms have latitude and longitude components. This is why the orbit
        never leaves its initial plane (see also the "RAAN" note in the
        "COMPUTE DERIVED QUANTITIES" cell).
    BUG 4 - frames: U is a function of Earth-fixed coordinates, but the
        direction is taken from the INERTIAL stateVec (old TODO below). The
        gradient must be computed in ECEF and rotated to ECI:
        a_gcrs = M.T @ a_itrs, with M = frames.gcrsToItrsMatrix(epoch_0,
        elapsedSecs) (see calculateGeocentricLatLon).
    BUG 5 - equator special case: "abs(colatitude-math.pi/2. <= 1E-16)" takes
        abs() of a BOOLEAN (bracket in the wrong place). The second clause,
        abs(colatitude-3*math.pi/2. <= 1E-16), is True for every colatitude in
        [0, pi], so the "equator" branch ALWAYS runs. The current potential
        therefore doesn't depend on latitude at all, only on r and longitude.
        The special case isn't needed anyway:
        nothing is singular at the equator. The real singularities, in
        spherical-coordinate gradients, are at the POLES (division by
        cos(lat)), and the recommended method below avoids them.
    Recommended method: the Cunningham (1970) V_nm/W_nm recursion, as given in
        Montenbruck & Gill, "Satellite Orbits", Sections 3.2.4-3.2.5. It takes r_ecef = (x, y, z) and returns the Cartesian
        a_ecef directly, using only +, -, *, / (not even trigonometry), with
        no singularities. It ports to C almost line by line:
          - V_00 = R/r, W_00 = 0, then the vertical and diagonal recursions for
            V_nm, W_nm up to degree N+1 (the acceleration needs one degree more
            than the potential).
          - a_x, a_y, a_z sums over (n, m) using UN-normalised C_nm, S_nm.
            Convert from the normalised coefficients with N_nm (see
            readEGM96Coefficients) up to degree ~60.
          - Keep the loops plain (for n, for m) with 2D arrays V[n][m] and
            W[n][m], which map one-to-one onto C arrays.
        Then remove scipy completely: it's not needed anywhere else.
    Alternative: derive dU/dr, dU/dlat and dU/dlon with normalised P-bar_nm
        and dP-bar_nm/dlat recursions, then transform to Cartesian. This is
        more work, and it's singular at the poles.
    Checks, in order:
        a) forceModel['maxDegree'] = 0 must reproduce the two-body
           acceleration exactly.
        b) Compare a_ecef against a central finite difference of U (write a
           separate potential function from the formula above; a step of
           ~1 m in each coordinate is fine). Agreement should be ~1e-9
           relative. This also gives a corrected potential for
           visualiseEGM96.py, which has the same BUG 1.
        c) J2-only, i.e. C20 only: |a_J2|/|a_0| ~ 1e-3 in LEO, and the
           orbital energy 0.5*v.v - U is conserved, because a zonal field is
           axially symmetric and so doesn't change with Earth rotation.
        d) Secular RAAN drift from the propagation vs the analytical value
           (step 4): dRAAN/dt = -1.5*n*J2*(R/p)^2*cos(i).
        e) Full field: energy in ECI is NOT conserved (tesseral terms
           rotate). The Jacobi integral in ECEF,
           0.5*|v_ecef|^2 - 0.5*|omega_E x r|^2 - U, is.
    """
    if forceModel['useGeoid']:
        " Compute geocentric co-latitude, longitude & radius. "
        colatitude,longitude,r = calculateGeocentricLatLon(stateVec, elapsedSecs)
        maxDegree = forceModel['maxDegree']
        Ccoeffs, Scoeffs = getGeopotentialCoefficients(forceModel['gravityField'],
                                                       elapsedSecs, maxDegree) # Coefficients at this epoch.

        " Find the gravitational potential at the desired point. "
        # See Eq. 1 in Cunningham (1996) for the general form of the geopotential expansion.
        gravitationalPotential = 0.0 # Potential of the gravitational field at the stateVec location.
        for degree in range(0, maxDegree+1): # Go through all the desired orders and compute the geoid corrections to the sphere.
            temp = 0. # Contribution to the potential from the current degree and all corresponding orders.
            legendreCoeffs = scipy.special.legendre(degree) # Legendre polynomial coefficients corresponding to the current degree.
            for order in range(degree+1): # Go through all the orders corresponding to the currently evaluated degree.
                if (abs(colatitude-math.pi/2. <= 1E-16)) or (abs(colatitude-3*math.pi/2. <= 1E-16)): # We're at the equator, cos(colatitude) will be zero and things will break.
                    temp += legendreCoeffs[order] *         1.0          * (Ccoeffs[degree][order]*math.cos( order*longitude ) + Scoeffs[degree][order]*math.sin( order*longitude ))
                else:
                    temp += legendreCoeffs[order] * math.cos(colatitude) * (Ccoeffs[degree][order]*math.cos( order*longitude ) + Scoeffs[degree][order]*math.sin( order*longitude ))

            gravitationalPotential += math.pow(EARTH_EQUATORIAL_RADIUS/r, degree) * temp # Add the contribution from the current degree.

        gravitationalPotential *= GM/r # Final correction (*GM for acceleration, /r to get r^(n+1) in the denominator).

        " Compute the acceleration due to the gravity potential at the given point. "
        # stateVec is defined w.r.t. Earth's centre of mass, so no need to account
        # for the geoid shape here.
        #TODO here we're mixing stateVec in inertial, and gravity potential defined in Earth-fixed frames...
        
        gravityAcceleration = gravitationalPotential/r* (-1.*stateVec[:3]/r) # First divide by the radius to get the acceleration value, then get the direction (towards centre of the Earth).
    else:
        r = numpy.linalg.norm(stateVec[:3]) # Earth-centred radius.
        gravityAcceleration = GM/(r*r) * (-1.*stateVec[:3]/r) # First compute the magnitude, then get the direction (towards centre of the Earth).

    return gravityAcceleration
    
def computeRateOfChangeOfState(stateVector, elapsedSecs, forceModel, satellite):
    """ Compute the rate of change of the state vector, i.e. the right-hand side
    of the equations of motion dX/dt = f(X, t), for use with RungeKutta4.

    RungeKutta4 calls the rate-of-change function with (X, t) only, so bind
    the other two arguments first, e.g.
        functools.partial(computeRateOfChangeOfState, forceModel=forceModel,
                          satellite=satellite).

    Arguments
    ----------
    stateVector - numpy.ndarray of shape (6,) with three Cartesian positions
        and three velocities in the inertial frame (GCRS), in m and m/s,
        respectively.
    elapsedSecs - float, SI seconds elapsed since the initial epoch, epoch_0,
        at which the rate of change is to be computed.
    forceModel - dict with the force model settings (see the "FORCE MODEL
        SETTINGS" cell): 'useGeoid', 'maxDegree' and 'gravityField' for
        calculateGravityAcceleration; 'useDrag' (bool, whether to add the
        drag acceleration) and 'nrlmsiseFlags' for calculateDragAcceleration.
    satellite - dict with the satellite properties (see the "SATELLITE"
        cell), used by calculateDragAcceleration.

    Returns
    ----------
    numpy.ndarray of shape (6,): the velocity (rate of change of position,
        m/s) followed by the total acceleration (rate of change of velocity,
        m/s^2), in the same frame as stateVector.
    """
    # A vector of the gravity force from EGM96 model.
    gravityAcceleration = calculateGravityAcceleration(stateVector, elapsedSecs,
                                                       forceModel)

    if forceModel['useDrag']:
        # A vector of the drag computed with NRLMSISE-00.
        dragAcceleration = calculateDragAcceleration(stateVector, elapsedSecs,
                                                     forceModel, satellite)
    else:
        dragAcceleration = [0.,0.,0.]
    
    stateDerivatives = numpy.zeros(6);
    stateDerivatives[:3] = stateVector[3:]; # Velocity is the rate of change of position.
    stateDerivatives[3:] = dragAcceleration+gravityAcceleration # Compute the acceleration i.e. the rate of change of velocity.
    return stateDerivatives

def calculateCircularPeriod(stateVec):
    """ Calculate the period of a circular Keplerian (two-body) orbit with the
    radius of the given position: T = 2*pi*sqrt(r^3/GM), with GM from
    constants.py. The velocity is ignored, so this is only the actual period
    if the orbit really is circular.

    Arguments
    ----------
    stateVec - numpy.ndarray of shape (6,) (or (3,)) whose first three
        elements are the Cartesian position in m, in any geocentric frame.

    Returns
    ----------
    float, the period of the circular orbit in seconds.
    """
    return 2*math.pi*numpy.sqrt(math.pow(numpy.linalg.norm(stateVec[:3]),3)/GM)

#%% FORCE MODEL SETTINGS.
# Everything the force model needs is passed to the force functions explicitly
# in two dicts, forceModel and satellite (see computeRateOfChangeOfState), not
# read from globals, so each propagation uses exactly the model it's given.
# Inputs that change with time aren't stored as numbers at all: the force
# functions look them up at every epoch:
#   - space weather (F10.7, F10.7A, Ap, 3-hourly ap) from data/SW-All.csv,
#     with spaceWeather.getSpaceWeather,
#   - geopotential coefficients with getGeopotentialCoefficients (static
#     EGM96 for now, see the TODO there),
#   - Earth orientation from data/finals2000A.all, with frames.gcrsToItrsMatrix.

" Atmospheric density model settings. "
# TODO(step 5): all 24 switches default to 0 here, which disables every
#   variation in NRLMSISE-00. Set switches[1:24] = 1 (as nrlmsise_00_test.py
#   does) and decide on switches[0] (0: g/cm^3 output, 1: SI kg/m^3). See the
#   notes in calculateDragAcceleration.
NRLMSISEflags = nrlmsise_00_header.nrlmsise_flags()

forceModel = {
    'useGeoid': True, # Whether to use the EGM96 geopotential expansion (True) or only the central term, i.e. the two-body problem (False).
    'maxDegree': 2, # Maximum degree of the geopotential harmonic expansion. 0 equates to the two-body problem.
    'gravityField': dict(zip(('C', 'S'), readEGM96Coefficients())), # Static EGM96 coefficients; see getGeopotentialCoefficients.
    'useDrag': False, # Whether to account for drag acceleration (True), or ignore it (False).
    'nrlmsiseFlags': NRLMSISEflags, # NRLMSISE-00 model switches.
}

#%% SATELLITE.
# TODO: these are constant during a propagation for now. When manoeuvres are
#   added, the mass changes: make it a 7th element of the state vector, with
#   dm/dt = -thrust/(Isp*g0) from the thrust model, so that RK4 integrates it
#   together with the position and velocity. Cd and the drag area depend on
#   the attitude (and Cd on the flow regime), so they could become functions
#   of the state and epoch instead of numbers.
satellite = {
    'mass': 1000., # kg
    'Cd': 2.2, # Drag coefficient, dimensionless.
    'dragArea': 5.0, # Area exposed to atmospheric drag, m^2.
}

#%% PROPAGATE THE ORBIT NUMERICALLY.

" Initial state of the satellite. "
# TODO(step 4): this initial state is a POLAR orbit: position along +X and
#   velocity along +Z give i = 90 deg and RAAN = 0. J2 nodal regression is
#       dRAAN/dt = -1.5 * n * J2 * (R/p)^2 * cos(i),
#   which is ZERO at i = 90 deg, so "the object never drifts in RAAN" (old
#   TODO below the propagation loops) is physically correct for this case.
#   (With the current radial-only "geopotential", the orbit can't leave the
#   X-Z plane anyway.) For validating step 3, start from an inclined orbit
#   using utilities.coe2rv, e.g. a sun-synchronous orbit:
#       sma = EARTH_EQUATORIAL_RADIUS + 700e3, ecc = 0.001, incl = 98.19 deg,
#   which should give dRAAN/dt ~ +0.9856 deg/day (360 deg per year).
state_0 = numpy.array([EARTH_EQUATORIAL_RADIUS+500.0e3,0.,0.,0.,0.,0.]) # Initial state vector with Cartesian positions and velocities in m and m/s.
state_0[5] = numpy.sqrt( GM/numpy.linalg.norm(state_0[:3]) ) # Simple initial condition for test purposes: a circular orbit with velocity pointing along the +Z direction.
epoch_0 = datetime(2017, 9, 27, 12, 22, 0, 200, tzinfo=timezone.utc) # NB the 7th argument is microseconds, i.e. this is 12:22:00.000200.
initialOrbitalPeriod = calculateCircularPeriod(state_0) # Orbital period of the initial circular orbit.

# TODO(step 3): delete this commented-out block. It's an old copy of the
#   (wrong) geopotential code from calculateGravityAcceleration.
######## Initial gravity acceleration - redundant because will be re-computed in computeRateOfChangeOfState?
# Ccoeffs = {0:[1],1:[0,0],2:[-0.484165371736E-03,0,0],3:[0,0,0,0]};
# Scoeffs = {0:[0],1:[0,0],2:[0,0,0],3:[0,0,0,0]}
# colatitude,longitude,geocentricRadius = calculateGeocentricLatLon(state_0, 0)
#
# gravitationalPotential = 0.0 # Potential of the gravitational field at the stateVec location.
# for degree in range(0, MAX_DEGREE+1): # Go through all the desired orders and compute the geoid corrections to the sphere.
#         temp = 0. # Contribution to the potential from the current degree and all corresponding orders.
#         legendreCoeffs = scipy.special.legendre(degree) # Legendre polynomial coefficients corresponding to the current degree.
#         for order in range(degree+1): # Go through all the orders corresponding to the currently evaluated degree.
#             if colatitude-math.pi/2. <= 1E-16: # We're at the equator, cos(colatitude) will be zero and things will break.
#                 temp += legendreCoeffs[order] *         1.0          * (Ccoeffs[degree][order]*math.cos( order*longitude ) + Scoeffs[degree][order]*math.sin( order*longitude ))
#             else:
#                 temp += legendreCoeffs[order] * math.cos(colatitude) * (Ccoeffs[degree][order]*math.cos( order*longitude ) + Scoeffs[degree][order]*math.sin( order*longitude ))
#
#         gravitationalPotential += math.pow(EARTH_EQUATORIAL_RADIUS/geocentricRadius, degree) * temp # Add the contribution from the current degree.
#
# gravitationalPotential *= GM/geocentricRadius # Final correction.
# gravityAcceleration = gravitationalPotential/geocentricRadius * (-1.*state_0[:3]/numpy.linalg.norm(state_0[:3])) # First divide by the radius to get the acceleration value, then get the direction (towards centre of the Earth).

" Propagation time settings. "
INTEGRATION_TIME_STEP_S = 10.0 # Time step at which the trajectory will be propagated.
NO_ORBITS = 50 # For how many orbits to propagate.

# Epochs from epoch_0 to epoch_0 + NO_ORBITS*initialOrbitalPeriod (inclusive)
# every INTEGRATION_TIME_STEP_S. This replaces pandas.date_range.
numberOfSteps = int(NO_ORBITS*initialOrbitalPeriod // INTEGRATION_TIME_STEP_S)
epochsOfInterest = numpy.array([epoch_0 + timedelta(seconds=i*INTEGRATION_TIME_STEP_S)
                                for i in range(numberOfSteps+1)])
elapsedSecsOfInterest = numpy.array([t.total_seconds() for t in epochsOfInterest - epoch_0])

propagatedStates = numpy.zeros( (len(epochsOfInterest),6) ) # State vectors at the  epochs of interest.
propagatedStates2Body = numpy.zeros( (len(epochsOfInterest),6) ) # W/o geoid, i.e. two-body acceleration for comparison.

" Actual numerical propagation main loop. "
# RungeKutta4 calls the rate-of-change function as f(X, t); partial binds the
# force model and satellite properties of this propagation.
rateOfChange = functools.partial(computeRateOfChangeOfState,
                                 forceModel=forceModel, satellite=satellite)
propagatedStates[0,:] = state_0 # Apply the initial condition.
for i in range(1, len(epochsOfInterest)): # Propagate the state to all the desired epochs statring from state_0.
    propagatedStates[i,:] = RungeKutta4(propagatedStates[i-1], elapsedSecsOfInterest[i-1],
                                        INTEGRATION_TIME_STEP_S, rateOfChange)
    #TODO check if altitude isn't too low during propagation.

# Propagate with two-body for comparison: a copy of the force model with only
# the central gravity term. forceModel itself is unchanged.
forceModel2Body = dict(forceModel, useGeoid=False, useDrag=False)
rateOfChange2Body = functools.partial(computeRateOfChangeOfState,
                                      forceModel=forceModel2Body, satellite=satellite)
propagatedStates2Body[0,:] = state_0 # Apply the initial condition.
for i in range(1, len(epochsOfInterest)): # Propagate the state to all the desired epochs statring from state_0.
    propagatedStates2Body[i,:] = RungeKutta4(propagatedStates2Body[i-1], elapsedSecsOfInterest[i-1],
                                        INTEGRATION_TIME_STEP_S, rateOfChange2Body)

#TODO the object never drifts in RAAN, so there is a problem somewhere.... all(propagatedStates[:,1]==0.0) all(propagatedStates[:,4]==0.0)

#%% COMPUTE DERIVED QUANTITIES.
" Compute quantities derived from the propagated state vectors. "
# TODO(step 4): fix the specific orbital energy. The formula below is
#   |v|^2 - GM*m/r, but the specific (per unit mass) energy is
#       eps = 0.5*|v|^2 - GM/r.
#   Two errors: the missing 0.5, and the satellite mass (1000 kg) multiplying
#   the potential term, which makes it 1000x too large. Plotted, this looks
#   like an oscillating, drifting energy (blamed on RK4 in the old TODO above
#   RungeKutta4). Once the geopotential is in (step 3), use
#   eps = 0.5*|v|^2 - U(r) with the full U for the J2-only energy check.
#   For the full field, use the Jacobi integral in ECEF instead (see the
#   checks in calculateGravityAcceleration).
# TODO(step 4): add more diagnostics for validating the force model:
#   - An rv2coe(position, velocity) function in utilities.py, the inverse of
#     coe2rv (Vallado, Algorithm 9; or Curtis, Algorithm 4.2). Plot RAAN,
#     argument of perigee, inclination and eccentricity against time, and
#     compare the RAAN and perigee rates with the analytical J2 rates:
#       dRAAN/dt = -1.5*n*J2*(R/p)^2*cos(i),
#       dargp/dt =  0.75*n*J2*(R/p)^2*(5*cos(i)^2 - 1),
#     with J2 = -sqrt(5)*C-bar_20 = 1.08263e-3, n = sqrt(GM/a^3),
#     p = a*(1-e^2). Fit a straight line to RAAN(t) over several orbits, as
#     short-period J2 terms oscillate around the secular trend.
#   - Position difference from the two-body run in the radial / along-track /
#     cross-track frame (utilities.inertialToRTC). This shows the size of the
#     perturbation far better than the 3D plot. With J2 and the same
#     initial state, expect along-track differences of order tens of km per orbit.
altitudes = numpy.linalg.norm(propagatedStates[:,:3], axis=1) - EARTH_EQUATORIAL_RADIUS # Altitudes above spherical Earth...
specificEnergies = [ numpy.linalg.norm(x[3:])*numpy.linalg.norm(x[3:]) -
                    GM*satellite['mass']/numpy.linalg.norm(x[:3]) for x in propagatedStates] # ...and corresponding specific orbital energies.

altitudes2Body = numpy.linalg.norm(propagatedStates2Body[:,:3], axis=1) - EARTH_EQUATORIAL_RADIUS

#%% PLOT FORMATTING.
ticksFontSize = 15
labelsFontSize = 30
titleFontSize = 34

matplotlib.rc('xtick', labelsize=ticksFontSize) 
matplotlib.rc('ytick', labelsize=ticksFontSize)

#%% FIGURE THAT SHOWS THE EARTH AND SATELLITE TRAJECTORY.
fig = matplotlib.pyplot.figure(figsize=(12,8))
ax = fig.add_subplot(projection='3d') # Axes3D(fig) no longer adds the axes to the figure (Matplotlib >= 3.6).
ax.view_init(elev=45., azim=45.)
figRange = 1.5*EARTH_EQUATORIAL_RADIUS
ax.set_xlim([-figRange, figRange])
ax.set_ylim([-figRange, figRange])
ax.set_zlim([-figRange, figRange])
ax.set_aspect('equal') # Supported for 3D axes since Matplotlib 3.6.

" Plot a sphere that represents the Earth and the coordinate frame. "
N_POINTS = 20 # Number of lattitudes and longitudes used to plot the geoid.
latitudes = numpy.linspace(0, math.pi, N_POINTS) # Geocentric latitudes and longitudes where the geoid will be visualised.
longitudes = numpy.linspace(0, 2*math.pi, N_POINTS)
Xs = EARTH_EQUATORIAL_RADIUS * numpy.outer(numpy.cos(latitudes), numpy.sin(longitudes))
Ys = EARTH_EQUATORIAL_RADIUS * numpy.outer(numpy.sin(latitudes), numpy.sin(longitudes))
Zs = EARTH_EQUATORIAL_RADIUS * numpy.outer(numpy.ones(latitudes.size), numpy.cos(longitudes))
earthSurface = ax.plot_surface(Xs, Ys, Zs, rstride=1, cstride=1, linewidth=0,
                               antialiased=False, shade=False, alpha=0.5)

xArrow = Arrow3D([0, 1.5*EARTH_EQUATORIAL_RADIUS],[0, 0],[0, 0], mutation_scale=20, lw=1, arrowstyle='-|>', color='r')
yArrow = Arrow3D([0, 0],[0, 1.5*EARTH_EQUATORIAL_RADIUS],[0, 0], mutation_scale=20, lw=1, arrowstyle='-|>', color='g')
zArrow = Arrow3D([0, 0],[0, 0],[0, 1.5*EARTH_EQUATORIAL_RADIUS], mutation_scale=20, lw=1, arrowstyle='-|>', color='b')
ax.add_artist(xArrow)
ax.add_artist(yArrow)
ax.add_artist(zArrow)

" Plot the trajectory. "
ax.plot(propagatedStates[:,0],propagatedStates[:,1],propagatedStates[:,2], c='r', lw=2, ls='-')
ax.plot(propagatedStates2Body[:,0],propagatedStates2Body[:,1],propagatedStates2Body[:,2], c='b', lw=2, ls='--')

#%% FIGURE THAT SHOWS THE ALTITUDE AND ORBITAL ENERGY EVOLUTION.
fig2 = matplotlib.pyplot.figure(figsize=(12,8))
ax2=fig2.gca()
ax2_2 = ax2.twinx();
# TODO(step 4): the x axis shows UTC epochs, not "time elapsed (s)". Either fix
#   the label, or plot against float seconds since epoch_0 (step 2), or in
#   orbits (t/initialOrbitalPeriod), which is easier to read for perturbations.
ax2.set_xlabel(r"$Time\ elapsed\ (s)$", fontsize=labelsFontSize)
ax2.set_ylabel(r"$Altitude\ above\ spherical\ Earth\ (m)$", fontsize=labelsFontSize)
ax2_2.set_ylabel(r"$Specific\ orbital\ energy\ (m^2 s^{-2})$", fontsize=labelsFontSize)
ax2.grid(True, which='both')

ax2.plot(epochsOfInterest, altitudes, c='r', lw=2, ls='-')
ax2.plot(epochsOfInterest, altitudes2Body, c='b', lw=2, ls='--')
ax2_2.plot(epochsOfInterest, specificEnergies, c='m', lw=2, ls=':')

#%% FIGURE SHOWING EVOLUTION OF THE POSITION COMPONENTS OVER TIME.
fig3, axarr = matplotlib.pyplot.subplots(3, sharex=True, figsize=(12,8))
axarr[0].grid(linewidth=2); axarr[1].grid(linewidth=2); axarr[2].grid(linewidth=2);
axarr[0].tick_params(axis='both',reset=False,which='both',length=5,width=1.5)
axarr[1].tick_params(axis='both',reset=False,which='both',length=5,width=1.5)
axarr[2].tick_params(axis='both',reset=False,which='both',length=5,width=1.5)

axarr[2].set_xlabel(r'$Time\ elapsed\ (s)$',fontsize=labelsFontSize)
axarr[0].set_ylabel(r'$X\ (m)$',fontsize=labelsFontSize)
axarr[1].set_ylabel(r'$Y\ (m)$',fontsize=labelsFontSize)
axarr[2].set_ylabel(r'$Z\ (m)$',fontsize=labelsFontSize)

axarr[0].plot(epochsOfInterest, propagatedStates[:,0], c='r', lw=2, ls='-')
axarr[1].plot(epochsOfInterest, propagatedStates[:,1], c='r', lw=2, ls='-')
axarr[2].plot(epochsOfInterest, propagatedStates[:,2], c='r', lw=2, ls='-')

axarr[0].plot(epochsOfInterest, propagatedStates2Body[:,0], c='b', lw=2, ls='--')
axarr[1].plot(epochsOfInterest, propagatedStates2Body[:,1], c='b', lw=2, ls='--')
axarr[2].plot(epochsOfInterest, propagatedStates2Body[:,2], c='b', lw=2, ls='--')


#%% SHOW ALL FIGURES.
# One blocking call at the end. fig.show() returns at once when the script is
# run from a terminal, so the windows used to close straight away. In an
# interactive session (Spyder, IPython or VS Code cells) the figures show anyway.
matplotlib.pyplot.show()
