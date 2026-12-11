# -*- coding: utf-8 -*-
"""
Created on Sat Feb 28 22:08:40 2015

@author: alek

===============================================================================
    ROADMAP (December 2026). Search for "TODO(step N)" to find the notes.
===============================================================================
Step 1 - DONE: Python 3.14 modernisation. pytz and pandas removed; Matplotlib
    API updated; EGM96 file parsing made robust.
Step 2 - TODO: time and reference frames without astropy (Earth Rotation Angle,
    geocentric latitude, float-seconds time). See calculateGeocentricLatLon.
Step 3 - TODO: geopotential acceleration rewrite, which also removes scipy.
    See calculateGravityAcceleration.
Step 4 - TODO: diagnostics (orbital energy, orbital elements, inclined test
    orbit). See the "COMPUTE DERIVED QUANTITIES" and initial-state cells.
Step 5 - TODO: atmospheric drag fixes. See calculateDragAcceleration.
Step 6 - TODO: precession, nutation, polar motion and UT1-UTC. See
    calculateGeocentricLatLon.

Target dependencies: Python standard library, numpy and matplotlib only, so
that the propagator core can be ported to C/C++ with nothing but <cmath>.
Keep the force model code to plain arithmetic, trigonometry and small
fixed-size arrays (3-vectors, 3x3 matrices, 2D coefficient tables); keep numpy
conveniences such as broadcasting and fancy indexing in plotting and
post-processing.
"""

import math
from datetime import datetime, timedelta, timezone

import numpy
import matplotlib.pyplot

import nrlmsise_00_header, nrlmsise_00
from utilities import GM, Arrow3D

# TODO(step 3): scipy is only used for scipy.special.legendre in
#   calculateGravityAcceleration, which is the wrong function anyway (see the
#   notes there). Delete this import once the geopotential is rewritten.
#   Before this change, scipy.special was never imported explicitly. It only
#   worked because "import scipy.integrate" imports it internally.
import scipy.special

# TODO(step 2): astropy is only used in calculateGeocentricLatLon for a single
#   GCRS -> ITRS rotation. Replace it with the Earth Rotation Angle rotation
#   described there, then delete these imports. Until then, the script needs
#   astropy installed, even with USE_GEOID = False, because of these imports.
from astropy import coordinates as coord
from astropy import units as u
from astropy.time import Time

def readEGM96Coefficients():
    """ Read the EGM96 gravitational field model coefficients from EGM96coefficients
    file and parse them to be used with computeGravitationalPotential functions.
    
    Returns
    ----------
    2-tuple of the C and S coefficnients of EGM96 model. They are stored in dictionaries
        of list. The keys are degrees of the potential expansion and the values
        of the list entries are the coefficients corresponding to the orders for
        the expansion to a given degree.
    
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
        (MAX_DEGREE+1) x (MAX_DEGREE+1), lower triangle used, instead of a
        dict of lists. Only read degrees up to MAX_DEGREE.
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
# TODO(step 2): pass t as float seconds since epoch_0 instead of a datetime.
#   This avoids building timedelta objects four times per step (slow, and the
#   cause of the old datetime/float mixing bug), and it ports directly to a C
#   double. Convert to a calendar date or Julian date only where it is needed:
#   the Earth Rotation Angle (step 2) and NRLMSISE day of year and seconds of
#   day (step 5).
def RungeKutta4(X, t, dt, rateOfChangeFunction):
    """ Use fourth-order Runge-Kutta numericla integration method to propagate
    a system of differential equations from state X, expressed at time t, by a
    time increment dt. Evolution of the sytstem is given by the rateOfChangeFunction
    that gives the rates of change of all the components of state X.
    
    Arguments
    ----------
    X - numpy.ndarray of shape (1,6) with three Cartesian positions and three velocities
        in an inertial reference frame in metres and metres per second, respectively.
    t - datetime, UTC epoch at which state X is defined
    dt - float, epoch increment to which the state X is to be propagated in seconds.
    rateOfChangeFunction - function that returns a numpy.ndarray of shape (1,3)
        with three Cartesian components of the acceleration in m/s2 given in an
        inertial reference frame. Its arguments are the state X and epoch t.
    
    Returns
    ----------
    numpy.ndarray of shape (1,6) with three Cartesian positions and three velocities
        in an inertial reference frame in metres and metres per second, respectively,
        propagated to time t+dt.
    """
    dxdt = rateOfChangeFunction(X, t)
    k0 = dt*dxdt
    k1 = dt*rateOfChangeFunction(X+k0/2., t+timedelta(seconds=dt/2.))
    k2 = dt*rateOfChangeFunction(X+k1/2., t+timedelta(seconds=dt/2.))
    k3 = dt*rateOfChangeFunction(X+k2, t+timedelta(seconds=dt))
    return X + (k0+2.*k1+2.*k2+k3)/6.

"""
===============================================================================
    PROPAGATION FUNCTIONS.
===============================================================================
"""
def calculateGeocentricLatLon(stateVec, epoch):
    """ Calculate the geocentric co-latitude (measured from the noth pole not
    equator), longitude and radius corresponding to the state vector given in
    inertial frame at a certain epoch.
    
    Arguments
    ----------
    stateVec - numpy.ndarray of shape (1,6) with three Cartesian positions and
        three velocities in an inertial reference frame in metres and metres
        per second, respectively.
    epoch - datetime with the UTC epoch corresponding to the stateVect.
    
    Returns
    ----------
    3-tuple of floats with geocentric latitude, longitude and radius in radians
        and distance units of stateVec.
        
    References
    ----------
    Conversions taken from:
    http://agamenon.tsc.uah.es/Asignaturas/it/rd/apuntes/RxControl_Manual.pdf

    TODO(step 2): replace astropy with a simple Earth-rotation transformation.
    --------------------------------------------------------------------------
    1) Earth Rotation Angle (IERS Conventions 2010, eq. 5.15):
           theta = 2*pi*(0.7790572732640 + 1.00273781191135448*Du),
           Du = JD_UT1 - 2451545.0.
       Wrap theta to [0, 2*pi). Use UT1 = UTC, which is good to within 0.9 s.
       Get the Julian date from a datetime using only the standard library:
           JD = 2451545.0 + (epoch - J2000).total_seconds()/86400,
           J2000 = datetime(2000, 1, 1, 12, tzinfo=timezone.utc).
       This ignores leap seconds, which is fine at this level of accuracy.
       To avoid losing precision in theta, split Du into whole days and the
       fraction of a day, because 1.0027... * Du is large.
       Check: compare theta with a published GMST value for a known epoch
       (e.g. the GMST worked example in Vallado, "Fundamentals of
       Astrodynamics and Applications", Chapter 3). GMST - ERA is the
       precession in right ascension accumulated since J2000 (~46 arcsec/yr,
       i.e. ~0.33 deg in 2026), so expect agreement only to that level.
    2) Rotate the inertial position into the Earth-fixed frame:
           r_ecef = R3(theta) @ r_eci,
           R3(theta) = [[ cos, sin, 0],
                        [-sin, cos, 0],
                        [   0,   0, 1]]
       The acceleration goes back the other way: a_eci = R3(theta).T @ a_ecef.
       This function should therefore also return theta, or the matrix, so
       that calculateGravityAcceleration can rotate the acceleration back
       (step 3). The same matrix is needed for drag (step 5).
    3) Geocentric latitude, longitude and radius from r_ecef = (x, y, z):
           r = |r_ecef|,  lat = asin(z/r),  lon = atan2(y, x),
           colat = pi/2 - lat.
       BUG in the current code: astropy's EarthLocation.lat is GEODETIC
       latitude (WGS-84 ellipsoid), not geocentric. The geopotential expansion
       needs GEOCENTRIC (spherical) co-latitude. The two differ by up to
       ~0.19 deg at mid-latitudes.
    4) For drag (step 5), NRLMSISE-00 needs GEODETIC latitude and altitude
       above the WGS-84 ellipsoid (a = 6378137 m, f = 1/298.257223563). Add a
       small ECEF -> geodetic function: Bowring's method, or the simple
       iterative ECEF -> lat/lon algorithm in Vallado, Chapter 3. Both use
       only sqrt, atan2,
       sin and cos.
    5) Check: an ECI -> ECEF -> ECI round trip must give back the input to
       ~1e-9 m. For a point fixed on the Earth, the ECI position must rotate
       once every sidereal day (86164.0905 s).

    TODO(step 6): precession, nutation and polar motion.
    -----------------------------------------------------
    The rotation from step 2 makes the propagation frame effectively CIRS
    (the Celestial Intermediate Reference System, similar to true-of-date),
    NOT GCRS/J2000. The Earth's pole (the z-axis of the geopotential) is
    tilted from the J2000 z-axis by precession (~20 arcsec/yr in declination,
    so ~0.15 deg by the 2020s) plus nutation (~9 arcsec in obliquity and
    ~17 arcsec in longitude). Errors this
    small are fine for experimenting. They matter when comparing with
    external ephemerides given in J2000/GCRS, or when adding Sun and Moon
    gravity (whose positions are usually given in J2000). The full chain is
           r_ITRS = W(t) @ R(t) @ Q(t) @ r_GCRS,
    where Q is precession and nutation, R is Earth rotation and W is polar
    motion. Options, from simplest to most accurate:
       a) IAU-76 precession (three angles zeta, z, theta as cubic polynomials
          in Julian centuries of TT) + IAU-1980 nutation (106-term series;
          or truncate to the largest ~10 terms at the 0.1 arcsec level)
          + GMST82 + equation of the equinoxes (the "FK5 reduction" in
          Vallado, Chapter 3). All tables port easily to C as static const
          arrays.
       b) IAU 2006 precession + IAU 2000B nutation (77 lunisolar terms),
          CIO-based, using the X, Y, s formulation. IERS Conventions 2010,
          Chapter 5. SOFA's C code (iauPnm06a, iauXys06a) is a good
          reference for the expected numbers.
    Also needed for full accuracy: UT1-UTC and polar motion (xp, yp) from IERS
    Bulletin A/B files (finals2000A.all), and TT = TAI + 32.184 s with a small
    leap-second table. Polar motion is ~0.3 arcsec, about 10 m at the surface,
    and can stay at zero for a long time.
    """
    # Get the state vector and epoch in astropy's formats.
    epochAstro = Time(epoch, scale='utc', format='datetime')
    stateVecAstro = coord.CartesianRepresentation(x=stateVec[0], y=stateVec[1],
                                             z=stateVec[2], unit=u.m)
    
    # Convert from the inertial reference frame (assume GCRS, which is practically
    # the same as J2000) to Earth-fixed ITRS.
    stateVec_GCRS = coord.GCRS(stateVecAstro, obstime=epochAstro)

    stateVec_ITRS = stateVec_GCRS.transform_to(coord.ITRS(obstime=epochAstro))

    loc = coord.EarthLocation.from_geocentric(*stateVec_ITRS.cartesian.xyz, unit=u.m)

    # Compute the gravity acceleration in Earth-fixed frame.
    r = numpy.linalg.norm(stateVec[:3])
    colat = math.pi/2.0 - loc.lat.to_value(u.rad)
    lon = loc.lon.to_value(u.rad)
    
    return colat, lon, r

def calculateDragAcceleration(stateVec, epoch, satMass):
    """ Calculate the acceleration due to atmospheric drag acting on the
    satellite at a given state (3 positions and 3 velocities) and epoch.
    Use NRLMSISE2000 atmospheric model with globally defined solar activity
    proxies:
        F10_7A - 81-day average F10.7.
        F10_7 - daily F10.7 for the previous day.
        MagneticIndex - daily magnetic index AP.
        NRLMSISEaph - nrlmsise_00_header.ap_array with magnetic values.#
    
    Arguments
    ----------
    numpy.ndarray of shape (1,6) with three Cartesian positions and three
        velocities in an inertial reference frame in metres and metres per
            second, respectively.
    epoch - datetime corresponding to the UTC epoch at which the rate of change
        is to be computed.
    
    Returns
    ----------
    numpy.ndarray of shape (1,3) with three Cartesian components of the
        acceleration in m/s2 given in an inertial reference frame.

    TODO(step 5): fix the drag model. It has four bugs, then missing inputs.
    -------------------------------------------------------------------------
    BUG 1 - altitude: alt=norm(r)/1000 is the geocentric RADIUS (~6878 km), not
        the altitude (~500 km). NRLMSISE-00 then returns almost no density.
        Use the geodetic altitude above WGS-84 from the ECEF -> geodetic
        function (step 2, note 4). The quick fix is the altitude above a
        spherical Earth, norm(r) - EarthRadius.
    BUG 2 - units: output d[5] is in g/cm^3 when flags.switches[0] == 0.
        Since 1 g/cm^3 = 1000 kg/m^3, the conversion is *1000, not /1000.
        Alternatively, set NRLMSISEflags.switches[0] = 1 for SI output
        (kg/m^3), and then don't convert at all.
    BUG 3 - flags: nrlmsise_flags() initialises ALL switches to 0, which turns
        OFF every variation in the model (F10.7, time-independent and
        annual/semiannual variations, diurnal, geomagnetic activity ...).
        The standard setting is switches[0] = 0 (or 1 for SI, see above) and
        switches[1..23] = 1; see nrlmsise_00_test.py. Set it once where
        NRLMSISEflags is created. switches[9] = -1 makes the model use the
        3-hourly ap array (NRLMSISEaph) instead of the daily ap. Leave it at
        1 while NRLMSISEaph is all zeros.
    BUG 4 - force direction: numpy.power(v, 2) squares each COMPONENT, so the
        sign is lost and the "drag" always points along -x, -y and -z,
        whatever the direction of motion. The drag acceleration is
            a_drag = -0.5 * rho * (Cd*A/m) * |v_rel| * v_rel,
        with the velocity relative to the co-rotating atmosphere:
            v_rel = v - omega_E x r,  omega_E = [0, 0, 7.292115e-5] rad/s.
        (In the CIRS-like frame from step 2 the Earth's rotation axis is the
        frame z-axis, so this is exact at that level. Wind models are
        ignored.)
    Missing inputs (fill them from epoch and the ECEF state):
        - doy (day of year) and sec (UT seconds of day) from the epoch,
          e.g. epoch.timetuple().tm_yday and the time of day in seconds.
        - g_lat and g_long: GEODETIC latitude and longitude in DEGREES
          (step 2, note 4). The model expects longitude in degrees, either
          -180..180 or 0..360.
        - lst: lstCalc() computes lst = sec/3600 + g_long/15 hours. That's
          correct only once sec and g_long are filled in; with zeros it gives
          0. Note the "local apparent solar time" caveat in
          nrlmsise_00_header.py.
        - F10.7, F10.7A and ap are constants for now. Later, read them from
          the CelesTrak space-weather file (SW-All.csv).
    Use gtd7d() instead of gtd7() for drag. gtd7d's d[5] includes anomalous
        oxygen, which matters above ~500 km (see the nrlmsise_output
        docstring).
    Checks: rho at 400 km should be ~1e-12 to ~1e-11 kg/m^3, depending on
        solar activity. For a 500 km circular orbit with Cd*A/m = 0.011 m^2/kg
        (the default 2.2*5/1000), the semi-major axis should decay by roughly
        tens to hundreds of metres per day, depending on F10.7.
        da/dt = -rho * (Cd*A/m) * sqrt(GM*a) is a good first-order check for
        a circular orbit.
    Also, satMass is a global; for C portability, pass Cd, A and m (or the
    ballistic coefficient) in explicitly, together with the space weather.
    """
    #    " Prepare the atmospheric density model inputs. "
#    #TODO - calculate the altitude, latitude, longitude in drag calculation
    altitude_km = numpy.linalg.norm(stateVec[:3])/1000.0 #TODO this isn't altitude in km, but radius in km. Is this OK?

    NRLMSISEinput = nrlmsise_00_header.nrlmsise_input(year=0, doy=0, sec=0.0, #TODO should account for the actual epoch in drag calculation...
                                        alt=altitude_km, g_lat=0.0, g_long=0.0, #TODO should account for the geodetic latitude and longitude in the drag calculation...
                                        lst=0.0, f107A=F10_7A, f107=F10_7, #TODO should account for the local solar time in the drag calculation...
                                        ap=MagneticIndex, ap_a=NRLMSISEaph)
    nrlmsise_00_header.lstCalc( NRLMSISEinput ) # Calculate the local solar time.
    
    " Use the calculated atmospheric density to compute the drag force. "
    NRLMSISEoutpt = nrlmsise_00_header.nrlmsise_output(); nrlmsise_00.gtd7(NRLMSISEinput, NRLMSISEflags, NRLMSISEoutpt);
    atmosphericDensity = NRLMSISEoutpt.d[5]/1000.0 # Change from gm/cm3 to kg/m3
    dragForce = -0.5*atmosphericDensity*dragArea*Cd* numpy.power(stateVec[3:],2) # Drag foce in Newtons.
    return dragForce/satMass

def calculateGravityAcceleration(stateVec, epoch, useGeoid):
    """ Calculate the acceleration due to gravtiy acting on the satellite at
    a given state (3 positions and 3 velocities). Ignore satellite's mass,
    i.e. use a restricted two-body problem.
    
    Arguments
    ----------
    numpy.ndarray of shape (1,6) with three Cartesian positions and three
        velocities in an inertial reference frame in metres and metres per
            second, respectively.
    epoch - datetime corresponding to the UTC epoch at which the rate of change
        is to be computed.
    useGeoid - bool, whether to compute the gravity by using EGM geopotential
        expansion (True) or a restricted two-body problem (False).
    
    Returns
    ----------
    numpy.ndarray of shape (1,3) with three Cartesian components of the
        acceleration in m/s2 given in an inertial reference frame.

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
        a_eci = R3(theta).T @ a_ecef (step 2).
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
        a) MAX_DEGREE = 0 must reproduce the two-body acceleration exactly.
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
    if useGeoid:
        " Compute geocentric co-latitude, longitude & radius. "
        colatitude,longitude,r = calculateGeocentricLatLon(stateVec, epoch)

        " Find the gravitational potential at the desired point. "
        # See Eq. 1 in Cunningham (1996) for the general form of the geopotential expansion.
        gravitationalPotential = 0.0 # Potential of the gravitational field at the stateVec location.
        for degree in range(0, MAX_DEGREE+1): # Go through all the desired orders and compute the geoid corrections to the sphere.
            temp = 0. # Contribution to the potential from the current degree and all corresponding orders.
            legendreCoeffs = scipy.special.legendre(degree) # Legendre polynomial coefficients corresponding to the current degree.
            for order in range(degree+1): # Go through all the orders corresponding to the currently evaluated degree.
                if (abs(colatitude-math.pi/2. <= 1E-16)) or (abs(colatitude-3*math.pi/2. <= 1E-16)): # We're at the equator, cos(colatitude) will be zero and things will break.
                    temp += legendreCoeffs[order] *         1.0          * (Ccoeffs[degree][order]*math.cos( order*longitude ) + Scoeffs[degree][order]*math.sin( order*longitude ))
                else:
                    temp += legendreCoeffs[order] * math.cos(colatitude) * (Ccoeffs[degree][order]*math.cos( order*longitude ) + Scoeffs[degree][order]*math.sin( order*longitude ))

            gravitationalPotential += math.pow(EarthRadius/r, degree) * temp # Add the contribution from the current degree.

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
    
def computeRateOfChangeOfState(stateVector, epoch):
    """ Compute the rate of change of the state vector.
    
    Arguments
    ----------
    stateVector - numpy.ndarray of shape (1,6) with three Cartesian positions
        and three velocities given in an inertial frame of reference.
    epoch - detetime corresponding to the UTC epoch at which the rate of change
        is to be computed.
        
    Returns
    ----------
    numpy.ndarray of shape (1,6) with the rates of change of position and velocity
        in the same inertial frame as the one in which stateVector was given.
    """
    gravityAcceleration = calculateGravityAcceleration(stateVector, epoch, USE_GEOID) # A vector of the gravity force from EGM96 model.

    if USE_DRAG:
        dragAcceleration = calculateDragAcceleration(stateVector, epoch, satelliteMass) #  A vector of the drag computed with NRLMSISE-00.
    else:
        dragAcceleration = [0.,0.,0.]
    
    stateDerivatives = numpy.zeros(6);
    stateDerivatives[:3] = stateVector[3:]; # Velocity is the rate of change of position.
    stateDerivatives[3:] = dragAcceleration+gravityAcceleration # Compute the acceleration i.e. the rate of change of velocity.
    return stateDerivatives

def calculateCircularPeriod(stateVec):
    """ Calculate the orbital period of a circular, Keplerian orbit passing through
    the state vector (3 positions and velocities).
    
    Arguments
    ----------
    numpy.ndarray of shape (1,3) with three Cartesian positions and velocities,
        in mtres and m/s, respectively.
    
    Returns
    ----------
    Orbital period of a circular orbit corresponding to the supplied state vector
        in seconds.
    """
    return 2*math.pi*numpy.sqrt(math.pow(numpy.linalg.norm(stateVec[:3]),3)/GM)

#%% FORCE MODEL SETTINGS.
" Gravity model settings. "

EarthRadius = 6378136.3 # Earth's equatorial radius from EGM96, m.
MAX_DEGREE = 2 # Maximum degree of the geopotential harmocic expansion to use. 0 equates to two-body problem.
USE_GEOID = True # Whether to account for Earth's geoid (True) or assume two-body problem (False).
USE_DRAG = False # Whether to account for drag acceleration (True), or ignore it (False).
Ccoeffs, Scoeffs = readEGM96Coefficients() # Get the gravitational potential exampnsion coefficients.

" Atmospheric density model settings. "
# TODO(step 5): all 24 switches default to 0 here, which disables every
#   variation in NRLMSISE-00. Set switches[1:24] = 1 (as nrlmsise_00_test.py
#   does) and decide on switches[0] (0: g/cm^3 output, 1: SI kg/m^3). See the
#   notes in calculateDragAcceleration.
NRLMSISEflags = nrlmsise_00_header.nrlmsise_flags()
NRLMSISEaph = nrlmsise_00_header.ap_array() #TODO NRLMSISE header should contain the following:
# * Array containing the following magnetic values:
# *   0 : daily AP
# *   1 : 3 hr AP index for current time
# *   2 : 3 hr AP index for 3 hrs before current time
# *   3 : 3 hr AP index for 6 hrs before current time
# *   4 : 3 hr AP index for 9 hrs before current time
# *   5 : Average of eight 3 hr AP indicies from 12 to 33 hrs
# *           prior to current time
# *   6 : Average of eight 3 hr AP indicies from 36 to 57 hrs
# *           prior to current time
F10_7A = 70 # 81-day average F10.7.
F10_7 = 180 # Daily F10.7 for the previous day.
MagneticIndex = 40 # Daily magnetic index.

#%% PROPAGATE THE ORBIT NUMERICALLY.
" Initial properties of the satellite. "
satelliteMass = 1000. # kg
Cd = 2.2 # Drag coefficient, dimensionless.
dragArea = 5.0 # Area exposed to atmospheric drag, m2.

" Initial state of the satellite. "
# TODO(step 4): this initial state is a POLAR orbit: position along +X and
#   velocity along +Z give i = 90 deg and RAAN = 0. J2 nodal regression is
#       dRAAN/dt = -1.5 * n * J2 * (R/p)^2 * cos(i),
#   which is ZERO at i = 90 deg, so "the object never drifts in RAAN" (old
#   TODO below the propagation loops) is physically correct for this case.
#   (With the current radial-only "geopotential", the orbit can't leave the
#   X-Z plane anyway.) For validating step 3, start from an inclined orbit
#   using utilities.coe2rv, e.g. a sun-synchronous orbit:
#       sma = EarthRadius + 700e3, ecc = 0.001, incl = 98.19 deg,
#   which should give dRAAN/dt ~ +0.9856 deg/day (360 deg per year).
#   Note: coe2rv's docstring says km and km/s, but the units follow sma
#   (GM is in m^3/s^2), so it returns m and m/s when sma is in m.
state_0 = numpy.array([EarthRadius+500.0e3,0.,0.,0.,0.,0.]) # Initial state vector with Cartesian positions and velocities in m and m/s.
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
#         gravitationalPotential += math.pow(EarthRadius/geocentricRadius, degree) * temp # Add the contribution from the current degree.
#
# gravitationalPotential *= GM/geocentricRadius # Final correction.
# gravityAcceleration = gravitationalPotential/geocentricRadius * (-1.*state_0[:3]/numpy.linalg.norm(state_0[:3])) # First divide by the radius to get the acceleration value, then get the direction (towards centre of the Earth).

" Propagation time settings. "
INTEGRATION_TIME_STEP_S = 10.0 # Time step at which the trajectory will be propagated.
NO_ORBITS = 50 # For how many orbits to propagate.

# Epochs from epoch_0 to epoch_0 + NO_ORBITS*initialOrbitalPeriod (inclusive)
# every INTEGRATION_TIME_STEP_S. This replaces pandas.date_range.
# TODO(step 2): store the times as float seconds since epoch_0, i.e.
#   i*INTEGRATION_TIME_STEP_S for i in range(numberOfSteps+1), and pass
#   those to RungeKutta4.
#   Keep this datetime list only for plotting, if at all.
numberOfSteps = int(NO_ORBITS*initialOrbitalPeriod // INTEGRATION_TIME_STEP_S)
epochsOfInterest = [epoch_0 + timedelta(seconds=i*INTEGRATION_TIME_STEP_S)
                    for i in range(numberOfSteps+1)]

propagatedStates = numpy.zeros( (len(epochsOfInterest),6) ) # State vectors at the  epochs of interest.
propagatedStates2Body = numpy.zeros( (len(epochsOfInterest),6) ) # W/o geoid, i.e. two-body acceleration for comparison.

" Actual numerical propagation main loop. "
propagatedStates[0,:] = state_0 # Apply the initial condition.
for i in range(1, len(epochsOfInterest)): # Propagate the state to all the desired epochs statring from state_0.
    propagatedStates[i,:] = RungeKutta4(propagatedStates[i-1], epochsOfInterest[i-1],
                                        INTEGRATION_TIME_STEP_S, computeRateOfChangeOfState)
    #TODO check if altitude isn't too low during propagation.

# Propagate with two-body for comparison.
# TODO(step 4): switching the force model by changing a global is fragile: re-
#   running only the first loop in a cell-based session silently uses two-body.
#   Pass the force-model settings (useGeoid, useDrag, maxDegree, ...) into
#   computeRateOfChangeOfState explicitly, e.g. with a small dict or a
#   functools.partial. Explicit arguments also map onto a C struct.
USE_GEOID = False
propagatedStates2Body[0,:] = state_0 # Apply the initial condition.
for i in range(1, len(epochsOfInterest)): # Propagate the state to all the desired epochs statring from state_0.
    propagatedStates2Body[i,:] = RungeKutta4(propagatedStates2Body[i-1], epochsOfInterest[i-1],
                                        INTEGRATION_TIME_STEP_S, computeRateOfChangeOfState)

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
#   - Note: utilities.inertialToVNC normalises normalUnit_inertial twice and
#     never normalises coNormalUnit_inertial (line 38). This is harmless
#     because the cross product of two orthogonal unit vectors is a unit
#     vector, but it was probably meant to be coNormal.
altitudes = numpy.linalg.norm(propagatedStates[:,:3], axis=1) - EarthRadius # Altitudes above spherical Earth...
specificEnergies = [ numpy.linalg.norm(x[3:])*numpy.linalg.norm(x[3:]) -
                    GM*satelliteMass/numpy.linalg.norm(x[:3]) for x in propagatedStates] # ...and corresponding specific orbital energies.

altitudes2Body = numpy.linalg.norm(propagatedStates2Body[:,:3], axis=1) - EarthRadius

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
figRange = 1.5*EarthRadius
ax.set_xlim([-figRange, figRange])
ax.set_ylim([-figRange, figRange])
ax.set_zlim([-figRange, figRange])
ax.set_aspect('equal') # Supported for 3D axes since Matplotlib 3.6.

" Plot a sphere that represents the Earth and the coordinate frame. "
N_POINTS = 20 # Number of lattitudes and longitudes used to plot the geoid.
latitudes = numpy.linspace(0, math.pi, N_POINTS) # Geocentric latitudes and longitudes where the geoid will be visualised.
longitudes = numpy.linspace(0, 2*math.pi, N_POINTS)
Xs = EarthRadius * numpy.outer(numpy.cos(latitudes), numpy.sin(longitudes))
Ys = EarthRadius * numpy.outer(numpy.sin(latitudes), numpy.sin(longitudes))
Zs = EarthRadius * numpy.outer(numpy.ones(latitudes.size), numpy.cos(longitudes))
earthSurface = ax.plot_surface(Xs, Ys, Zs, rstride=1, cstride=1, linewidth=0,
                               antialiased=False, shade=False, alpha=0.5)

xArrow = Arrow3D([0, 1.5*EarthRadius],[0, 0],[0, 0], mutation_scale=20, lw=1, arrowstyle='-|>', color='r')
yArrow = Arrow3D([0, 0],[0, 1.5*EarthRadius],[0, 0], mutation_scale=20, lw=1, arrowstyle='-|>', color='g')
zArrow = Arrow3D([0, 0],[0, 0],[0, 1.5*EarthRadius], mutation_scale=20, lw=1, arrowstyle='-|>', color='b')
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
