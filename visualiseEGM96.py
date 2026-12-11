# -*- coding: utf-8 -*-
"""
Created on Sat Feb 28 19:31:24 2015

Plot the gravity potential of the EGM96 gravity field model at a spherical surface.
Ignore tides for simplicity.

EGM96 coefficients available at:
ftp://cddis.gsfc.nasa.gov/pub/egm96/general_info/readme.egm96

Reference for the mathematics:
http://www.ngs.noaa.gov/PUBS_LIB/EGM96_GEOID_PAPER/egm96_geoid_paper.html
    
@author: Alek
"""

import math
import numpy
import matplotlib.pyplot, matplotlib.cm

# TODO(step 3): this script has the same geopotential bugs as
#   NumericalPropagator.calculateGravityAcceleration (wrong use of
#   scipy.special.legendre, normalisation, an unnecessary "equator" special
#   case; here its brackets are right, unlike in the propagator).
#   See the notes there. Once there's a correct potential function, put it
#   (and readEGM96Coefficients) in utilities.py and import it both here and
#   in the propagator. Importing NumericalPropagator would run the whole
#   propagation. Then remove scipy. Two more issues here:
#   - "latitudes" spans 0..2*pi and "longitudes" spans 0..pi, so the names
#     are swapped. Also, latitude is used as if it were co-latitude
#     (cos(lats) in the sum), while the sphere below is drawn with the first
#     array as azimuth. Use colat in [0, pi] and lon in [0, 2*pi), and build
#     X, Y, Z = r*sin(colat)*cos(lon), r*sin(colat)*sin(lon), r*cos(colat)
#     from the SAME meshgrid as the potential, so the colours line up with
#     the right locations.
#   - The sign convention changes: here U is multiplied by -GM/r, but in the
#     propagator by +GM/r. Geodesy usually uses U > 0 (a = +grad U);
#     physics, V = -U. Choose one. For a nicer plot, subtract the central
#     GM/r term and show only the perturbation, otherwise it's ~1e-3 of
#     the total and the colours look uniform.
import scipy.special

"""
===============================================================================
    PROBLEM SETUP.
===============================================================================
"""
GM = 3986004.415E8 # Earth's gravity-mass constant from EGM96, m**3/s**2.
a = 6378136.3 # Equatorial scale factor from EGM96, m.
N_POINTS = 50 # Number of lattitudes and longitudes used to plot the geoid.
latitudes = numpy.linspace(0, 2*numpy.pi, N_POINTS) # Geocentric latitudes and longitudes where the geoid will be visualised.
longitudes = numpy.linspace(0, numpy.pi, N_POINTS)
radius = 6378136.3 # Radius at which the equipotential will be computed, m.
MAX_DEGREE = 2 # Maximum degree of the geopotential to visualise.

" Read the coefficients. "
# Each line is: degree, order, C, S, sigma C, sigma S, separated by one or more
# spaces. str.split() with no argument handles any amount of whitespace.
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
Ccoeffs = {0:[1],1:[0,0]}; Scoeffs ={0:[0],1:[0,0]} # Initial coefficients for spherical Earth.
for i in range(len(degrees)): # Initialise emoty lists.
    Ccoeffs[degrees[i]] = []
    Scoeffs[degrees[i]] = []

for i in range(len(degrees)): # Store the coefficients.
    Ccoeffs[degrees[i]].append( CcoeffsTemp[i] )
    Scoeffs[degrees[i]].append( ScoeffsTemp[i] )
    
" Compute the gravitational potential at the desired locations. "
lats,longs = numpy.meshgrid(latitudes, longitudes)
gravitationalPotentials = numpy.zeros( lats.shape ) # Gravitational potentials computed with the given gravity model.

for i in range(lats.shape[0]):
    for j in range(lats.shape[1]):
        for degree in range(0, MAX_DEGREE+1): # Go through all the desired orders and compute the geoid corrections to the sphere.
            temp = 0. # Contribution to the potential from the current degree and all corresponding orders.
            legendreCoeffs = scipy.special.legendre(degree) # Legendre polynomial coefficients corresponding to the current degree.
            for order in range(degree+1): # Go through all the orders corresponding to the currently evaluated degree.
                if (abs(lats[i,j]-math.pi/2.) <= 1E-16) or (abs(lats[i,j]-3*math.pi/2.) <= 1E-16): # We're at the equator, cos(colatitude) will be zero and things will break.
                    temp += legendreCoeffs[order] *          1.0         * (Ccoeffs[degree][order]*numpy.cos( order*longs[i,j] ) + Scoeffs[degree][order]*numpy.sin( order*longs[i,j] ))
                else:
                    temp += legendreCoeffs[order] * numpy.cos(lats[i,j]) * (Ccoeffs[degree][order]*numpy.cos( order*longs[i,j] ) + Scoeffs[degree][order]*numpy.sin( order*longs[i,j] ))
            gravitationalPotentials[i,j] += math.pow(a/radius, degree) * temp # Add the contribution from the current degree.
        
gravitationalPotentials *= -GM/radius # Final correction.

"""
===============================================================================
    PLOT FORMATTING.
===============================================================================
"""
ticksFontSize = 15
labelsFontSize = 30
titleFontSize = 34

matplotlib.rc('xtick', labelsize=ticksFontSize) 
matplotlib.rc('ytick', labelsize=ticksFontSize)

"""
===============================================================================
    FIGURE THAT SHOWS THE SPHERICAL HARMONICS.
===============================================================================
"""
fig = matplotlib.pyplot.figure(figsize=(12,8))
ax = fig.add_subplot(projection='3d') # Axes3D(fig) no longer adds the axes to the figure (Matplotlib >= 3.6).
ax.view_init(elev=45., azim=45.)
figRange = 1.5*radius
ax.set_xlim([-figRange, figRange])
ax.set_ylim([-figRange, figRange])
ax.set_zlim([-figRange, figRange])
ax.set_aspect('equal') # Supported for 3D axes since Matplotlib 3.6.

gravitationalPotentialsPlot = gravitationalPotentials/gravitationalPotentials.max() # Normalise to [0 1]

" Plot a sphere. "
Xs = radius * numpy.outer(numpy.cos(latitudes), numpy.sin(longitudes))
Ys = radius * numpy.outer(numpy.sin(latitudes), numpy.sin(longitudes))
Zs = radius * numpy.outer(numpy.ones(latitudes.size), numpy.cos(longitudes))
equipotential = ax.plot_surface(Xs, Ys, Zs, facecolors=matplotlib.cm.jet(gravitationalPotentialsPlot), rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False)

matplotlib.pyplot.show() # Blocks until the window is closed when run as a script.
