#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 29 14:27:17 2021

@author: alek
"""
import numpy, math, matplotlib.pyplot
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d import proj3d

from constants import GM

class Arrow3D(FancyArrowPatch):
    """ A FancyArrowPatch (2D arrow) drawn between two points in 3D axes.

    Since Matplotlib 3.5, the renderer no longer carries the 3D projection
    matrix (the old renderer.M). Instead, 3D axes call do_3d_projection() on
    each artist before drawing, and the projection matrix is axes.M.

    Arguments
    ----------
    xs, ys, zs - 2-element sequences with the start and end coordinates of
        the arrow, in data units.
    *args, **kwargs - passed on to FancyArrowPatch (arrowstyle, color etc.).
    """
    def __init__(self, xs, ys, zs, *args, **kwargs):
        super().__init__((0,0), (0,0), *args, **kwargs)
        self._verts3d = xs, ys, zs

    def do_3d_projection(self, renderer=None):
        """ Project the arrow's 3D end points onto the 2D canvas. Called by
        Matplotlib's 3D axes before drawing.

        Arguments
        ----------
        renderer - unused, kept for compatibility with Matplotlib's call signature.

        Returns
        ----------
        float, the smallest projected depth of the two end points, used by
            Matplotlib to decide the drawing order of 3D artists.
        """
        xs3d, ys3d, zs3d = self._verts3d
        xs, ys, zs = proj3d.proj_transform(xs3d, ys3d, zs3d, self.axes.M)
        self.set_positions((xs[0],ys[0]),(xs[1],ys[1]))
        return numpy.min(zs) # Depth used by Matplotlib to order the artists.

def inertialToVNC(position, velocity):
    """ Matrix from an inertial frame (GCRS, TEME, ECI or similar) to the
    Velocity - Normal - Co-normal (VNC) frame of an orbit. As implemented, the
    rows are the unit vectors:
        V - along the velocity,
        N - along the orbit normal, r x v (the angular momentum direction),
        C - N x V, which points radially INWARD for a circular orbit.

    TODO(step 4): V, N, C as implemented form a LEFT-handed triad, so the matrix
        is a reflection (determinant -1), not a rotation. The usual definition is
        C = V x N (radially outward for a circular orbit), which makes the triad
        right-handed. Check: numpy.linalg.det(M) must be +1. Also, the last
        normalisation line normalises normalUnit_inertial again instead of
        coNormalUnit_inertial (harmless, because the cross product of two
        orthogonal unit vectors is already a unit vector).

    Arguments
    ----------
    position - numpy.ndarray of shape (3,), position in the inertial frame.
    velocity - numpy.ndarray of shape (3,), velocity in the inertial frame.
        Any units, as long as position and velocity are consistent; only the
        directions matter.

    Returns
    ----------
    numpy.ndarray of shape (3,3), the matrix M with rows V, N, C, such that
        v_VNC = M @ v_inertial. It does NOT include the translation between the
        origins: subtract the reference position first to transform positions.
    """
    velocityUnit_inertial = velocity/math.sqrt(velocity.dot(velocity)) # Unit velocity vector expressed in inertial frame.
    normalUnit_inertial = numpy.cross (position, velocityUnit_inertial)
    normalUnit_inertial = normalUnit_inertial/math.sqrt(normalUnit_inertial.dot(normalUnit_inertial)) # Normal unit vector expressed in inertial frame.
    coNormalUnit_inertial = numpy.cross( normalUnit_inertial, velocityUnit_inertial)
    normalUnit_inertial = normalUnit_inertial/math.sqrt(normalUnit_inertial.dot(normalUnit_inertial)); # Co-normal (along radial) unit vector expressed in inertial frame.
    
    xAxisUnitVectorInertial=numpy.array([1.,0.,0.]) # Unit vecotrs of the inertial reference frame.
    yAxisUnitVectorInertial=numpy.array([0.,1.,0.])
    zAxisUnitVectorInertial=numpy.array([0.,0.,1.])

    row0 = numpy.array([velocityUnit_inertial.dot(xAxisUnitVectorInertial), velocityUnit_inertial.dot(yAxisUnitVectorInertial), velocityUnit_inertial.dot(zAxisUnitVectorInertial)])
    row1 = numpy.array([normalUnit_inertial.dot(xAxisUnitVectorInertial), normalUnit_inertial.dot(yAxisUnitVectorInertial), normalUnit_inertial.dot(zAxisUnitVectorInertial)])
    row2 = numpy.array([coNormalUnit_inertial.dot(xAxisUnitVectorInertial), coNormalUnit_inertial.dot(yAxisUnitVectorInertial), coNormalUnit_inertial.dot(zAxisUnitVectorInertial)])
    
    rotationMatrix = numpy.vstack( (row0, row1, row2) ) # Form a full 3x3 transformation matrix.
    return rotationMatrix

def inertialToRTC(position, velocity):
    """ Matrix from an inertial frame (GCRS, TEME, ECI or similar) to the Radial -
    Transverse - Cross-track (RTC) frame of an orbit, also called radial /
    along-track / cross-track (RSW in Vallado, RTN or RIC elsewhere). As
    implemented, the rows are the unit vectors:
        R - along the position vector,
        T - R x C, which points AGAINST the velocity for a circular orbit,
        C - along the orbit normal, r x v.

    TODO(step 4): R, T, C as implemented form a LEFT-handed triad, so the matrix
        is a reflection (determinant -1), not a rotation, and the along-track
        component has the wrong sign. The usual definition is T = C x R (along
        the velocity for a circular orbit), which makes R, T, C right-handed.
        Check: numpy.linalg.det(M) must be +1, and for r = [7e6, 0, 0],
        v = [0, 7.5e3, 0], M must be the identity matrix.

    Arguments
    ----------
    position - numpy.ndarray of shape (3,), position in the inertial frame.
    velocity - numpy.ndarray of shape (3,), velocity in the inertial frame.
        Any units, as long as position and velocity are consistent; only the
        directions matter.

    Returns
    ----------
    numpy.ndarray of shape (3,3), the matrix M with rows R, T, C, such that
        v_RTC = M @ v_inertial. It does NOT include the translation between the
        origins: subtract the reference position first to transform positions.
    """
    radialUnit_inertial = position/math.sqrt(position.dot(position)) # Unit radial vector expressed in inertial frame.
    crossUnit_inertial = numpy.cross(position, velocity)
    crossUnit_inertial = crossUnit_inertial/math.sqrt(crossUnit_inertial.dot(crossUnit_inertial)) # Cross-track unit vector expressed in the inertial reference frame.
    transverseUnit_inertial = numpy.cross(radialUnit_inertial, crossUnit_inertial)
    transverseUnit_inertial = transverseUnit_inertial/math.sqrt(transverseUnit_inertial.dot(transverseUnit_inertial)) # Transverse unit vector expressed in the inertial reference frame.

    xAxisUnitVectorInertial=numpy.array([1.,0.,0.]) # Unit vecotrs of the inertial reference frame.
    yAxisUnitVectorInertial=numpy.array([0.,1.,0.])
    zAxisUnitVectorInertial=numpy.array([0.,0.,1.])

    row0 = numpy.array([radialUnit_inertial.dot(xAxisUnitVectorInertial), radialUnit_inertial.dot(yAxisUnitVectorInertial), radialUnit_inertial.dot(zAxisUnitVectorInertial)])
    row1 = numpy.array([transverseUnit_inertial.dot(xAxisUnitVectorInertial), transverseUnit_inertial.dot(yAxisUnitVectorInertial), transverseUnit_inertial.dot(zAxisUnitVectorInertial)])
    row2 = numpy.array([crossUnit_inertial.dot(xAxisUnitVectorInertial), crossUnit_inertial.dot(yAxisUnitVectorInertial), crossUnit_inertial.dot(zAxisUnitVectorInertial)])
    
    rotationMatrix = numpy.vstack( (row0, row1, row2) ) # Form a full 3x3 transformation matrix.
    del row0, row1, row2
    return rotationMatrix

def getCovarianceEllipsePoints(covarianceMatrix, noPoints=100):
    """ Generate points on the 1-sigma uncertainty ellipse of a 2D covariance
    matrix.

    Arguments
    ----------
    covarianceMatrix - numpy.ndarray of shape (2,2), a symmetric positive
        (semi-)definite covariance matrix, in units squared (e.g. m^2).
    noPoints - int, number of points on the ellipse.

    Returns
    ----------
    3-tuple (x, y, z) of numpy.ndarrays of shape (noPoints,): the ellipse
        coordinates in the units of the square root of covarianceMatrix (e.g. m),
        centred at the origin, and z = 0 everywhere (for plotting in 3D axes).
    """
    angles=numpy.linspace(0., 2*math.pi, noPoints) # Angles around a circle.
    
    # Covariance matrices are symmetric, so use eigh. In NumPy 2.x, the general
    # eig returns complex arrays even when all the eigenvalues are real.
    eigenValuesTEMP, eigenVectors = numpy.linalg.eigh(covarianceMatrix) # Compute eigen-stuff
    eigenValues=numpy.array([ [eigenValuesTEMP[0],0.],[0.,eigenValuesTEMP[1]]])
    xy = numpy.hstack( (numpy.cos(angles.reshape(-1,1)),numpy.sin(angles.reshape(-1,1))) ).dot( numpy.sqrt(eigenValues) ).dot(eigenVectors.T)
    x = xy[:,0]
    y = xy[:,1]
    z = numpy.zeros(len(x))
    return (x,y,z)
    
def plotCovarianceEllipsoid(covarianceMatrix, centreLocation=numpy.array([0.,0.,0.]), axes3d=None, noPoints=100, colour='b'):
    """ Plot a 3D covariance ellipsoid: wireframes of the 1-sigma surface (more
    opaque) and the 3-sigma surface (more transparent), plus the 1-sigma ellipses
    of the three 2D marginal covariances in the x-y, y-z and z-x planes through
    the centre.

    Arguments
    ----------
    covarianceMatrix - numpy.ndarray of shape (3,3), symmetric positive
        (semi-)definite covariance matrix, in units squared (e.g. m^2).
    centreLocation - numpy.ndarray of shape (3,), centre of the ellipsoid in the
        units of the square root of covarianceMatrix (e.g. m). Default: origin.
    axes3d - matplotlib 3D axes to plot in. If None, a new figure with 3D axes
        is created.
    noPoints - int, number of points along each of the two angles that
        parametrise the surface (noPoints^2 points in total). Keep it low to
        save memory, but high enough for a smooth shape.
    colour - matplotlib colour specification used for all the lines.

    Returns
    ----------
    None. Plots in axes3d.
    """
    Cxy=covarianceMatrix[0:2,0:2]
    Cyz=covarianceMatrix[1:3,1:3]
    Czx=numpy.array([[covarianceMatrix[2,2],covarianceMatrix[2,0]],[covarianceMatrix[0,2],covarianceMatrix[0,0]]])
    
    if axes3d is None: # Create a figure if neccesarry and ge the axes.
        fig3dCovarianceEllipsoid=matplotlib.pyplot.figure()
        axes3d=fig3dCovarianceEllipsoid.add_subplot(projection='3d') # gca(projection=...) was removed in Matplotlib 3.6.
        
    U, s, rotation = numpy.linalg.svd(covarianceMatrix)
    radii = numpy.sqrt(s)
    radii3 = 3*numpy.sqrt(s)
    u = numpy.linspace(0.0, 2.0 * numpy.pi, noPoints) # Find the coordinates which are evenly spaced around the whole ellipsoid.
    v = numpy.linspace(0.0, numpy.pi, noPoints)
    x = radii[0] * numpy.outer(numpy.cos(u), numpy.sin(v)) # And compute the locations of the points at those coordinates for 1-sigma.
    y = radii[1] * numpy.outer(numpy.sin(u), numpy.sin(v))
    z = radii[2] * numpy.outer(numpy.ones_like(u), numpy.cos(v))
    x3 = radii3[0] * numpy.outer(numpy.cos(u), numpy.sin(v)) # And 3-sigma.
    y3 = radii3[1] * numpy.outer(numpy.sin(u), numpy.sin(v))
    z3 = radii3[2] * numpy.outer(numpy.ones_like(u), numpy.cos(v))
    for i in range(len(x)): # Also apply a translation and rotation to those points.
        for j in range(len(x)):
            [x[i,j],y[i,j],z[i,j]] = numpy.dot([x[i,j],y[i,j],z[i,j]], rotation) + centreLocation
            [x3[i,j],y3[i,j],z3[i,j]] = numpy.dot([x3[i,j],y3[i,j],z3[i,j]], rotation) + centreLocation
    
    xX,yY,zeros=getCovarianceEllipsePoints(Cxy) # Compute and plot the ellipsoid in the x-y plane.
    axes3d.plot(xX+centreLocation[0],yY+centreLocation[1],zeros+centreLocation[2],colour,label='Cxy')
    
    xY,yZ,zeros=getCovarianceEllipsePoints(Cyz) # Now the y-z plane...
    axes3d.plot(zeros+centreLocation[0],xY+centreLocation[1],yZ+centreLocation[2],colour,label='Cyz')
    
    xZ,yX,zeros=getCovarianceEllipsePoints(Czx) # ...and, finally, the x-z plane.
    axes3d.plot(yX+centreLocation[0],zeros+centreLocation[1],xZ+centreLocation[2],colour,label='Czx')

    axes3d.plot_wireframe(x, y, z,  rstride=4, cstride=4, color=colour, alpha=0.5) # Plot the 1-sigma ellipsoid surface.
    axes3d.plot_wireframe(x3, y3, z3,  rstride=4, cstride=4, color=colour, alpha=0.1) # Also include the 3-sigma one.

def coe2rv(sma,ecc,incl,raan,argp,ta):
    """ Convert classical (Keplerian) orbital elements to a Cartesian position
    and velocity in the same inertial frame (e.g. GCRS), using GM from
    constants.py. Elliptical orbits only (0 <= ecc < 1).

    Arguments
    ----------
    sma - float, semi-major axis in m.
    ecc - float, eccentricity, dimensionless.
    incl - float, inclination in degrees.
    raan - float, right ascension of the ascending node in degrees.
    argp - float, argument of perigee in degrees.
    ta - float, true anomaly in degrees.

    Returns
    ----------
    numpy.ndarray of shape (6,) with three Cartesian positions and three
        velocities in m and m/s, respectively.
    """
    slr = sma*(1.-ecc*ecc) # Semilatus rectum in km
    
    # Check that RAAN and true anomaly are in 0 to 360 deg format.
    if raan < 0: raan = raan+360
    if ta < 0: ta = ta+360
        
    incl = numpy.deg2rad(incl) # Need these in radians.
    raan = numpy.deg2rad(raan)
    argp = numpy.deg2rad(argp)
    ta = numpy.deg2rad(ta)
        
    # Postion and velocity vectors in the perifocal frame.
    posPF = numpy.zeros(3); velPF = numpy.zeros(3);
    posPF = (slr/(1.+ecc*numpy.cos(ta))) * numpy.array([numpy.cos(ta),numpy.sin(ta),0])
    velPF = numpy.sqrt(GM/slr) * numpy.array([-numpy.sin(ta),ecc+numpy.cos(ta),0])
    
    # Rotate perifocal to inertial frame.
    # First rotation about the angular momentum vector (angle: argument of perigee)
    ROT3_w = numpy.array([[ numpy.cos(-argp), numpy.sin(-argp), 0.],
                          [-numpy.sin(-argp), numpy.cos(-argp), 0.],
                          [               0.,                0, 1.]])
    
    # Second rotation about the line of nodes vector (angle: inclination).
    ROT1_i = numpy.array([[1.,                0.,               0.],
                          [0.,  numpy.cos(-incl), numpy.sin(-incl)],
                          [0., -numpy.sin(-incl), numpy.cos(-incl)]])
    
    # Thirds rotation about Z ECI frame axis (angle: right ascension)
    ROT3_raan = numpy.array([[ numpy.cos(-raan), numpy.sin(-raan), 0.],
                             [-numpy.sin(-raan), numpy.cos(-raan), 0.],
                             [               0.,                0, 1.]])
               
    # Combined rotation matrix
    pf2ijk = ROT3_raan.dot(ROT1_i).dot(ROT3_w);

    return numpy.hstack( (pf2ijk.dot(posPF), pf2ijk.dot(velPF)) )