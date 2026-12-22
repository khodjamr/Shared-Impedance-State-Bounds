"""Internally fed two-dimensional telemetry aperture; numerical model and search helpers.
Proofs use validated.py, criteria.py and bernstein.py, not these double-precision helpers.
Lengths are in wavelengths."""
from itertools import product
import numpy as np
from scipy.special import hankel1, j0

R = 0.20
LIMITS = (-2., 2.)
SECTOR_HALF = 30.

def coords(n, a, b, feed):
    phi=2*np.pi*np.arange(n)/n
    return np.vstack(([feed,0.], np.column_stack((a*np.cos(phi),b*np.sin(phi)))))

def matrices(n,a,b,feed):
    pts=coords(n,a,b,feed); k=2*np.pi
    d=k*np.linalg.norm(pts[:,None,:]-pts[None,:,:],axis=2)
    G=j0(d); np.fill_diagonal(d,1.); Z=hankel1(0,d); np.fill_diagonal(Z,1.)
    return pts,G,Z

def state_vector(Z,x):
    n=len(x); M=Z[1:,1:]+np.diag(R+1j*np.asarray(x))
    return np.r_[1.+0j,np.linalg.solve(M,-Z[1:,0])]

def steering(pts,theta):
    t=np.deg2rad(np.atleast_1d(theta)); return np.exp(-2j*np.pi*(np.c_[np.cos(t),np.sin(t)]@pts.T))

def sector(pts,theta):
    # Gauss-Legendre for numerical exploration; the rigorous verifier uses Simpson bounds.
    t,w=np.polynomial.legendre.leggauss(36); C=steering(pts,theta+SECTOR_HALF*t)
    return (C.conj().T*(w*SECTOR_HALF/360.))@C

def dotg(x,G,y): return np.vdot(x,G@y)

def flux(u,G,B):
    pr=dotg(u,G,u).real
    pin=pr+R*np.vdot(u[1:],u[1:]).real
    return dotg(u,B,u).real/pin, pr/pin

def shape(u,v,G):
    # Distance of target u to span(v), using a residual instead of 1 - cos^2.
    e=u-v*(dotg(v,G,u)/dotg(v,G,v))
    return np.sqrt(max(0,dotg(e,G,e).real/dotg(u,G,u).real))

def binary_vectors(Z,lo,hi):
    n=len(Z)-1
    masks=((np.arange(1<<n)[:,None] >> np.arange(n))&1)
    x=lo+(hi-lo)*masks; B=np.broadcast_to(Z[1:,1:],(len(masks),n,n)).copy()
    B[:,np.arange(n),np.arange(n)]+=R+1j*x
    J=np.linalg.solve(B,np.broadcast_to(-Z[1:,0],(len(masks),n))[...,None])[...,0]
    return masks,np.column_stack((np.ones(len(masks)),J))
