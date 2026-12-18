"""Exact Schwarzschild test-particle controls; not a self-gravity solver."""
from math import isfinite, sqrt

C=299792458.
EARTH_MU=3.986004418e14
EARTH_R=6371000.


def static(mu,r):
    if not all(isfinite(a) and a>0 for a in (mu,r)): raise ValueError('positive finite parameters required')
    u=mu/C**2/r
    if not 0<u<.5: raise ValueError('outside supported exterior')
    lapse=sqrt(1-2*u); g=mu/r**2; tide=g/r
    return {'lapse':lapse,'proper_hover_acceleration':g/lapse,
            'relativistic_excess':g*(2*u)/(lapse*(1+lapse)),
            'radial_tidal_s2':2*tide,'transverse_tidal_s2':-tide}


def circular(mu,r):
    s=static(mu,r); u=mu/C**2/r
    if u>=1/3: raise ValueError('no timelike circular geodesic')
    omega=sqrt(mu/r**3); clock=sqrt(1-3*u)
    return {'angular_rate_rad_s':omega,'proper_time_per_coordinate_time':clock,
            'energy_per_rest_energy':s['lapse']**2/clock,
            'angular_momentum_per_mass':sqrt(mu*r)/clock,
            'radial_stable':u<1/6,'radial_epicycle_squared':omega**2*(1-6*u)}
