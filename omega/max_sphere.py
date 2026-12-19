"""MAX: Maxwell fields of a charged sphere in prescribed rotation and vibration.

Run python -m omega.max_sphere for the report tracked as
max_sphere_results.json and described in MAX_SPHERE.md.

Model. A rigid spherical shell of radius R carries uniform surface charge
sigma. It rotates about z at constant angular velocity and vibrates rigidly
along z with velocity v(t) = Re[V exp(-i Omega t)]. The sources are
prescribed; the fields follow from Maxwell's equations alone. The vibration is
treated to first order in its amplitude a = V/Omega and both motions to first
order in v/c, which holds while a/R = V/(c k R) and V/c are small. Where the
amplitude is not small but the motion is slow, kR << 1, the same surface flux
follows from a different argument: slow motion carries the static field with
it at any amplitude, so B = v x E/c^2.

Two boundary conditions are solved, because they differ once the sphere is
not small against the wavelength.

  bound      The charge is fixed to a thin hollow shell, as on an insulator.
             The current is prescribed: sigma V delta(r - R) z.
  conductor  The charge is free to rearrange on a perfect conductor. Currents
             are induced until the field tangential to the moving surface
             vanishes, and no vibration field enters the body. The static
             field of the rotation does, but with no electric field beside it
             there is no flux inside at this order.

Solution. In both cases the vibration field has the vector potential
A = f(r) z, with B_phi = -f' sin(theta) and, away from the shell,
E = (i c/k) curl B, k = Omega/c. Outside, f = C exp(ikr)/r with

    C = mu0 sigma V R^2 j0(kR)                          bound,
    C = mu0 sigma V R^2 exp(-ikR)/(1 - ikR - (kR)^2)    conductor.

Inside, the bound shell holds the standing wave f = mu0 sigma V R exp(ikR)
j0(kr) and the conductor holds nothing. Both exteriors reduce to the field of
a point dipole when kR is small. Rotation adds a uniform interior field
(2/3) mu0 sigma R omega and an exterior dipole; the charge adds a Coulomb
field.

Every closed form here is checked against something that does not share its
derivation: Biot-Savart and retarded (Jefimenko) quadrature over the surface
currents, Faraday's law by finite differences, flux integrals at several
radii, the Sommerfeld-Page delay formula for the self-force, the Maxwell
stress on the conductor, the instantaneous Poynting theorem in source-free
shells, and the instantaneous energy balance of a ball that contains the
moving body, with the mechanical power as its source.

The prescribed motion is rigid at every frequency. A solid moves that way only
below its first elastic resonance, where Omega R is of the order of the speed
of sound, so the report also states what holds inside that limit. No device is
modelled and no new interaction is inferred.
"""
import cmath
from functools import lru_cache
import json
from math import acos, cos, isfinite, log10, pi, sin, sqrt

from omega.priority_bounds import (ALPHA, C, CLAIMED_PAIS_FLUX, EPS0, M_ELECTRON, SPEED_CEILING,
                                   SURFACE_FIELD_CEILING, schwinger_field)

MU0 = 1/(EPS0*C**2)
M_PROTON = 1.67262192369e-27   # kg, CODATA 2018
FREQUENCY_CEILING = 1e15   # Hz. An order above the stiffest chemical bond, the H-H stretch near 1.3e14 Hz.
CHECK_KR = 1.3             # Fixed frequency for the verification section of the report.
MODELS = ('bound', 'conductor')


def _positive(*values):
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not isfinite(v) or v <= 0:
            raise ValueError("finite positive inputs required")


def _finite(*values):
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not isfinite(v):
            raise ValueError("finite inputs required")


def j0(x):
    """Spherical Bessel function sin(x)/x."""
    return 1-x*x/6+x**4/120 if abs(x) < 1e-3 else sin(x)/x


def j1_over(x):
    """j1(x)/x, finite at the origin.

    Below one the closed form subtracts two nearly equal numbers and loses up
    to four digits, so the power series is summed instead.
    """
    if abs(x) >= 1:
        return (sin(x)/x-cos(x))/(x*x)
    total, term, k = 0.0, 1/3, 0
    while abs(term) > 1e-18:
        total += term
        k += 1
        term *= -x*x/(2*k*(2*k+3))
    return total


def j1(x):
    """Spherical Bessel function sin(x)/x^2 - cos(x)/x."""
    return x*j1_over(x)


@lru_cache(maxsize=None)
def gauss_legendre(n):
    """Nodes and weights on [-1, 1] by Newton iteration on the Legendre polynomial."""
    if type(n) is not int or n < 1:
        raise ValueError("positive node count required")
    nodes, weights = [], []
    for i in range(1, n+1):
        x = cos(pi*(i-0.25)/(n+0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for j in range(2, n+1):
                p0, p1 = p1, ((2*j-1)*x*p1-(j-1)*p0)/j
            slope = n*(x*p1-p0)/(x*x-1)
            step = p1/slope
            x -= step
            if abs(step) < 1e-15:
                break
        nodes.append(x)
        weights.append(2/((1-x*x)*slope*slope))
    return tuple(nodes), tuple(weights)


def _integrate(function, low, high, n):
    nodes, weights = gauss_legendre(n)
    half, mid = (high-low)/2, (high+low)/2
    return half*sum(w*function(mid+half*x) for x, w in zip(nodes, weights))


def _derivative(function, x, h):
    """Seven-point central difference, error h^6 f^(7)/140."""
    return (function(x+3*h)-9*function(x+2*h)+45*function(x+h)
            - 45*function(x-h)+9*function(x-2*h)-function(x-3*h))/(60*h)


def _maximize(function, low, high):
    """Golden-section maximum of a unimodal function; returns (value, argument)."""
    ratio = (sqrt(5)-1)/2
    a, b = high-ratio*(high-low), low+ratio*(high-low)
    fa, fb = function(a), function(b)
    while high-low > 1e-9:
        if fa > fb:
            high, b, fb = b, a, fa
            a = high-ratio*(high-low)
            fa = function(a)
        else:
            low, a, fa = a, b, fb
            b = low+ratio*(high-low)
            fb = function(b)
    x = (low+high)/2
    return function(x), x


# ---------------------------------------------------------------- rotation

def rotation_field(radius, sigma, spin, r, theta):
    """(B_r, B_theta) of the rotating shell: uniform inside, dipole outside."""
    _positive(radius, r)
    _finite(sigma, spin, theta)
    if r < radius:
        inside = 2*MU0*sigma*radius*spin/3
        return inside*cos(theta), -inside*sin(theta)
    scale = MU0*sigma*spin*radius**4/(3*r**3)
    return 2*scale*cos(theta), scale*sin(theta)


def rotation_field_quadrature(radius, sigma, spin, r, theta, n=96):
    """The same field by Biot-Savart quadrature over the surface current."""
    _positive(radius, r)
    _finite(sigma, spin, theta)
    if abs(r-radius) < 0.05*radius:
        raise ValueError("field point too close to the shell for this quadrature")
    px, pz = r*sin(theta), r*cos(theta)
    nodes, weights = gauss_legendre(n)
    azimuth = [2*pi*j/(2*n) for j in range(2*n)]
    bx = bz = 0.0
    for u, w in zip(nodes, weights):
        s = sqrt(1-u*u)
        for a in azimuth:
            dx, dy, dz = px-radius*s*cos(a), -radius*s*sin(a), pz-radius*u
            d3 = (dx*dx+dy*dy+dz*dz)**1.5
            # K is along (-sin a, cos a, 0) with magnitude sigma spin R s.
            bx += w*s*cos(a)*dz/d3
            bz += w*s*(-sin(a)*dy-cos(a)*dx)/d3
    scale = MU0/(4*pi)*sigma*spin*radius**3*(2*pi/(2*n))
    bx, bz = scale*bx, scale*bz
    return bx*sin(theta)+bz*cos(theta), bx*cos(theta)-bz*sin(theta)


# --------------------------------------------------------------- vibration

def _side(radius, r, side):
    if side not in (None, 'in', 'out'):
        raise ValueError("side must be 'in' or 'out'")
    if r == radius and side is None:
        raise ValueError("on the shell the side must be stated")
    return side or ('out' if r > radius else 'in')


def _amplitudes(radius, sigma, speed, wavenumber, model):
    """Exterior and interior amplitudes of f for the stated boundary condition."""
    _positive(radius, wavenumber)
    _finite(sigma, speed)
    x, base = wavenumber*radius, MU0*sigma*speed
    if model == 'bound':
        return base*radius**2*j0(x), base*radius*cmath.exp(1j*x)
    if model == 'conductor':
        return base*radius**2*cmath.exp(-1j*x)/(1-1j*x-x*x), 0j
    raise ValueError("model must be 'bound' or 'conductor'")


def vibration_potential(radius, sigma, speed, wavenumber, r, side=None, model='bound'):
    """f, f', f'' of the vector potential A = f(r) z for velocity amplitude V."""
    _positive(r)
    outer, inner = _amplitudes(radius, sigma, speed, wavenumber, model)
    k = wavenumber
    if _side(radius, r, side) == 'out':
        amplitude = outer*cmath.exp(1j*k*r)
        return (amplitude/r, amplitude*(1j*k*r-1)/r**2,
                amplitude*(2-2j*k*r-k*k*r*r)/r**3)
    y = k*r
    return (inner*j0(y), -inner*k*j1(y), -inner*k*k*(j0(y)-2*j1_over(y)))


def vibration_potential_quadrature(radius, sigma, speed, wavenumber, r, n=256):
    """f by direct quadrature of the retarded potential over the shell.

    With the field point on the polar axis the azimuthal integral is trivial:
    f = mu0 sigma V R^2 * integral over mu of exp(ik d)/(2 d), where
    d^2 = r^2 + R^2 - 2 r R mu. No multipole expansion is used.
    """
    _positive(radius, wavenumber, r)
    _finite(sigma, speed)
    if abs(r-radius) < 0.05*radius:
        raise ValueError("field point too close to the shell for this quadrature")

    def kernel(mu):
        d = sqrt(r*r+radius*radius-2*r*radius*mu)
        return cmath.exp(1j*wavenumber*d)/(2*d)
    return MU0*sigma*speed*radius**2*_integrate(kernel, -1.0, 1.0, n)


def vibration_fields(radius, sigma, speed, wavenumber, r, theta, side=None, model='bound'):
    """Complex amplitudes (E_r, E_theta, B_phi); physical field is Re[amp exp(-i phase)]."""
    _finite(theta)
    k = wavenumber
    _, df, d2f = vibration_potential(radius, sigma, speed, k, r, side, model)
    if _side(radius, r, side) == 'in':
        inner, y = _amplitudes(radius, sigma, speed, k, model)[1], k*r
        radial = 2*inner*k*k*j1_over(y)                     # -2 f'/r, finite at r = 0
        polar = inner*k*k*(j1_over(y)-j0(y))                # f'' + f'/r
    else:
        radial, polar = -2*df/r, d2f+df/r
    factor = 1j*C/k
    return factor*radial*cos(theta), factor*polar*sin(theta), -df*sin(theta)


def surface_current(radius, sigma, speed, wavenumber, model='bound'):
    """(radial, tangential) coefficients of the first-order surface current.

    The current is radial cos(theta) r + tangential sin(theta) theta. Rigid
    motion of the charge alone is sigma V z, that is (sigma V, -sigma V). On a
    conductor the tangential part is whatever the field jump requires, since
    no field enters the body: K_theta = f'(R+) sin(theta)/mu0.
    """
    if model == 'bound':
        _amplitudes(radius, sigma, speed, wavenumber, model)
        return sigma*speed, -sigma*speed
    return sigma*speed, vibration_potential(radius, sigma, speed, wavenumber, radius, 'out', model)[1]/MU0


def magnetic_field_quadrature(radius, wavenumber, r, theta, radial, tangential, n=64):
    """B_phi by direct quadrature of the retarded Biot-Savart law over the shell.

    B = mu0/(4 pi) integral of J x d (1/d^2 - ik/d) exp(ikd)/d over the
    surface, d the vector from source to field point. No potential and no
    multipole expansion enters, so this checks the closed forms and, for the
    conductor, that its own surface current leaves no field inside.
    """
    _positive(radius, wavenumber, r)
    _finite(theta)
    if abs(r-radius) < 0.05*radius:
        raise ValueError("field point too close to the shell for this quadrature")
    px, pz, k = r*sin(theta), r*cos(theta), wavenumber
    nodes, weights = gauss_legendre(n)
    total = 0j
    for u, w in zip(nodes, weights):
        s = sqrt(1-u*u)
        for j in range(2*n):
            a = pi*j/n
            ca, sa = cos(a), sin(a)
            dx, dy, dz = px-radius*s*ca, -radius*s*sa, pz-radius*u
            d = sqrt(dx*dx+dy*dy+dz*dz)
            # J = radial u r_hat + tangential s theta_hat, with
            # r_hat = (s ca, s sa, u) and theta_hat = (u ca, u sa, -s).
            jx = (radial+tangential)*u*s*ca
            jz = radial*u*u-tangential*s*s
            total += w*(jz*dx-jx*dz)*(1/(d*d)-1j*k/d)*cmath.exp(1j*k*d)/d
    return MU0/(4*pi)*radius**2*(pi/n)*total


def faraday_residual(radius, sigma, speed, wavenumber, r, theta, model='bound'):
    """Relative residual of curl E = i Omega B by finite differences.

    E was built from Ampere's law, so Faraday's law is an independent check.
    """
    k = wavenumber
    if abs(r-radius) < 0.01*radius or r < 0.01*radius:
        raise ValueError("stencil would straddle the shell or the origin")

    def fields(rr, tt):
        return vibration_fields(radius, sigma, speed, k, rr, tt, None, model)
    # Near a small sphere the field is almost curl-free, so the curl is a small
    # difference of large terms and any stencil error is amplified by about
    # 1/(kR kr). A sixth-order stencil keeps truncation below roundoff; the
    # radial step also resolves the wavelength when kr is large.
    radial = _derivative(lambda rr: rr*fields(rr, theta)[1], r, min(2e-3*r, 2e-2/k))
    polar = _derivative(lambda tt: fields(r, tt)[0], theta, 2e-3)
    target = 1j*k*C*fields(r, theta)[2]
    return abs((radial-polar)/r-target)/abs(target)


def larmor_power(radius, sigma, speed, wavenumber):
    """Cycle-averaged Larmor power of a point charge with the same charge and motion."""
    _positive(radius, wavenumber)
    _finite(sigma, speed)
    charge = 4*pi*radius**2*sigma
    return charge**2*wavenumber**2*speed**2/(12*pi*EPS0*C)


def radiated_power(radius, sigma, speed, wavenumber, model='bound'):
    """Cycle-averaged radiated power.

    Bound charge: the Larmor power times j0(kR)^2. It vanishes whenever kR is
    a multiple of pi, where the shell does not radiate at all.
    Conductor: the Larmor power divided by 1 - (kR)^2 + (kR)^4. At a fixed
    speed it peaks at kR = 1 and then falls as 1/(kR)^2, because the charge
    rearranges instead of following the motion.
    """
    x = wavenumber*radius
    factor = j0(x)**2 if model == 'bound' else 1/(1-x*x+x**4)
    if model not in MODELS:
        raise ValueError("model must be 'bound' or 'conductor'")
    return larmor_power(radius, sigma, speed, wavenumber)*factor


def sheet_ratio(x, model='bound'):
    """Intensity leaving the equator over that of a free sheet with the same current.

    A free-standing sheet carrying surface current K radiates mu0 c K^2/8 to
    each side, averaged over a cycle. Neither sphere approaches it.
    Bound charge: 4 sin^2(kR). The wave sent inward crosses the interior and
    interferes with the wave sent outward: four times the sheet at an interior
    antinode, twice on average, nothing when kR is a multiple of pi.
    Conductor: 4 (kR)^2/(1 + (kR)^2), which tends to four. All of its field
    is on one side, so its surface field is mu0 K where the sheet has mu0 K/2.
    At large kR the current falls as 1/kR and the radiated power as 1/(kR)^2.
    """
    _positive(x)
    _, e_theta, b_phi = vibration_fields(1.0, 1.0, 1.0, x, 1.0, pi/2, 'out', model)
    current = abs(surface_current(1.0, 1.0, 1.0, x, model)[1])
    return (e_theta*b_phi.conjugate()).real/(2*MU0)/(MU0*C*current**2/8)


def flux_through_sphere(radius, sigma, speed, wavenumber, r, n=8, model='bound'):
    """Cycle-averaged outward power through the sphere of radius r, by quadrature."""
    def integrand(u):
        _, e_theta, b_phi = vibration_fields(radius, sigma, speed, wavenumber, r, acos(u), None, model)
        return (e_theta*b_phi.conjugate()).real/(2*MU0)
    return 2*pi*r*r*_integrate(integrand, -1.0, 1.0, n)


def self_force(radius, sigma, speed, wavenumber, model='bound'):
    """Self-force amplitude on the sphere, in closed form.

    Bound charge: the Sommerfeld-Page result
    F(t) = Q^2/(12 pi eps0 c R^2) [v(t - 2R/c) - v(t)], exact for a rigid
    uniformly charged shell at first order; for v = Re[V exp(-i Omega t)] the
    delay is the factor exp(2ikR).
    Conductor: F = i Q^2 V x/(6 pi eps0 c R^2 (1 - ix - x^2)) with x = kR.
    Both reduce to -m dv/dt plus the Abraham-Lorentz term at low frequency,
    with the same electromagnetic mass.
    """
    _positive(radius, wavenumber)
    _finite(sigma, speed)
    charge, x = 4*pi*radius**2*sigma, wavenumber*radius
    scale = charge**2*speed/(12*pi*EPS0*C*radius**2)
    if model == 'bound':
        return scale*(cmath.exp(2j*x)-1)
    if model == 'conductor':
        return scale*2j*x/(1-1j*x-x*x)
    raise ValueError("model must be 'bound' or 'conductor'")


def self_force_from_fields(radius, sigma, speed, wavenumber, n=8, model='bound'):
    """The same force obtained from the fields at the surface.

    Bound charge: charge times the mean of the fields on the two sides of the
    shell. Averaged over the sphere, the static dipole part cancels.
    Conductor: the Maxwell stress eps0 E0 dE_n on the displaced surface, where
    dE_n is the first-order normal field less the change of the Coulomb field
    seen by a surface that has moved by a = iV/Omega.
    """
    k = wavenumber
    shift = 2*sigma*(1j*speed/(k*C))/(EPS0*radius)

    def integrand(u):
        theta = acos(u)
        if model == 'conductor':
            e_r = vibration_fields(radius, sigma, speed, k, radius, theta, 'out', model)[0]
            return (e_r-shift*cos(theta))*cos(theta)
        total = 0
        for side in ('in', 'out'):
            e_r, e_theta, _ = vibration_fields(radius, sigma, speed, k, radius, theta, side, model)
            total += (e_r*cos(theta)-e_theta*sin(theta))/2
        return total
    return 4*pi*radius**2*sigma*_integrate(integrand, -1.0, 1.0, n)/2


def electromagnetic_mass(radius, sigma):
    """(4/3) U/c^2 with U = Q^2/(8 pi eps0 R): the low-frequency self-inertia."""
    _positive(radius)
    _finite(sigma)
    charge = 4*pi*radius**2*sigma
    return charge**2/(6*pi*EPS0*C**2*radius)


# ------------------------------------------------------------ total fields

def total_fields(radius, sigma, spin, speed, wavenumber, r, theta, phase, side=None, model='bound'):
    """Real fields (E_r, E_theta, B_r, B_theta, B_phi) and their time derivatives."""
    _finite(spin, phase)
    which = _side(radius, r, side)
    e_r, e_theta, b_phi = vibration_fields(radius, sigma, speed, wavenumber, r, theta, side, model)
    turn, rate = cmath.exp(-1j*phase), wavenumber*C
    if which == 'in':
        coulomb, inside = 0.0, 2*MU0*sigma*radius*spin/3
        b_r, b_theta = inside*cos(theta), -inside*sin(theta)
    else:
        coulomb, scale = sigma*radius**2/(EPS0*r*r), MU0*sigma*spin*radius**4/(3*r**3)
        b_r, b_theta = 2*scale*cos(theta), scale*sin(theta)
    fields = (coulomb+(e_r*turn).real, (e_theta*turn).real, b_r, b_theta, (b_phi*turn).real)
    rates = ((-1j*rate*e_r*turn).real, (-1j*rate*e_theta*turn).real, 0.0, 0.0,
             (-1j*rate*b_phi*turn).real)
    return fields, rates


def poynting(fields):
    """(S_r, S_theta, S_phi) from (E_r, E_theta, B_r, B_theta, B_phi); E_phi is zero."""
    e_r, e_theta, b_r, b_theta, b_phi = fields
    return e_theta*b_phi/MU0, -e_r*b_phi/MU0, (e_r*b_theta-e_theta*b_r)/MU0


def poynting_balance(radius, sigma, spin, speed, wavenumber, inner, outer, phase, n=24, model='bound'):
    """Terms of the instantaneous Poynting theorem in the shell inner < r < outer.

    storage is dU/dt of the field energy in the shell, flux_out and flux_in the
    outward power through its two faces; in a source-free region
    storage + flux_out - flux_in vanishes. Every static and first-order field
    is included. Both radii must lie on the same side of the charged shell:
    the linearized field is singular on the shell itself, so the balance is
    not evaluated across it.

    The Coulomb field exceeds the first-order field by a factor of order
    c kR/V. Its cross terms vanish on integration over angle, but only to
    roundoff, so the residual cannot fall below about 1e-16 times that factor.
    """
    _positive(inner, outer)
    if not inner < outer or not (outer < radius or inner > radius):
        raise ValueError("shell must be source-free and non-empty")

    def at(r, u):
        return total_fields(radius, sigma, spin, speed, wavenumber, r, acos(u), phase, None, model)

    def flux(r):
        return 2*pi*r*r*_integrate(lambda u: poynting(at(r, u)[0])[0], -1.0, 1.0, 8)

    def storage_rate(r):
        def integrand(u):
            (e_r, e_t, _, _, b_p), (de_r, de_t, _, _, db_p) = at(r, u)
            return EPS0*(e_r*de_r+e_t*de_t)+b_p*db_p/MU0
        return 2*pi*r*r*_integrate(integrand, -1.0, 1.0, 8)
    storage, out, into = _integrate(storage_rate, inner, outer, n), flux(outer), flux(inner)
    return dict(storage=storage, flux_out=out, flux_in=into,
                residual=(storage+out-into)/max(abs(storage), abs(out), abs(into)))


def poynting_residual(radius, sigma, spin, speed, wavenumber, inner, outer, phase, n=24, model='bound'):
    """Relative residual of the instantaneous Poynting theorem; see poynting_balance."""
    return poynting_balance(radius, sigma, spin, speed, wavenumber, inner, outer, phase, n, model)['residual']


# --------------------------------------- energy balance with the source inside

def carried_dipole(radius, sigma, speed, wavenumber, r, theta):
    """First-order change (E_r, E_theta) of the Coulomb field outside a rigidly displaced shell.

    Complex amplitudes for displacement amplitude i V/Omega. This is the part
    of the first-order field that is singular on the surface; removing it
    leaves a field that is regular there.
    """
    _positive(radius, wavenumber, r)
    _finite(sigma, speed, theta)
    moment = 1j*speed/(wavenumber*C)*sigma*radius**2/(EPS0*r**3)
    return 2*moment*cos(theta), moment*sin(theta)


def energy_balance_with_source(radius, sigma, speed, wavenumber, outer, phase, n=48, model='bound'):
    """Terms of the instantaneous energy balance in the ball r < outer, body included.

    The linearized field is singular on the moving surface, so the balance
    cannot be integrated across it term by term. Instead the exact field is
    split as E = E_C + E', with E_C the Coulomb field of the charge where it
    is now. E' carries no net flux through any sphere, so to second order the
    energy in the ball is

        the energy of E_C, which changes because the ball is no longer centred
        on the charge:                       rate  -Q^2 xi v/(6 pi eps0 b^3)
        the cross term of E_C and E', which reduces to a surface integral:
                                             -(Q xi/3) E'_r(b, pole)
        the energy of E' and of B, both regular everywhere.

    Their rates plus the flux through r = b equal the power fed by whatever
    moves the body, -F v, with F the self-force. The second-order fields are
    not needed: they enter only through their flux through a sphere, which is
    fixed by the enclosed charge. Rotation adds nothing at this order.
    """
    _positive(radius, wavenumber, outer)
    _finite(sigma, speed, phase)
    if model not in MODELS:
        raise ValueError("model must be 'bound' or 'conductor'")
    if not outer > radius:
        raise ValueError("the ball must contain the body")
    rate = wavenumber*C
    charge = 4*pi*radius**2*sigma
    turn = cmath.exp(-1j*phase)

    def now(amplitude):
        return (amplitude*turn).real, (-1j*rate*amplitude*turn).real
    shift, velocity = now(1j*speed/rate)

    def regular(r, theta, side):
        e_r, e_theta, b_phi = vibration_fields(radius, sigma, speed, wavenumber, r, theta, side, model)
        if side == 'out':
            d_r, d_theta = carried_dipole(radius, sigma, speed, wavenumber, r, theta)
            e_r, e_theta = e_r-d_r, e_theta-d_theta
        return now(e_r), now(e_theta), now(b_phi)
    coulomb = -charge**2*shift*velocity/(6*pi*EPS0*outer**3)
    (pole, pole_rate), _, _ = regular(outer, 0.0, 'out')
    cross = -(charge/3)*(velocity*pole+shift*pole_rate)

    def layer(r, side):
        def integrand(u):
            (e_r, de_r), (e_t, de_t), (b_p, db_p) = regular(r, acos(u), side)
            return EPS0*(e_r*de_r+e_t*de_t)+b_p*db_p/MU0
        return 2*pi*r*r*_integrate(integrand, -1.0, 1.0, 8)
    storage = _integrate(lambda r: layer(r, 'out'), radius, outer, n)
    if model == 'bound':
        storage += _integrate(lambda r: layer(r, 'in'), 0.0, radius, n)

    def outflow(u):
        _, e_theta, b_phi = vibration_fields(radius, sigma, speed, wavenumber, outer, acos(u), 'out', model)
        return now(e_theta)[0]*now(b_phi)[0]/MU0
    flux = 2*pi*outer**2*_integrate(outflow, -1.0, 1.0, 8)
    mechanical = -now(self_force(radius, sigma, speed, wavenumber, model))[0]*velocity
    scale = max(abs(coulomb), abs(cross), abs(storage), abs(flux), abs(mechanical))
    return dict(coulomb=coulomb, cross=cross, storage=storage, flux=flux, mechanical=mechanical,
                residual=(coulomb+cross+storage+flux-mechanical)/scale)


# --------------------------------------------------- slow motion, any amplitude

def acceleration_field(radius, sigma, acceleration, r, theta):
    """(E_r, E_theta) that the acceleration of a rigid charged shell adds to its Coulomb field.

    Order 1/c^2, in coordinates centred on the shell where it is now:
    E = -a phi/c^2 + grad(a . grad chi)/(8 pi eps0 c^2), with phi the Coulomb
    potential and chi the integral of the charge times distance. The result
    depends on the acceleration alone. The position of the shell, and so the
    amplitude of its motion, does not enter. Inside it is uniform,
    -(2/3) a Q/(4 pi eps0 c^2 R), which is the self-force per unit charge.
    """
    _positive(radius, r)
    _finite(sigma, acceleration, theta)
    scale = acceleration*sigma*radius**2/(EPS0*C**2)       # a Q/(4 pi eps0 c^2)
    if r < radius:
        inside = -2*scale/(3*radius)
        return inside*cos(theta), -inside*sin(theta)
    return (scale*cos(theta)*(-1/r+radius**2/(3*r**3)),
            scale*sin(theta)*(1/(2*r)+radius**2/(6*r**3)))


def induced_charge_from_acceleration(radius, sigma, acceleration):
    """Coefficient of cos(theta) in the charge that acceleration induces on a conducting sphere.

    The acceleration field has a component along the surface. Charge moves
    until a dipole field cancels it, which is electrostatics. The result is
    -2 sigma a R/c^2, at any amplitude of the motion.
    """
    probe = 1.0
    e_r, e_theta = acceleration_field(radius, sigma, acceleration, radius, probe)
    moment = -e_theta*radius**3/sin(probe)                 # dipole potential moment cos(theta)/r^2
    return EPS0*(e_r/cos(probe)+2*moment/radius**3)


def induced_charge(radius, sigma, speed, wavenumber):
    """The same coefficient from the full conductor solution, as a complex amplitude.

    The charge on the conductor beyond that of a rigidly displaced uniform
    shell: eps0 times the normal field at the surface, less the carried dipole.
    Closed form 2 i sigma (V/c) kR/(1 - i kR - (kR)^2).
    """
    e_r = vibration_fields(radius, sigma, speed, wavenumber, radius, 0.0, 'out', 'conductor')[0]
    return EPS0*(e_r-carried_dipole(radius, sigma, speed, wavenumber, radius, 0.0)[0])


# ------------------------------------------------------------- peak fluxes

def surface_gain(x, model='bound'):
    """Exterior tangential field at the surface in units of mu0 sigma V, x = kR.

    Bound charge: |j0(x)| sqrt(1 + x^2), which peaks at 1.216 near x = 1.29
    and oscillates as |sin x| at high frequency.
    Conductor: sqrt((1 + x^2)/(1 - x^2 + x^4)), which peaks at 1.468 near
    x = 0.86 and falls as 1/x.
    Both tend to one in the static limit and neither is bounded by one.
    """
    _positive(x)
    if model == 'bound':
        return abs(j0(x))*sqrt(1+x*x)
    if model == 'conductor':
        return sqrt((1+x*x)/(1-x*x+x**4))
    raise ValueError("model must be 'bound' or 'conductor'")


def _gain_slope(x, model):
    """Logarithmic derivative of surface_gain, zero at its stationary points."""
    if model == 'bound':
        return cos(x)/sin(x)-1/x+x/(1+x*x)
    return x/(1+x*x)-(2*x**3-x)/(1-x*x+x**4)


def _bisect(function, low, high):
    """Root of a function that changes sign once on [low, high]."""
    positive = function(low) > 0
    if positive == (function(high) > 0):
        raise ValueError("no sign change to bracket")
    while True:
        mid = (low+high)/2
        if mid in (low, high):
            return mid
        if (function(mid) > 0) == positive:
            low = mid
        else:
            high = mid


def surface_gain_maximum(model='bound'):
    """Largest exterior surface gain over all kR, and where it occurs.

    A scan of 0 < kR < 40 brackets the largest value and the stationarity
    condition then fixes its position to machine precision; a search on the
    gain itself would fix it only to eight digits, the maximum being flat.
    Beyond the scan neither gain can exceed sqrt(1 + 1/(kR)^2) < 1.0004.
    """
    coarse = max(range(1, 4000), key=lambda i: surface_gain(i/100, model))/100
    where = _bisect(lambda x: _gain_slope(x, model), coarse-0.02, coarse+0.02)
    return surface_gain(where, model), where


def surface_flux_coefficient(spin_speed, speed, x, model='bound'):
    """Leading-order peak |S| just outside the surface in units of sigma^2/eps0.

    The Coulomb field sigma/eps0 crosses the tangential fields of the two
    motions, which are perpendicular to each other at the equator: a third of
    the equatorial spin speed, and the surface gain times the vibration speed.
    """
    _finite(spin_speed, speed)
    return sqrt((spin_speed/3)**2+(surface_gain(x, model)*speed)**2)


def peak_surface_flux(radius, sigma, spin, speed, wavenumber, n=48, model='bound'):
    """Largest |S| just outside the shell over polar angle and phase, by search."""
    def magnitude(theta, phase):
        s = poynting(total_fields(radius, sigma, spin, speed, wavenumber, radius,
                                  theta, phase, 'out', model)[0])
        return sqrt(s[0]**2+s[1]**2+s[2]**2)
    _, theta, phase = max((magnitude(pi*i/n, 2*pi*j/n), pi*i/n, 2*pi*j/n)
                          for i in range(1, n) for j in range(n))
    for _ in range(3):
        _, phase = _maximize(lambda p: magnitude(theta, p), phase-2*pi/n, phase+2*pi/n)
        _, theta = _maximize(lambda t: magnitude(t, phase), max(theta-pi/n, 1e-6),
                             min(theta+pi/n, pi-1e-6))
    return magnitude(theta, phase)


def field_needed(flux, coefficient, speed=SPEED_CEILING):
    """Surface field at which coefficient * eps0 E^2 v reaches the stated flux, V/m."""
    _positive(flux, coefficient, speed)
    return sqrt(flux/(coefficient*EPS0*speed))


def _interior_profile(y):
    return abs(j1(y))*abs(j0(y)-j1_over(y))/2


def interior_flux_coefficient(x):
    """Largest interior |S| in units of (kR)^2 sigma^2 V^2/(eps0 c).

    Inside the shell the first-order field is a standing wave whose Poynting
    vector averages to zero over a cycle, so this is a peak of reactive flux.
    The profile rises to a single largest lobe near kr = 1.25 and decays as
    1/(kr)^2 beyond it, so a shell too small to contain the lobe peaks at its
    own surface. Rotation is omitted: its interior cross term is smaller by a
    factor of order kR.
    """
    _positive(x)
    peak, where = _maximize(_interior_profile, 0.5, 2.0)
    return _interior_profile(x) if x < where else peak


INTERIOR_ENERGY_COEFFICIENT = 2/9   # c times the peak energy density, at the centre, same units.


def focus_flux(radius, frequency, field=SURFACE_FIELD_CEILING, speed=SPEED_CEILING):
    """Largest interior |S| for the stated radius, frequency and ceilings, W/m^2."""
    _positive(radius, frequency, field, speed)
    x = 2*pi*frequency*radius/C
    return interior_flux_coefficient(x)*x*x*EPS0*field**2*speed**2/C


# ------------------------------------------------------------ rigid motion

def sound_speed_bound():
    """Upper bound alpha c sqrt(m_e/2 m_p) on the speed of sound in condensed matter, m/s.

    Trachenko, Monserrat, Pickard and Brazhkin (2020): about 36 km/s, about
    twice the speed in diamond. The bound leaves out the pressure term, so it
    is a bound at ordinary pressures.
    """
    return ALPHA*C*sqrt(M_ELECTRON/(2*M_PROTON))


def rigid_wavenumber_ceiling():
    """Largest kR at which a solid can still follow the vibration rigidly.

    Rigid motion needs the drive below the first elastic resonance of the
    body, where Omega R is of the order of its speed of sound. Taking
    Omega R equal to the bound on any speed of sound is generous to the claim:
    in this range every correction to the static-limit flux grows with kR.
    """
    return sound_speed_bound()/C


def convected_field_deviation(x, r_over_radius, model='bound'):
    """Relative departure of the exterior B from v x E/c^2.

    Charge carried rigidly and slowly takes its static field with it, and the
    magnetic field is then v x E/c^2 whatever the shape of the body and
    whatever the amplitude of the motion. The departure is of order (kr)^2.
    """
    _positive(x, r_over_radius)
    if r_over_radius < 1:
        raise ValueError("exterior points only")
    r = float(r_over_radius)
    exact = vibration_fields(1.0, 1.0, 1.0, x, r, pi/2, 'out', model)[2]
    convected = MU0/(r*r)                     # V E sin(theta)/c^2 for unit sigma, V and R
    return abs(exact-convected)/convected


def _model_report(model, radius, sigma, spin, speed):
    """Verification and surface results for one boundary condition."""
    k, slow, phases = CHECK_KR/radius, 1e-3/radius, (0.0, 0.7, 1.9, 3.3)
    points = [(0.5*radius, 0.4), (0.8*radius, 1.2), (1.5*radius, 0.7), (3.0*radius, 2.1)]
    filled = points if model == 'bound' else [pt for pt in points if pt[0] > radius]
    radial, tangential = surface_current(radius, sigma, speed, k, model)
    power = radiated_power(radius, sigma, speed, k, model)
    force = self_force(radius, sigma, speed, k, model)
    gain, argmax = surface_gain_maximum(model)
    coefficient = surface_flux_coefficient(1.0, 1.0, argmax, model)
    peak = coefficient*EPS0*SURFACE_FIELD_CEILING**2*SPEED_CEILING
    out = dict(
        # Field from direct quadrature of the surface current against the
        # closed form, in units of mu0 sigma V. For the conductor the interior
        # points test that its own current leaves no field inside.
        jefimenko_field_error=max(
            abs(magnetic_field_quadrature(radius, k, r, t, radial, tangential)
                - vibration_fields(radius, sigma, speed, k, r, t, None, model)[2])/(MU0*sigma*speed)
            for r, t in points),
        faraday_relative_residual=max(faraday_residual(radius, sigma, speed, k, r, t, model)
                                      for r, t in filled),
        flux_radius_relative_error=max(
            abs(flux_through_sphere(radius, sigma, speed, k, r, 8, model)/power-1)
            for r in (1.5*radius, 5*radius, 50*radius)),
        larmor_limit_ratio=radiated_power(radius, sigma, speed, slow, model)
        / larmor_power(radius, sigma, speed, slow),
        self_force_relative_error=abs(self_force_from_fields(radius, sigma, speed, k, 8, model)-force)/abs(force),
        power_balance_relative_error=abs(-0.5*(force*speed).real/power-1),
        electromagnetic_mass_ratio=self_force(radius, sigma, speed, slow, model).imag
        / (slow*C*speed*electromagnetic_mass(radius, sigma)),
        poynting_residual_outside=max(abs(poynting_residual(
            radius, sigma, spin, speed, k, 1.2*radius, 2.5*radius, ph, 24, model)) for ph in phases),
        # The same balance in a ball that contains the moving body, with the
        # mechanical power as its source.
        source_balance_residual=max(abs(energy_balance_with_source(
            radius, sigma, speed, k, outer, ph, 48, model)['residual'])
            for outer in (1.2*radius, 2.5*radius) for ph in phases),
        surface_gain_maximum=gain,
        surface_gain_argmax_kR=argmax,
        combined_surface_coefficient=coefficient,
        searched_surface_coefficient=peak_surface_flux(radius, sigma, spin, speed, argmax/radius, 48, model)
        / (sigma**2/EPS0*SPEED_CEILING),
        surface_peak_flux_W_m2=peak,
        claim_over_surface_peak=CLAIMED_PAIS_FLUX/peak,
        orders_below_claim_at_surface=log10(CLAIMED_PAIS_FLUX/peak),
        ten_orders_met_at_surface=bool(CLAIMED_PAIS_FLUX/peak > 1e10),
        # The same gap without a field ceiling: the surface field the claim
        # would need at the speed ceiling, against the field at which the
        # vacuum itself breaks down.
        field_needed_for_claim_V_m=field_needed(CLAIMED_PAIS_FLUX, coefficient),
        field_needed_over_schwinger=field_needed(CLAIMED_PAIS_FLUX, coefficient)/schwinger_field(),
        # The expansion parameter a/R = V/(c kR) where the gain is largest.
        amplitude_over_radius_at_maximum=SPEED_CEILING/(C*argmax))
    if model == 'bound':
        out['poynting_residual_inside'] = max(abs(poynting_residual(
            radius, sigma, spin, speed, k, 0.2*radius, 0.9*radius, ph)) for ph in phases)
    return out


def _rigid_report(bound):
    """What holds while the body can follow the vibration as a solid.

    At the speed ceiling the amplitude here is not small against the radius,
    so the first-order expansion is not what supports these figures. Slow
    motion carries the static field with it at any amplitude, and the
    first-order formulas reduce to exactly that field in this limit.
    """
    x, scale = rigid_wavenumber_ceiling(), EPS0*SURFACE_FIELD_CEILING**2*SPEED_CEILING
    coefficient = max(surface_flux_coefficient(1.0, 1.0, x, model) for model in MODELS)
    limit = sound_speed_bound()/(2*pi)
    return dict(
        sound_speed_bound_m_s=sound_speed_bound(),
        kR_ceiling=x,
        frequency_radius_ceiling_Hz_m=limit,
        amplitude_over_radius=SPEED_CEILING/sound_speed_bound(),
        convected_field_deviation=max(convected_field_deviation(x, r, model)
                                      for model in MODELS for r in (1.0, 3.0)),
        surface_gain_deviation=max(surface_gain(x, model) for model in MODELS)-1,
        combined_surface_coefficient=coefficient,
        surface_peak_flux_W_m2=coefficient*scale,
        interior_flux_W_m2=interior_flux_coefficient(x)*x*x*scale*SPEED_CEILING/C,
        orders_below_claim=log10(CLAIMED_PAIS_FLUX/(coefficient*scale)),
        ten_orders_met=bool(CLAIMED_PAIS_FLUX/(coefficient*scale) > 1e10),
        ten_orders_threshold_over_rigid_limit=bound['ten_orders_frequency_radius_Hz_m']/limit)


def report():
    radius, sigma, speed = 0.1, EPS0*SURFACE_FIELD_CEILING, SPEED_CEILING
    spin, k = SPEED_CEILING/radius, CHECK_KR/radius
    points = [(0.5*radius, 0.4), (0.8*radius, 1.2), (1.5*radius, 0.7), (3.0*radius, 2.1)]
    bound = _model_report('bound', radius, sigma, spin, speed)
    conductor = _model_report('conductor', radius, sigma, spin, speed)

    def potential_error(x, r):
        exact = vibration_potential(radius, sigma, speed, x/radius, r)[0]
        return abs(exact-vibration_potential_quadrature(radius, sigma, speed, x/radius, r))/abs(exact)

    limit = interior_flux_coefficient(3.0)
    unit = EPS0*SURFACE_FIELD_CEILING**2*SPEED_CEILING**2/C
    focus = []
    for r in (0.1, 1.0, 10.0):
        for f in (1e9, 1e12, FREQUENCY_CEILING):
            inside = focus_flux(r, f)
            anywhere = max(inside, bound['surface_peak_flux_W_m2'])
            focus.append(dict(radius_m=r, frequency_Hz=f, kR=2*pi*f*r/C, interior_flux_W_m2=inside,
                              peak_anywhere_W_m2=anywhere,
                              orders_below_claim=log10(CLAIMED_PAIS_FLUX/anywhere)))
    worst = min(row['orders_below_claim'] for row in focus)
    bound.update(
        potential_quadrature_relative_error=max(
            potential_error(x, r) for x in (0.1, CHECK_KR, 7.5) for r, _ in points),
        nonradiating_residual_at_kR_pi=radiated_power(radius, sigma, speed, pi/radius)
        / larmor_power(radius, sigma, speed, pi/radius),
        sheet_ratio_at_antinode=sheet_ratio(pi/2),
        sheet_ratio_cavity_average=sum(sheet_ratio(40+i*pi/400) for i in range(400))/400,
        interior_flux_coefficient=limit,
        interior_energy_coefficient=INTERIOR_ENERGY_COEFFICIENT,
        focus=focus,
        smallest_orders_below_claim=worst,
        ten_orders_frequency_radius_Hz_m=sqrt(CLAIMED_PAIS_FLUX*1e-10/(limit*unit))*C/(2*pi),
        ten_orders_met_everywhere=bool(worst > 10))
    # No vibration field enters a conductor, and its exterior flux is largest at the surface.
    conductor.update(
        # Charge induced by acceleration: the full solution at kR = 0.05 over
        # its slow limit -2 sigma a R/c^2. They differ at order (kR)^2. A
        # smaller kR would lose the difference of two nearly equal fields.
        induced_charge_over_slow_limit=abs(induced_charge(radius, sigma, speed, 0.05/radius))
        / abs(induced_charge_from_acceleration(radius, sigma, 0.05/radius*C*speed)),
        sheet_ratio_at_kR_40=sheet_ratio(40.0, 'conductor'),
        interior_field_over_surface_field=max(
            abs(vibration_fields(radius, sigma, speed, k, r, t, None, 'conductor')[2])
            for r, t in points if r < radius)/(MU0*sigma*speed),
        smallest_orders_below_claim=conductor['orders_below_claim_at_surface'],
        ten_orders_met_everywhere=conductor['ten_orders_met_at_surface'])
    return dict(
        scope="Rigid uniformly charged sphere, prescribed rotation and axial vibration, first "
              "order in vibration amplitude and in v/c. Two boundary conditions: charge bound to "
              "the shell, and a perfect conductor. No material model and no device.",
        physical_success=False,
        radius_m=radius, surface_field_V_m=SURFACE_FIELD_CEILING, speed_m_s=SPEED_CEILING,
        frequency_ceiling_Hz=FREQUENCY_CEILING, check_kR=CHECK_KR,
        rotation_quadrature_relative_error=max(
            abs(a-b)/max(abs(a), abs(b)) for r, t in points
            for a, b in zip(rotation_field(radius, sigma, spin, r, t),
                            rotation_field_quadrature(radius, sigma, spin, r, t))),
        rotation_surface_coefficient=sqrt(sum(c*c for c in poynting(total_fields(
            radius, sigma, spin, 0.0, k, radius, pi/2, 0.0, 'out')[0])))/(sigma**2/EPS0*SPEED_CEILING),
        bound=bound,
        conductor=conductor,
        rigid=_rigid_report(bound))


if __name__ == '__main__':
    print(json.dumps(report(), allow_nan=False, indent=2))
