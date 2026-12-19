"""MAX: a charged conducting body of revolution in prescribed spin and vibration.

Run python -m omega.max_cone for the report tracked as max_cone_results.json
and described in MAX_CONE.md. max_sphere.py solves the sphere in closed form;
this module solves bodies that have no closed form, a cone above all, and
recovers the sphere and the spheroid as checks.

Model. A perfect conductor with an axis of symmetry carries charge Q. It spins
about the axis and vibrates along it with velocity Re[V exp(-i Omega t)], to
first order in the vibration amplitude and in v/c. Three linear problems
follow, all axisymmetric:

  rest       The charge spreads until the surface is an equipotential. This
             fixes the surface field, which is largest at the tip.
  spin       The charge is carried round as a surface current. Its magnetic
             field needs the interior as well as the exterior.
  vibration  The field along the displaced surface must vanish. The exterior
             field is transverse magnetic: H has an azimuthal component only,
             and H exp(i phi) obeys the scalar Helmholtz equation.

Method. Each field is a sum over ring sources placed off the surface, inside
the body for exterior fields and outside it for the interior one, with
strengths fitted to the boundary condition by least squares. Every such sum
satisfies the field equations exactly, and the radiation condition, so the
only error is in the boundary condition, and that is measured at points the
fit never saw. Nodes and sources crowd towards the joins of the meridian,
where the curvature jumps. The static ring kernels are complete elliptic
integrals. The Helmholtz ones take their non-smooth part in the same closed
form and the rest by the trapezoid rule in azimuth.

What limits the accuracy. At rest and in spin the boundary data are smooth and
the fit converges to about one part in a million at 800 nodes. In vibration the drive is the
gradient of the static field along the surface, which is logarithmically
singular at a join, and the fit converges more slowly: four figures at 800
nodes on the cones below. Two independent checks bound that error: the power
radiated to infinity against the power fed in at the surface, and a finer
body.

Units inside this module: eps0 = mu0 = c = 1. Results are dimensionless
coefficients; report() converts with the ceilings of priority_bounds.py. No
device is modelled and no new interaction is inferred.
"""
import json
from math import asin, atanh, cos, log10, pi, radians, sin, sqrt

import numpy as np
from scipy.special import ellipe, ellipkm1, j1

from omega.priority_bounds import CLAIMED_PAIS_FLUX, SPEED_CEILING, SURFACE_FIELD_CEILING, surface_flux_scale


# ------------------------------------------------------------------ geometry

def _arc(centre_rho, centre_z, radius, start, stop):
    """Circular arc. The angle is that of the outward normal, measured from +z."""
    def point(p):
        a = start+(stop-start)*p
        return (centre_rho+radius*np.sin(a), centre_z+radius*np.cos(a), np.sin(a), np.cos(a),
                np.full_like(p, radius*abs(stop-start)))
    return point


def _line(rho0, z0, rho1, z1):
    length = sqrt((rho1-rho0)**2+(z1-z0)**2)
    t_rho, t_z = (rho1-rho0)/length, (z1-z0)/length

    def point(p):
        return (rho0+(rho1-rho0)*p, z0+(z1-z0)*p, np.full_like(p, -t_z), np.full_like(p, t_rho),
                np.full_like(p, length))
    return point


def spheroid(equatorial, polar):
    """Meridian of a spheroid from the north pole to the south pole."""
    if not (equatorial > 0 and polar > 0):
        raise ValueError("positive semi-axes required")

    def point(p):
        eta = pi*p
        rho, z = equatorial*np.sin(eta), polar*np.cos(eta)
        n_rho, n_z = np.sin(eta)/equatorial, np.cos(eta)/polar
        norm = np.hypot(n_rho, n_z)
        return rho, z, n_rho/norm, n_z/norm, pi*np.hypot(equatorial*np.cos(eta), polar*np.sin(eta))
    return [point]


def rounded_cone(half_angle, tip_radius, edge_radius, base_radius=1.0):
    """Meridian of a right circular cone with a spherical tip and a rounded base edge.

    From the apex down: a spherical cap of radius tip_radius, the straight
    flank at half_angle to the axis, a circular fillet of radius edge_radius
    whose widest point is base_radius, and the flat base back to the axis.
    """
    if not 0 < half_angle < pi/2:
        raise ValueError("half-angle must lie between 0 and 90 degrees")
    if not (tip_radius > 0 and edge_radius > 0 and base_radius > 0):
        raise ValueError("positive radii required")
    flank = (base_radius-edge_radius*(1-cos(half_angle))-tip_radius*cos(half_angle))/sin(half_angle)
    if flank <= 0 or edge_radius >= base_radius:
        raise ValueError("tip and edge radii leave no flank")
    join_z = edge_radius*sin(half_angle)+flank*cos(half_angle)          # where cap meets flank
    cap_z = join_z-tip_radius*sin(half_angle)
    return [_arc(0.0, cap_z, tip_radius, 0.0, pi/2-half_angle),
            _line(tip_radius*cos(half_angle), join_z,
                  base_radius-edge_radius*(1-cos(half_angle)), edge_radius*sin(half_angle)),
            _arc(base_radius-edge_radius, 0.0, edge_radius, pi/2-half_angle, pi),
            _line(base_radius-edge_radius, -edge_radius, 0.0, -edge_radius)]


class Body:
    """Collocation nodes, check points and ring sources for one meridian.

    Everything is graded by a local length: the radius of the largest ball
    that fits inside the body and touches the surface at the point, reduced
    near a join between segments, where the curvature jumps and the field is
    not smooth. Node spacing is a fixed fraction of that length and sources
    sit at depth times that length along the inward normal, so a sharp tip
    and a join both get fine nodes and shallow sources without any tuning.
    """

    def __init__(self, segments, nodes=600, ratio=2, depth=0.4, grading=1.0, floor=1e-3, dense=1200):
        if type(nodes) is not int or nodes < 16 or type(ratio) is not int or ratio < 1:
            raise ValueError("at least 16 nodes and a whole number of nodes per source")
        if not (0 < depth < 1 and grading > 0 and 0 < floor <= 1):
            raise ValueError("depth and floor are fractions; grading is positive")
        self.segments, self.depth = segments, depth
        count = len(segments)
        p = (np.arange(dense)+0.5)/dense
        rho, z, n_rho, n_z, _ = self._evaluate(np.concatenate([i+p for i in range(count)]))
        step = np.concatenate([np.hypot(*(np.diff(v) for v in self._evaluate(i+np.arange(dense+1)/dense)[:2]))
                               for i in range(count)])
        arc = np.cumsum(step)-step/2
        joins = np.cumsum(step)[dense-1:-1:dense]                         # arc length at interior joins
        self.feature_table = self._feature(rho, z, n_rho, n_z)
        local = self.feature_table.copy()
        if len(joins):
            gap = np.min(np.abs(arc[:, None]-joins[None, :]), axis=1)
            local = np.minimum(local, np.maximum(grading*gap, floor*local))
        t_edges = np.concatenate([[0.0], np.cumsum(step/local)])
        u_edges = np.arange(count*dense+1)/dense
        t_mid = 0.5*(t_edges[1:]+t_edges[:-1])
        self.length = float(step.sum())

        def place(number, offset):
            t = (np.arange(number)+offset)*t_edges[-1]/number
            return np.interp(t, t_edges, u_edges), np.interp(t, t_mid, local)
        u_nodes, self.local = place(nodes, 0.5)
        self.rho, self.z, self.n_rho, self.n_z, _ = self._evaluate(u_nodes)
        self.weight = self.local*t_edges[-1]/nodes                        # ds, midpoint rule in t
        self.check = self._evaluate(place(nodes, 0.0)[0][1:])[:4]
        self.check_area = pi*self.check[0]*(self.weight[1:]+self.weight[:-1])   # 2 pi rho ds between nodes
        picked = slice(ratio//2, None, ratio)
        reach = depth*self.local[picked]
        self.inner = (self.rho[picked]-reach*self.n_rho[picked], self.z[picked]-reach*self.n_z[picked], reach)
        self.outer = (self.rho[picked]+reach*self.n_rho[picked], self.z[picked]+reach*self.n_z[picked], reach)
        self.radius = max(self._widest(segment) for segment in segments)

    @staticmethod
    def _widest(segment):
        """Largest rho along one segment, to rounding."""
        coarse = np.arange(65)/64
        i = int(np.argmax(segment(coarse)[0]))
        return _golden(lambda q: float(segment(np.array([q]))[0][0]), max(i-1, 0)/64, min(i+1, 64)/64)[1]

    def _evaluate(self, u):
        u = np.asarray(u, dtype=float)
        index = np.minimum(u.astype(int), len(self.segments)-1)
        out = [np.empty_like(u) for _ in range(5)]
        for i, segment in enumerate(self.segments):
            mask = index == i
            if mask.any():
                for target, value in zip(out, segment(u[mask]-i)):
                    target[mask] = value
        return out

    @staticmethod
    def _feature(rho, z, n_rho, n_z):
        """Radius of the largest inscribed ball tangent at each point of the meridian."""
        best = np.full(len(rho), np.inf)
        for other in (rho, -rho):                                         # the axis mirrors the section
            d_rho, d_z = rho[:, None]-other[None, :], z[:, None]-z[None, :]
            along = n_rho[:, None]*d_rho+n_z[:, None]*d_z
            square = d_rho**2+d_z**2
            with np.errstate(divide='ignore', invalid='ignore'):
                ratio = np.where(along > 1e-12*np.sqrt(square), square/(2*along), np.inf)
            best = np.minimum(best, ratio.min(axis=1))
        return best

    def sample(self, per_segment=400):
        """Points spread evenly in the parameter of every segment, ends included."""
        p = np.arange(per_segment+1)/per_segment
        return self._evaluate(np.concatenate([np.minimum(i+p, i+1-1e-15) for i in range(len(self.segments))]))

    def largest(self, function, per_segment=400):
        """Largest value over the surface of a function of position, and where it is.

        function takes the arrays (rho, z, n_rho, n_z, speed) and returns one
        value per point. An even sample of every segment finds the
        neighbourhood; a golden-section search between the neighbouring sample
        points, inside that segment, finds the maximum itself, so the result
        does not depend on where the sample happened to fall.
        """
        p = np.arange(per_segment+1)/per_segment
        best = None
        for i in range(len(self.segments)):
            values = np.asarray(function(self._evaluate(np.minimum(i+p, i+1-1e-15))), dtype=float)
            j = int(np.nanargmax(values))
            if best is None or values[j] > best[0]:
                best = (float(values[j]), i, j)
        value, i, j = best
        low, high = i+max(j-1, 0)/per_segment, min(i+min(j+1, per_segment)/per_segment, i+1-1e-15)
        at, refined = _golden(lambda q: float(function(self._evaluate(np.array([q])))[0]), low, high)
        if not refined >= value:                                          # a kink at a sample point
            at, refined = min(i+j/per_segment, i+1-1e-15), value
        rho, z = (float(v[0]) for v in self._evaluate(np.array([at]))[:2])
        return dict(coefficient=refined, at_rho=rho, at_z=z)

    def rule(self, panels=48, order=6):
        """Quadrature points and weights for integrals over the whole surface.

        Gauss-Legendre panels in each segment, crowded towards its ends, where
        the surface field varies fastest. Weights include 2 pi rho ds.
        """
        x, w = np.polynomial.legendre.leggauss(order)
        edges = np.arange(panels+1)/panels
        q = (edges[:-1, None]+(x[None, :]+1)/2/panels).ravel()
        wq = np.tile(w/2/panels, panels)
        p = (1-np.cos(pi*q))/2
        speed_q = pi*np.sin(pi*q)/2
        u = np.concatenate([i+p for i in range(len(self.segments))])
        rho, z, n_rho, n_z, speed = self._evaluate(u)
        return rho, z, n_rho, n_z, 2*pi*rho*speed*np.tile(wq*speed_q, len(self.segments))


# ------------------------------------------------------------------- kernels

def _ring_sums(field_rho, field_z, source, wavenumber=0.0):
    """Azimuthal means for every field point and every ring source, by direct summation.

    The solves do not call this. It defines the kernels, with no closed form
    anywhere, and is what the closed-form kernels below are tested against.

    Returns a dict of arrays [points, sources]. With c = cos(phi) and D the
    distance from the field point to the point of the ring at azimuth phi:

      potential   mean of 1/D                     scalar potential of a unit ring charge, times 4 pi
      e_rho, e_z  its field
      dz_e_rho, dz_e_z   the z-derivative of that field
      a_phi       (rho'/2) mean of c/D            vector potential of a unit ring current
      b_rho, b_z  its field
      wave        (1/2) mean of c exp(ikD)/D      the m = 1 Helmholtz ring source
      wave_rho, wave_z   its gradient at the field point

    The trapezoid rule on a periodic analytic integrand converges like
    exp(-2 M delta), delta being the half-width of the strip of analyticity,
    which is set by the gap between ring and surface. M is chosen per source.
    """
    src_rho, src_z, gap = source
    field_rho, field_z = np.asarray(field_rho, dtype=float), np.asarray(field_z, dtype=float)
    names = ('potential', 'e_rho', 'e_z', 'dz_e_rho', 'dz_e_z', 'a_phi', 'b_rho', 'b_z')
    out = {name: np.empty((len(field_rho), len(src_rho))) for name in names}
    if wavenumber:
        out.update({name: np.empty((len(field_rho), len(src_rho)), dtype=complex)
                    for name in ('wave', 'wave_rho', 'wave_z')})
    strip = np.arccosh(1+gap**2/(2*np.abs(src_rho)*(np.abs(src_rho)+gap)))
    counts = np.clip(2**np.ceil(np.log2(20/strip)), 16, 8192).astype(int)
    for count in np.unique(counts):
        members = np.flatnonzero(counts == count)
        phi = pi*np.arange(count+1)/count
        c = np.cos(phi)
        w = np.full(count+1, 1.0/count)
        w[0] = w[-1] = 0.5/count
        block = max(1, int(2e6//(len(field_rho)*(count+1))))
        for start in range(0, len(members), block):
            cols = members[start:start+block]
            rho, z = field_rho[:, None, None], field_z[:, None, None]
            ring, dz = src_rho[cols][None, :, None], z-src_z[cols][None, :, None]
            cc = c[None, None, :]
            radial = rho-ring*cc
            d2 = rho*rho+ring*ring-2*rho*ring*cc+dz*dz
            inv = 1/np.sqrt(d2)
            inv3 = inv/d2
            inv5 = inv3/d2
            out['potential'][:, cols] = inv@w
            out['e_rho'][:, cols] = (radial*inv3)@w
            out['e_z'][:, cols] = (dz*inv3)@w
            out['dz_e_rho'][:, cols] = (-3*radial*dz*inv5)@w
            out['dz_e_z'][:, cols] = (inv3-3*dz*dz*inv5)@w
            half = 0.5*src_rho[cols][None, :]
            out['a_phi'][:, cols] = half*((cc*inv)@w)
            out['b_rho'][:, cols] = half*((cc*dz*inv3)@w)
            out['b_z'][:, cols] = half*(((ring-rho*cc)*inv3)@w)
            if wavenumber:
                distance = d2*inv
                phase = np.exp(1j*wavenumber*distance)
                out['wave'][:, cols] = 0.5*((cc*phase*inv)@w)
                slope = cc*phase*(1j*wavenumber*distance-1)*inv3
                out['wave_rho'][:, cols] = 0.5*((slope*radial)@w)
                out['wave_z'][:, cols] = 0.5*((slope*dz)@w)
    return out


def _static_sums(field_rho, field_z, source):
    """The static entries of _ring_sums in closed form, by complete elliptic integrals.

    With A = (rho + a)^2 + dz^2, B = (rho - a)^2 + dz^2 and m = 4 a rho/A, for
    a ring of radius a:

      potential  (2/pi) K/sqrt(A)
      e_z        (2/pi) dz E/(sqrt(A) B)
      e_rho      [K - (a^2 - rho^2 + dz^2) E/B]/(pi rho sqrt(A))
      a_phi      sqrt(A) [(1 - m/2) K - E]/(2 pi rho)
      b_z        [K + (a^2 - rho^2 - dz^2) E/B]/(2 pi sqrt(A))
      b_rho      dz [-K + (a^2 + rho^2 + dz^2) E/B]/(2 pi rho sqrt(A))

    and the z-derivatives of e_rho and e_z. The cost does not depend on how
    close the ring is to the surface, which is what lets sources sit very
    near a join. Close to the axis several of these are differences of nearly
    equal terms divided by rho; there m is small, and the direct sum of
    _ring_sums with sixteen points, which is exact to rounding, is used instead.
    """
    src_rho, src_z, gap = source
    field_rho, field_z = np.asarray(field_rho, dtype=float), np.asarray(field_z, dtype=float)
    rho, a = field_rho[:, None], src_rho[None, :]
    dz = field_z[:, None]-src_z[None, :]
    big = (rho+a)**2+dz*dz
    small = (rho-a)**2+dz*dz
    m = 4*a*rho/big
    near_axis = m < 0.05
    safe_rho = np.where(near_axis, 1.0, rho)
    k_int, e_int = ellipkm1(np.where(near_axis, 0.5, small/big)), ellipe(np.where(near_axis, 0.5, m))
    root = np.sqrt(big)
    total = a*a+rho*rho+dz*dz
    polar = a*a-rho*rho+dz*dz
    out = dict(
        potential=2/pi*k_int/root,
        e_z=2/pi*dz*e_int/(root*small),
        e_rho=(k_int-polar*e_int/small)/(pi*safe_rho*root),
        dz_e_z=2/pi/(root*small)*(e_int+dz*dz*(k_int-2*e_int)/big-2*e_int*dz*dz/small),
        dz_e_rho=dz/(pi*safe_rho*root)*(2*polar*e_int/(big*small)-3*e_int/small-polar*k_int/(big*small)
                                         + 2*polar*e_int/small**2),
        a_phi=root*((1-m/2)*k_int-e_int)/(2*pi*safe_rho),
        b_z=(k_int+(a*a-rho*rho-dz*dz)*e_int/small)/(2*pi*root),
        b_rho=dz*(-k_int+total*e_int/small)/(2*pi*safe_rho*root))
    rows, cols = np.nonzero(near_axis)
    if len(rows):
        # Few pairs, each with a wide strip of analyticity: sixteen points are exact.
        phi = pi*np.arange(17)/16
        c = np.cos(phi)[None, :]
        w = np.full(17, 1/16)
        w[0] = w[-1] = 1/32
        r, ring, d = field_rho[rows][:, None], src_rho[cols][:, None], dz[rows, cols][:, None]
        radial = r-ring*c
        d2 = r*r+ring*ring-2*r*ring*c+d*d
        inv = 1/np.sqrt(d2)
        inv3, inv5 = inv/d2, inv/d2**2
        half = 0.5*src_rho[cols]
        for name, value in (('potential', inv@w), ('e_rho', (radial*inv3)@w), ('e_z', (d*inv3)@w),
                            ('dz_e_rho', (-3*radial*d*inv5)@w), ('dz_e_z', (inv3-3*d*d*inv5)@w),
                            ('a_phi', half*((c*inv)@w)), ('b_rho', half*((c*d*inv3)@w)),
                            ('b_z', half*(((ring-r*c)*inv3)@w))):
            out[name][rows, cols] = value
    return out


def _factorial(n):
    out = 1.0
    for i in range(2, n+1):
        out *= i
    return out


# g(x) = [exp(x)(x - 1) + 1 - x^2/2 - x^4/8 - 5 x^6/720]/x^3
#      = 1/3 + sum over j = 2 and j >= 4 of (j + 2) x^j/(j + 3)!.
# At x = iy the even powers give the real part and the odd powers the imaginary part.
_SLOPE_EVEN = [(-1)**m*(2*m+2)/_factorial(2*m+3) for m in range(11)]               # times y^(2m)
_SLOPE_ODD = [0.0, 0.0]+[(-1)**m*(2*m+3)/_factorial(2*m+4) for m in range(2, 11)]   # times y^(2m+1)


def _slope_parts(y):
    """Real and imaginary parts of g(iy) for real y >= 0, without cancellation.

    Closed forms: Re g = (sin y - y cos y)/y^3 and
    Im g = (1 - cos y - y sin y + y^2/2 - y^4/8)/y^3 + y^3/144. Below y = 1
    they subtract nearly equal numbers, so the series is summed there.
    """
    small = y < 1.0
    inside = np.where(small, y, 0.0)
    square = inside*inside
    even = np.full(y.shape, _SLOPE_EVEN[-1])
    odd = np.full(y.shape, _SLOPE_ODD[-1])
    for a, b in zip(_SLOPE_EVEN[-2::-1], _SLOPE_ODD[-2::-1]):
        even = even*square+a
        odd = odd*square+b
    odd = odd*inside
    safe = np.where(small, 1.0, y)
    sine, cosine = np.sin(safe), np.cos(safe)
    cube = safe**3
    return (np.where(small, even, (sine-safe*cosine)/cube),
            np.where(small, odd, (1-cosine-safe*sine+safe*safe/2-safe**4/8)/cube+cube/144))


def _trapezoid(count):
    phi = pi*np.arange(count+1)/count
    weight = np.full(count+1, 1.0/count)
    weight[0] = weight[-1] = 0.5/count
    return np.cos(phi), weight


def _wave_pairs_plain(rho, z, a, zs, k, count=32):
    """Helmholtz ring sums for listed pairs by the plain trapezoid rule.

    Exact to rounding when the ring is not close to the field point: the
    error falls like exp(-2 count delta), delta being the half-width of the
    strip of analyticity in azimuth.
    """
    cosine, weight = _trapezoid(count)
    c = cosine[None, :]
    r, ring, d = rho[:, None], a[:, None], (z-zs)[:, None]
    radial = r-ring*c
    d2 = r*r+ring*ring-2*r*ring*c+d*d
    distance = np.sqrt(d2)
    phase = np.exp(1j*k*distance)
    slope = c*phase*(1j*k*distance-1)/(d2*distance)
    return 0.5*((c*phase/distance)@weight), 0.5*((slope*radial)@weight), 0.5*((slope*d)@weight)


def _wave_pairs_close(rho, z, a, zs, k, count=128):
    """The same sums for pairs where the ring is close to the field point.

    exp(ikD)/D and its gradient are not smooth at D = 0 through odd powers of
    D: 1/D, D and D^3 in the first, 1/D^3, 1/D, D and D^3 in the second. Those
    terms are integrated over azimuth in closed form, by complete elliptic
    integrals, the recurrence
    (p + 2) <D^(p+2)> = 2 (p + 1) P <D^p> - p (P^2 - Q^2) <D^(p-2)> for
    D^2 = P - Q cos(phi), and the identity cos(phi) = (P - D^2)/Q. What is
    left has five continuous derivatives however small the gap, so a fixed
    rule converges at sixth order and sources may sit as close to a join as
    the static solve puts them. The remainder is computed in real arithmetic,
    real and imaginary parts apart.
    """
    dz = z-zs
    big = (rho+a)**2+dz*dz
    small = (rho-a)**2+dz*dz
    m = 4*a*rho/big
    k_int, e_int = ellipkm1(small/big), ellipe(m)
    root = np.sqrt(big)
    total = a*a+rho*rho+dz*dz
    twice = 2*rho*a
    # Azimuthal means of D^p for p = -3, -1, 1, 3, 5, 7, then of c D^p and c^2 D^p.
    d_m3 = 2/pi*e_int/(root*small)
    d_m1 = 2/pi*k_int/root
    d_1 = 2/pi*root*e_int
    product = big*small                                                    # P^2 - Q^2
    d_3 = (4*total*d_1-product*d_m1)/3
    d_5 = (8*total*d_3-3*product*d_1)/5
    d_7 = (12*total*d_5-5*product*d_3)/7
    c_m3, c_m1, c_1, c_3, c_5 = ((total*lo-hi)/twice for lo, hi in
                                 ((d_m3, d_m1), (d_m1, d_1), (d_1, d_3), (d_3, d_5), (d_5, d_7)))
    cc_m3, cc_m1, cc_1, cc_3 = ((total*lo-hi)/twice for lo, hi in ((c_m3, c_m1), (c_m1, c_1), (c_1, c_3), (c_3, c_5)))
    cosine, weight = _trapezoid(count)
    c = cosine[None, :]
    r, ring, d = rho[:, None], a[:, None], dz[:, None]
    y = k*np.sqrt(r*r+ring*ring-2*r*ring*c+d*d)                            # k D
    half_sine, half_cosine = np.sin(y/2), np.cos(y/2)
    # Smooth part of exp(ikD)/D: [exp(iy) - 1]/D + k^2 D/2 - k^4 D^3/24, with cos y - 1 = -2 sin^2(y/2).
    rest_real = k*(y/2-2*half_sine*half_sine/y-y**3/24)
    rest_imag = k*2*half_sine*half_cosine/y
    # Smooth part of the gradient factor: (ik)^3 g(iy) = k^3 (Im g - i Re g).
    g_real, g_imag = _slope_parts(y)
    weighted = c*weight[None, :]
    radial = r-ring*c
    wave = c_m1-k*k/2*c_1+k**4/24*c_3+(rest_real*weighted).sum(1)+1j*(rest_imag*weighted).sum(1)
    cube = k**3
    wave_rho = (-(rho*c_m3-a*cc_m3)-k*k/2*(rho*c_m1-a*cc_m1)+k**4/8*(rho*c_1-a*cc_1)-k**6/144*(rho*c_3-a*cc_3)
                + cube*((g_imag*weighted*radial).sum(1)-1j*(g_real*weighted*radial).sum(1)))
    wave_z = (dz*(-c_m3-k*k/2*c_m1+k**4/8*c_1-k**6/144*c_3)
              + cube*d[:, 0]*((g_imag*weighted).sum(1)-1j*(g_real*weighted).sum(1)))
    return 0.5*wave, 0.5*wave_rho, 0.5*wave_z


def _wave_sums(field_rho, field_z, source, wavenumber):
    """Helmholtz ring sums [points, sources]: wave, wave_rho, wave_z of _ring_sums.

    Each pair is classed by the half-width delta of its strip of analyticity
    in azimuth, cosh(delta) = 1 + B/(2 rho a), with B the squared distance
    from the field point to the nearest point of the ring. The plain rule with
    M intervals is exact to rounding once 2 M delta exceeds about 38 and M
    exceeds the number of oscillations of exp(ikD) round the ring by a margin,
    so wide strips take 8 to 64 intervals. Narrow strips take the closed-form
    singular parts. The cost does not depend on how close a ring is to the
    surface.
    """
    k = float(wavenumber)
    src_rho, src_z, _ = source
    field_rho, field_z = np.asarray(field_rho, dtype=float), np.asarray(field_z, dtype=float)
    rho = np.repeat(field_rho, len(src_rho))
    z = np.repeat(field_z, len(src_rho))
    a = np.tile(src_rho, len(field_rho))
    zs = np.tile(src_z, len(field_rho))
    product = np.maximum(rho*a, 1e-300)
    strip = np.arccosh(1+((rho-a)**2+(z-zs)**2)/(2*product))
    swing = 2*k*np.sqrt(product)                                           # phase range of exp(ikD) over the ring
    intervals = np.zeros(len(rho), dtype=int)                              # 0 marks the close pairs
    for count, width, reach in ((64, 0.3, 40.0), (32, 0.6, 12.0), (16, 1.2, 4.0), (8, 2.4, 1.0)):
        intervals[(strip >= width) & (swing <= reach)] = count
    # The close rule converges at sixth order in k times its step: its error at
    # the smallest gaps stays below 3e-7 for these counts.
    close = 64 if k <= 6 else 128 if k <= 24 else 256 if k <= 60 else 512
    values = [np.empty(len(rho), dtype=complex) for _ in range(3)]
    for count in (0, 8, 16, 32, 64):
        members = np.flatnonzero(intervals == count)
        block = int(3e6//((count or close)+1))
        for start in range(0, len(members), block):
            index = members[start:start+block]
            pair = (rho[index], z[index], a[index], zs[index], k)
            got = _wave_pairs_plain(*pair, count) if count else _wave_pairs_close(*pair, close)
            for target, value in zip(values, got):
                target[index] = value
    return {name: value.reshape(len(field_rho), len(src_rho))
            for name, value in zip(('wave', 'wave_rho', 'wave_z'), values)}


def _fit(matrix, target):
    solution, *_ = np.linalg.lstsq(matrix, target, rcond=None)
    return solution


def _golden(function, low, high, iterations=90):
    """Maximum of a function with one peak on [low, high]: (argument, value)."""
    ratio = (sqrt(5)-1)/2
    a, b = low, high
    c, d = b-ratio*(b-a), a+ratio*(b-a)
    fc, fd = function(c), function(d)
    for _ in range(iterations):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b-ratio*(b-a)
            fc = function(c)
        else:
            a, c, fc = c, d, fd
            d = a+ratio*(b-a)
            fd = function(d)
    best = max(((function(v), v) for v in (low, high)), default=None)
    middle = (fc, c) if fc > fd else (fd, d)
    value, at = max(best, middle)
    return at, value


# ---------------------------------------------------------------- the solves

class Statics:
    """The charged body at rest and in steady spin.

    Units: eps0 = mu0 = 1, the peak surface field is 1 and the spin rate is 1.
    """

    def __init__(self, body, per_segment=400):
        self.body = b = body
        self.per_segment = per_segment
        nodes = (b.rho, b.z, b.n_rho, b.n_z)
        sums = _static_sums(b.rho, b.z, b.inner)
        self.charges = _fit(sums['potential'], np.full(len(b.rho), 4*pi))  # unit potential on the surface
        check = _static_sums(b.check[0], b.check[1], b.inner)
        self.potential_residual = float(np.max(np.abs(check['potential']@self.charges/(4*pi)-1)))
        peak = b.largest(self.sigma, per_segment)                          # the largest surface field
        self.peak_rho, self.peak_z = peak['at_rho'], peak['at_z']
        self.charges = self.charges/peak['coefficient']
        self.potential = 1/peak['coefficient']
        self.node_sigma = self._field(sums, self.charges, nodes)
        self.charge = float(self.charges.sum())
        self._spin(sums)

    @staticmethod
    def _field(sums, charges, points):
        return ((sums['e_rho']@charges)*points[2]+(sums['e_z']@charges)*points[3])/(4*pi)

    def sigma(self, points):
        """Surface charge density, which is the surface field, at surface points."""
        return self._field(_static_sums(points[0], points[1], self.body.inner), self.charges, points)

    def spin_field(self, points):
        """Tangential magnetic field just outside the surface at unit spin rate."""
        sums = _static_sums(points[0], points[1], self.body.inner)
        return (sums['b_rho']@self.currents)*points[3]-(sums['b_z']@self.currents)*points[2]

    def _spin(self, sums):
        """Fit the field of the carried charge: ring currents inside for the field outside, and the reverse.

        Conditions at the surface: the vector potential is continuous, and the
        tangential field jumps by the surface current sigma rho at unit spin.
        """
        b = self.body
        outer = _static_sums(b.rho, b.z, b.outer)
        t_rho, t_z = b.n_z, -b.n_rho
        current = self.node_sigma*b.rho
        scale = 1/b.local
        matrix = np.block([[sums['a_phi']*scale[:, None], -outer['a_phi']*scale[:, None]],
                           [sums['b_rho']*t_rho[:, None]+sums['b_z']*t_z[:, None],
                            -(outer['b_rho']*t_rho[:, None]+outer['b_z']*t_z[:, None])]])
        strengths = _fit(matrix, np.concatenate([np.zeros(len(b.rho)), current]))
        count = len(b.inner[0])
        self.currents, self.inside_currents = strengths[:count], strengths[count:]
        check_in = _static_sums(b.check[0], b.check[1], b.inner)
        check_out = _static_sums(b.check[0], b.check[1], b.outer)
        c_t = (b.check[3], -b.check[2])
        jump = ((check_in['b_rho']*c_t[0][:, None]+check_in['b_z']*c_t[1][:, None])@self.currents
                - (check_out['b_rho']*c_t[0][:, None]+check_out['b_z']*c_t[1][:, None])@self.inside_currents)
        target = self._field(check_in, self.charges, b.check)*b.check[0]
        self.spin_residual = float(np.max(np.abs(jump-target))/np.max(np.abs(target)))

    def _fluxes(self, points):
        sums = _static_sums(points[0], points[1], self.body.inner)
        sigma = self._field(sums, self.charges, points)
        field = (sums['b_rho']@self.currents)*points[3]-(sums['b_z']@self.currents)*points[2]
        return sigma**2*np.abs(points[2]), sigma*np.abs(field)/self.body.radius

    def coefficients(self):
        """Largest surface flux in units of (peak field)^2 times speed, for each motion.

        Translation along the axis carries the static field, so its flux is
        sigma^2 v |n_rho|. Spin gives sigma times the tangential field outside,
        measured against the rim speed. The two fluxes are perpendicular, so
        with equal speeds they add in quadrature at every point.
        """
        b, per = self.body, self.per_segment
        return dict(translation=b.largest(lambda q: self._fluxes(q)[0], per),
                    spin=b.largest(lambda q: self._fluxes(q)[1], per),
                    combined=b.largest(lambda q: np.hypot(*self._fluxes(q)), per))

    def gauss_residual(self):
        """Total surface charge by quadrature against the sum of the ring charges."""
        rho, z, n_rho, n_z, weight = self.body.rule()
        return float(np.sum(self.sigma((rho, z, n_rho, n_z))*weight)/self.charge-1)

    def area(self):
        return float(np.sum(self.body.rule()[4]))

    def capacitance(self):
        """Capacitance over 4 pi eps0 times the largest radius."""
        return self.charge/(4*pi*self.potential*self.body.radius)

    def enhancement(self):
        """Peak surface field over the mean surface field."""
        return self.area()/self.charge


class Vibration:
    """The exterior field of the body vibrating along its axis at wavenumber k.

    Unknown: H = u(rho, z) in the azimuthal direction, with u exp(i phi) a
    radiating solution of the Helmholtz equation. Condition on the surface:

        du/dn + (n_rho/rho) u = V t . dE0/dz

    which says that the field along the displaced surface vanishes; E0 is the
    static field and t the unit tangent. Units: eps0 = mu0 = c = 1, peak
    surface field 1, V = 1.
    """

    def __init__(self, statics, wavenumber):
        if not wavenumber > 0:
            raise ValueError("positive wavenumber required")
        self.statics, self.k = statics, float(wavenumber)
        self.body = b = statics.body
        nodes = (b.rho, b.z, b.n_rho, b.n_z)
        sums = _wave_sums(b.rho, b.z, b.inner, self.k)
        # Rows are weighted by the root of the arc each node stands for, so the
        # fit minimises the miss along the meridian and not the miss per node:
        # nodes crowd at the joins, where the drive cannot be matched closely.
        row = np.sqrt(b.weight/b.weight.max())
        self.strengths = _fit(self._condition(sums, nodes)*row[:, None], self._drive(nodes)*row)
        check = _wave_sums(b.check[0], b.check[1], b.inner, self.k)
        target = self._drive(b.check)
        miss = np.abs(self._condition(check, b.check)@self.strengths-target)
        # The drive is logarithmically singular at a join, so the largest miss
        # sits beside one. The area-weighted mean is the measure that matters.
        self.residual = float(np.sqrt(np.sum(miss**2*b.check_area)/np.sum(np.abs(target)**2*b.check_area)))

    @staticmethod
    def _condition(sums, points):
        rho, _, n_rho, n_z = points[:4]
        return sums['wave_rho']*n_rho[:, None]+sums['wave_z']*n_z[:, None]+sums['wave']*(n_rho/rho)[:, None]

    def _static(self, points):
        return _static_sums(points[0], points[1], self.body.inner)

    def _drive(self, points):
        """V t . dE0/dz at the given surface points."""
        sums = self._static(points)
        t_rho, t_z = points[3], -points[2]
        return ((sums['dz_e_rho']@self.statics.charges)*t_rho+(sums['dz_e_z']@self.statics.charges)*t_z)/(4*pi)

    def surface(self, points):
        """sigma, u and the first-order normal field at surface points away from the axis."""
        rho, z, n_rho, n_z = points[:4]
        wave = _wave_sums(rho, z, self.body.inner, self.k)
        static = self._static(points)
        charges = self.statics.charges
        sigma = ((static['e_rho']@charges)*n_rho+(static['e_z']@charges)*n_z)/(4*pi)
        u = wave['wave']@self.strengths
        t_rho, t_z = n_z, -n_rho
        along = (wave['wave_rho']@self.strengths)*t_rho+(wave['wave_z']@self.strengths)*t_z
        normal_field = 1j/self.k*(along+t_rho*u/rho)                      # (i/k rho) d(rho u)/ds
        carried = ((static['dz_e_rho']@charges)*n_rho+(static['dz_e_z']@charges)*n_z)/(4*pi)
        return sigma, u, normal_field, carried

    def flux_coefficient(self, per_segment=100):
        """Largest sigma |u| over the surface: the flux in units of (peak field)^2 V."""
        def product(points):
            u = _wave_sums(points[0], points[1], self.body.inner, self.k)['wave']@self.strengths
            return self.statics.sigma(points)*np.abs(u)
        return self.body.largest(product, per_segment)

    def far_power(self, order=96):
        """Radiated power over the Larmor power, from the far field of the fitted rings.

        A ring of unit strength at (a, z') sends out u = f exp(ikr)/r with
        f = -(i/2) J1(k a sin theta) exp(-i k z' cos theta). The power through
        the sphere at infinity is pi times the integral of |f|^2 sin theta,
        which a Gauss rule does to rounding. Nothing here is read off the
        surface, so the figure is exact for the field that was fitted; what
        it shares with the true field is the surface condition.
        """
        nodes, weights = np.polynomial.legendre.leggauss(max(order, int(4*self.k*self.body.length)+32))
        sine = np.sqrt(1-nodes*nodes)
        src_rho, src_z, _ = self.body.inner
        pattern = (-0.5j*j1(self.k*np.outer(sine, src_rho))*np.exp(-1j*self.k*np.outer(nodes, src_z)))@self.strengths
        return float(pi*np.sum(weights*np.abs(pattern)**2)/self.larmor())

    def larmor(self):
        """Power radiated by a point charge Q with the same velocity amplitude: Q^2 k^2/(12 pi)."""
        return self.statics.charge**2*self.k**2/(12*pi)

    def powers(self):
        """Radiated power, and the power fed by whatever moves the body, by surface quadrature.

        Radiated: half the real part of E_t u* over the surface, E_t being the
        prescribed tangential field. Mechanical: minus half the real part of
        F V*, with F the first-order force, the surface charge times the change
        of the normal field at a point that moves with the surface. Both are
        returned over the Larmor power.
        """
        rule = self.body.rule(24)
        sigma, u, normal_field, carried = self.surface(rule)
        weight = rule[4]
        tangential = self._drive(rule)/(1j*self.k)
        radiated = 0.5*np.sum((tangential*np.conj(u)).real*weight)
        shift = 1j/self.k                                                 # displacement amplitude for V = 1
        force = np.sum(sigma*(normal_field+shift*carried)*rule[3]*weight)
        return dict(radiated=float(radiated/self.larmor()), mechanical=float(-0.5*force.real/self.larmor()),
                    force=complex(force))


# ------------------------------------------------- closed forms for a spheroid

def spheroid_reference(equatorial, polar, steps=200):
    """Closed forms for a charged conducting spheroid, in this module's units.

    The charge density is Q/(4 pi a^2 c) (rho^2/a^4 + z^2/c^4)^(-1/2). Spun
    about its axis the spheroid carries the surface current of a uniformly
    magnetised one, M = omega Q/(4 pi c), so the tangential field outside is
    N M |n_rho| with N the demagnetising factor along the axis. With
    s = sin^2 of the parametric latitude and q(s) the ratio of the squared
    charge density to its peak, the two fluxes over (peak field)^2 v are

        translation  sqrt(s) q^(3/2) times c/a for a prolate body, 1 otherwise
        spin         N sqrt(s) q

    and the largest of each, and of their root sum of squares, is found by
    golden-section search over s.
    """
    a, c = float(equatorial), float(polar)
    if not (a > 0 and c > 0):
        raise ValueError("positive semi-axes required")
    if a == c:
        capacitance, factor = 1.0, 1/3
    elif c > a:
        e = sqrt(1-(a/c)**2)
        capacitance, factor = (c/a)*e/atanh(e), (1-e*e)/e**3*(atanh(e)-e)
    else:
        e = sqrt(1-(c/a)**2)
        capacitance, factor = e/asin(e), (1-sqrt(1-e*e)/e*asin(e))/(e*e)
    kappa = (c/a)**2-1
    lead = c/a if c > a else 1.0
    smallest = 1.0 if c > a else 1+kappa                                  # of 1 + kappa s, where the field peaks

    def fluxes(s):
        q = smallest/(1+kappa*s)
        return lead*sqrt(s)*q**1.5, factor*sqrt(s)*q

    def largest(function):
        grid = [function(i/steps) for i in range(steps+1)]
        i = max(range(steps+1), key=grid.__getitem__)
        return _golden(function, max(i-1, 0)/steps, min(i+1, steps)/steps)[1]
    # Peak over mean field: the peak is Q/(4 pi a^2) at the poles of a prolate
    # body and Q/(4 pi a c) at the equator otherwise; the area is closed form.
    if a == c:
        area = 4*pi*a*a
    elif c > a:
        area = 2*pi*a*a*(1+(c/(a*e))*asin(e))
    else:
        area = 2*pi*a*a*(1+(1-e*e)/e*atanh(e))
    peak = 1/(4*pi*a*a) if c > a else 1/(4*pi*a*c)
    return dict(capacitance=capacitance, demagnetising_factor=factor, field_enhancement=peak*area,
                translation=largest(lambda s: fluxes(s)[0]), spin=largest(lambda s: fluxes(s)[1]),
                combined=largest(lambda s: sqrt(fluxes(s)[0]**2+fluxes(s)[1]**2)))


# ---------------------------------------------------------------------- report

SPHEROIDS = {'sphere': (1.0, 1.0), 'prolate_2_to_1': (0.5, 1.0), 'oblate_1_to_2': (1.0, 0.5),
             'oblate_1_to_5': (1.0, 0.2)}
SPHEROID_NODES = 300
CONES = {'half_angle_30': dict(half_angle_degrees=30.0, tip_radius=0.05, edge_radius=0.1),
         'half_angle_15': dict(half_angle_degrees=15.0, tip_radius=0.05, edge_radius=0.1),
         'half_angle_30_sharper_tip': dict(half_angle_degrees=30.0, tip_radius=0.025, edge_radius=0.1)}
CONE_NODES = 800
FINER_NODES = 1200                                                        # the convergence check
# Wavenumbers times base radius at which report() solves the vibrating cones:
# near zero, and at the top of the largest peak of the frequency scan. The scan
# steps by 0.25, so the tops were placed by parabolas through three solves
# 0.05 apart around the scan's best point.
CONE_WAVENUMBERS = {'half_angle_30': (0.02, 9.72), 'half_angle_15': (0.02, 6.83)}
SPHERE_COMBINED = sqrt(10)/3                                              # max_sphere.py, rigid limit


def cone_body(half_angle_degrees, tip_radius, edge_radius, nodes=CONE_NODES):
    return Body(rounded_cone(radians(half_angle_degrees), tip_radius, edge_radius), nodes=nodes)


def _si(coefficient):
    flux = coefficient*surface_flux_scale()
    return dict(flux_W_m2=flux, orders_below_claim=log10(CLAIMED_PAIS_FLUX/flux))


def _statics_report(statics, places):
    """One body at rest and in spin. Where a maximum sits is reported only if places is set:

    on a sphere the field is the same everywhere, so its place is noise.
    """
    out = dict(nodes=len(statics.body.rho), capacitance_over_4_pi_eps0_radius=statics.capacitance(),
               field_enhancement=statics.enhancement(),
               potential_residual=statics.potential_residual, spin_residual=statics.spin_residual,
               gauss_residual=abs(statics.gauss_residual()))
    for kind, found in statics.coefficients().items():
        out[kind] = found if places else found['coefficient']
    if places:
        out['peak_field_on_axis'] = bool(statics.peak_rho < 1e-6*statics.body.radius)
    return out


def _vibration_report(statics, wavenumber, rigid):
    wave = Vibration(statics, wavenumber)
    flux, powers, far = wave.flux_coefficient(), wave.powers(), wave.far_power()
    return dict(wavenumber_times_base_radius=wavenumber, flux_coefficient=flux['coefficient'],
                at_rho=flux['at_rho'], at_z=flux['at_z'], gain_over_rigid_limit=flux['coefficient']/rigid,
                radiated_over_larmor=far, surface_radiated_over_larmor=powers['radiated'],
                mechanical_over_larmor=powers['mechanical'],
                power_balance_residual=abs(far-powers['mechanical'])/far,
                boundary_residual=wave.residual)


def sphere_vibration_exact(kR):
    """Conducting sphere, from max_sphere.py: flux coefficient and radiated power over Larmor."""
    return sqrt((1+kR*kR)/(1-kR*kR+kR**4)), 1/(1-kR*kR+kR**4)


def report():
    reference = {name: spheroid_reference(*axes) for name, axes in SPHEROIDS.items()}
    spheroids, statics = {}, {}
    for name, axes in SPHEROIDS.items():
        statics[name] = Statics(Body(spheroid(*axes), nodes=SPHEROID_NODES))
        row = _statics_report(statics[name], places=False)
        exact = reference[name]
        row.update(
            capacitance_deviation=abs(row['capacitance_over_4_pi_eps0_radius']/exact['capacitance']-1),
            field_enhancement_deviation=abs(row['field_enhancement']/exact['field_enhancement']-1),
            **{f'{kind}_deviation': abs(row[kind]/exact[kind]-1) for kind in ('translation', 'spin', 'combined')})
        spheroids[name] = row
    sphere_wave = []
    for kR in (0.3, 0.8556, 3.0):
        wave = Vibration(statics['sphere'], kR)
        gain, power = sphere_vibration_exact(kR)
        powers = wave.powers()
        sphere_wave.append(dict(
            kR=kR, flux_coefficient=wave.flux_coefficient()['coefficient'], exact_flux_coefficient=gain,
            flux_coefficient_deviation=abs(wave.flux_coefficient()['coefficient']/gain-1),
            radiated_power_deviation=abs(wave.far_power()/power-1),
            surface_power_deviation=abs(powers['radiated']/power-1),
            mechanical_power_deviation=abs(powers['mechanical']/power-1),
            boundary_residual=wave.residual))
    cones, vibration, finer = {}, {}, {}
    for name, shape in CONES.items():
        solved = Statics(cone_body(**shape))
        row = dict(shape, **_statics_report(solved, places=True))
        row.update(combined_over_sphere=row['combined']['coefficient']/SPHERE_COMBINED,
                   **_si(row['combined']['coefficient']))
        cones[name] = row
        if name in CONE_WAVENUMBERS:
            vibration[name] = [_vibration_report(solved, k, row['translation']['coefficient'])
                               for k in CONE_WAVENUMBERS[name]]
            # The same body with half as many nodes again: what the fit has left to converge.
            again = _statics_report(Statics(cone_body(nodes=FINER_NODES, **shape)), places=False)
            again.update(
                capacitance_deviation=abs(again['capacitance_over_4_pi_eps0_radius']
                                          / row['capacitance_over_4_pi_eps0_radius']-1),
                field_enhancement_deviation=abs(again['field_enhancement']/row['field_enhancement']-1),
                **{f'{kind}_deviation': abs(again[kind]/row[kind]['coefficient']-1)
                   for kind in ('translation', 'spin', 'combined')})
            finer[name] = again
    largest_wave = max(row['flux_coefficient'] for rows in vibration.values() for row in rows)
    return dict(
        scope="Charged perfectly conducting bodies of revolution, prescribed spin and axial vibration, "
              "first order in vibration amplitude and in v/c: spheroids against closed forms, and "
              "right circular cones with a spherical tip and a rounded base edge. No material model "
              "and no device.",
        physical_success=False,
        surface_field_V_m=SURFACE_FIELD_CEILING, speed_m_s=SPEED_CEILING, flux_scale_W_m2=surface_flux_scale(),
        closed_form=dict(
            spheroids={name: dict(exact, **_si(exact['combined'])) for name, exact in reference.items()},
            sphere_combined_coefficient=SPHERE_COMBINED,
            sphere=_si(SPHERE_COMBINED),
            # An oblate spheroid peaks at its equator for both motions: 1 and N.
            # N tends to 1 for a disc, so the supremum over oblate spheroids is sqrt 2.
            oblate_supremum_combined_coefficient=sqrt(2),
            oblate_supremum=_si(sqrt(2)),
            oblate_supremum_over_sphere=sqrt(2)/SPHERE_COMBINED,
            sphere_vibration_largest_coefficient=sphere_vibration_exact(sqrt(sqrt(3)-1))[0]),
        fitted=dict(
            spheroid_nodes=SPHEROID_NODES, cone_nodes=CONE_NODES,
            spheroids=spheroids, sphere_vibration=sphere_wave, cones=cones, finer_cones=finer,
            cone_vibration=vibration,
            largest_cone_coefficient_rigid=max(row['combined']['coefficient'] for row in cones.values()),
            largest_cone_coefficient_any_frequency_solved=largest_wave,
            cones_below_sphere=bool(max(max(row['combined']['coefficient'] for row in cones.values()),
                                        largest_wave) < SPHERE_COMBINED)))


SCAN = {'half_angle_30': dict(step=0.25, count=160), 'half_angle_15': dict(step=0.25, count=96)}
# Scan points around which the top of a peak is resolved in steps of 0.05: the
# largest peak of each cone, and for the 15 degree cone its close runner-up.
SCAN_TOPS = {'half_angle_30': (9.75,), 'half_angle_15': (5.0, 6.75)}


def scan(names=tuple(SCAN)):
    """Flux coefficient of the vibrating cones against frequency. Minutes per cone, not seconds.

    Run python -m omega.max_cone scan for the record tracked as
    max_cone_scan.json. The receipt gate does not replay it; test_max_cone.py
    recomputes rows of it. The step of the scan finds each peak but not its
    top, so the tops listed in SCAN_TOPS are resolved in steps of 0.05. The
    finer rows repeat the frequencies of report() on a body of FINER_NODES
    nodes, which is the convergence check.
    """
    out = {}
    for name in names:
        shape, grid = CONES[name], SCAN[name]
        solved = Statics(cone_body(**shape))
        rigid = solved.coefficients()['translation']['coefficient']
        rows = []
        for i in range(1, grid['count']+1):
            wave = Vibration(solved, i*grid['step'])
            flux = wave.flux_coefficient()
            rows.append(dict(wavenumber_times_base_radius=i*grid['step'], flux_coefficient=flux['coefficient'],
                             gain_over_rigid_limit=flux['coefficient']/rigid,
                             radiated_over_larmor=wave.far_power()))
        best = max(rows, key=lambda row: row['flux_coefficient'])
        tops = []
        for centre in SCAN_TOPS[name]:
            near = []
            for i in range(-4, 5):
                k = round(centre+0.05*i, 2)
                flux = Vibration(solved, k).flux_coefficient()
                near.append(dict(wavenumber_times_base_radius=k, flux_coefficient=flux['coefficient'],
                                 gain_over_rigid_limit=flux['coefficient']/rigid))
            top = max(near, key=lambda row: row['flux_coefficient'])
            tops.append(dict(around=centre, rows=near, largest_flux_coefficient=top['flux_coefficient'],
                             largest_gain=top['gain_over_rigid_limit'],
                             largest_at_wavenumber_times_base_radius=top['wavenumber_times_base_radius']))
        finer = Statics(cone_body(nodes=FINER_NODES, **shape))
        finer_rigid = finer.coefficients()['translation']['coefficient']
        finer_rows = [dict(nodes=FINER_NODES, **_vibration_report(finer, k, finer_rigid))
                      for k in CONE_WAVENUMBERS[name]]
        out[name] = dict(shape, nodes=CONE_NODES, rigid_limit_coefficient=rigid, rows=rows,
                         largest_flux_coefficient=best['flux_coefficient'],
                         largest_gain=best['gain_over_rigid_limit'],
                         largest_at_wavenumber_times_base_radius=best['wavenumber_times_base_radius'],
                         tops=tops,
                         finer_body=dict(nodes=FINER_NODES, rigid_limit_coefficient=finer_rigid,
                                         rows=finer_rows))
    return out


if __name__ == '__main__':
    import sys
    if sys.argv[1:2] == ['scan']:
        print(json.dumps(scan(tuple(sys.argv[2:]) or tuple(SCAN)), allow_nan=False, indent=1))
    else:
        print(json.dumps(report(), allow_nan=False, indent=2))
