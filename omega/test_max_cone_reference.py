"""The charged cone of max_cone.py solved again, by boundary elements.

max_cone.py fits ring sources placed off the surface. Its own tests check that
fit against closed forms on spheroids, and on the cone against a body with
more nodes, so on the cone itself everything rests on one method. Here the
cone at rest is solved a second way that shares none of it. The surface is cut
into panels of constant charge density. The potential of each panel is
integrated with the ring kernel K(m)/(pi sqrt(A)), by a Gauss rule where the
panel is far and by adaptive quadrature at and beside its logarithmic
singularity, and the densities follow by collocation at the panel midpoints.

Only the meridian is taken from the module. The numbers compared are the ones
the cone result stands on: the capacitance, the peak field over the mean, and
the translation coefficient with its place.
"""
import json
from math import pi, radians
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import ellipkm1

from omega import max_cone as m

RECEIPT = json.loads(Path(m.__file__).with_name('max_cone_results.json').read_text())


def ring_potential(r0, z0, r, z):
    """Potential at (r0, z0) of a ring of unit charge per unit length of meridian at (r, z); eps0 = 1."""
    reach = (r+r0)**2+(z-z0)**2
    return r*ellipkm1(((r-r0)**2+(z-z0)**2)/reach)/(pi*np.sqrt(reach))


def boundary_elements(segments, per_segment, order=8):
    """Capacitance over 4 pi eps0 a, peak over mean field, translation coefficient and where it sits."""
    x, w = np.polynomial.legendre.leggauss(order)
    edge = (1-np.cos(pi*np.arange(per_segment+1)/per_segment))/2          # panels crowd both ends of every segment
    low, high = np.tile(edge[:-1], len(segments)), np.tile(edge[1:], len(segments))
    owner = np.repeat(np.arange(len(segments)), per_segment)
    count = len(low)
    middle, area = np.empty((count, 3)), np.empty(count)
    for i, segment in enumerate(segments):
        mine = owner == i
        rho, z, n_rho, _, _ = segment((low[mine]+high[mine])/2)
        middle[mine] = np.c_[rho, z, n_rho]
        q = low[mine][:, None]+(high[mine]-low[mine])[:, None]*(x[None, :]+1)/2
        rho, _, _, _, speed = segment(q.ravel())
        area[mine] = (2*pi*rho*speed).reshape(q.shape)@w*(high[mine]-low[mine])/2
    matrix = np.empty((count, count))
    for j in range(count):
        segment = segments[owner[j]]
        rho, z, _, _, speed = segment(low[j]+(high[j]-low[j])*(x+1)/2)
        matrix[:, j] = (ring_potential(middle[:, 0][:, None], middle[:, 1][:, None], rho[None, :], z[None, :])
                        * speed[None, :])@w*(high[j]-low[j])/2
        for row in range(max(j-2, 0), min(j+3, count)):

            def integrand(p):
                rho, z, _, _, speed = segment(np.array([p]))
                return float(ring_potential(middle[row, 0], middle[row, 1], rho[0], z[0])*speed[0])
            cuts = (low[j], (low[j]+high[j])/2, high[j]) if row == j else (low[j], high[j])
            matrix[row, j] = sum(quad(integrand, a, b, limit=200)[0] for a, b in zip(cuts, cuts[1:]))
    sigma = np.linalg.solve(matrix, np.ones(count))                        # unit potential on the surface
    charge = float(sigma@area)
    peak = int(np.argmax(sigma))
    flux = sigma**2*np.abs(middle[:, 2])/sigma[peak]**2
    best = int(np.argmax(flux))
    return dict(capacitance=charge/(4*pi), enhancement=float(sigma[peak]*area.sum()/charge),
                peak_rho=float(middle[peak, 0]), translation=float(flux[best]), at_rho=float(middle[best, 0]))


class BoundaryElements(unittest.TestCase):
    def test_sphere_by_boundary_elements(self):
        # The second method has to be right before it can referee: a sphere has capacitance a and a uniform field.
        found = boundary_elements(m.spheroid(1.0, 1.0), 80)
        self.assertAlmostEqual(found['capacitance'], 1, places=6)
        self.assertAlmostEqual(found['enhancement'], 1, places=4)
        # The flux maximum is read at panel midpoints, and the panels are widest at the equator.
        self.assertAlmostEqual(found['translation'], 1, delta=1e-3)
        self.assertAlmostEqual(found['at_rho'], 1, delta=1e-3)

    def test_cones_by_boundary_elements(self):
        for name in ('half_angle_30', 'half_angle_15'):
            shape, row = m.CONES[name], RECEIPT['fitted']['cones'][name]
            segments = m.rounded_cone(radians(shape['half_angle_degrees']), shape['tip_radius'], shape['edge_radius'])
            found = boundary_elements(segments, 120)
            self.assertAlmostEqual(found['capacitance']/row['capacitance_over_4_pi_eps0_radius'], 1, delta=2e-7, msg=name)
            self.assertAlmostEqual(found['enhancement']/row['field_enhancement'], 1, delta=3e-5, msg=name)
            self.assertAlmostEqual(found['translation']/row['translation']['coefficient'], 1, delta=5e-5, msg=name)
            # The peak field is at the apex, and the flux maximum sits where the fit puts it, to a panel width.
            self.assertLess(found['peak_rho'], 1e-3, name)
            self.assertAlmostEqual(found['at_rho'], row['translation']['at_rho'], delta=5e-4, msg=name)
            self.assertIs(row['peak_field_on_axis'], True)


if __name__ == '__main__':
    unittest.main()
