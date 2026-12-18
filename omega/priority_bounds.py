"""First-bound screens for the active OMEGA priorities.

Run python -m omega.priority_bounds for the report tracked as
priority_bounds_results.json and cited by PRIORITY_SPECS.md.

Each function evaluates what established physics allows under stated and
deliberately generous assumptions. A ceiling that falls orders of magnitude
short of a claim closes that claim under the stated physics. A ceiling that
does not fall short proves nothing. No function here models a device,
calibrates a material or infers a new interaction.
"""
import cmath
import json
from math import isfinite, pi, sqrt

# SI defining constants are exact. The rest are CODATA 2018 recommended values.
C = 299792458.0                  # m/s, exact
H = 6.62607015e-34               # J s, exact
E_CHARGE = 1.602176634e-19       # C, exact
HBAR = H/(2*pi)
EPS0 = 8.8541878128e-12          # F/m
G_NEWTON = 6.67430e-11           # m^3 kg^-1 s^-2
M_ELECTRON = 9.1093837015e-31    # kg
STANDARD_G = 9.80665             # m/s^2, exact by definition
ALPHA = E_CHARGE**2/(4*pi*EPS0*HBAR*C)

# Generous ceilings and quoted claims. These are assumptions of the screen,
# not measured properties of any apparatus.
SURFACE_FIELD_CEILING = 1e11     # V/m. Metals field-evaporate at tens of V/nm, below this.
SPEED_CEILING = 1e4              # m/s. Above sqrt(strength/density) of any known material.
CLAIMED_PAIS_FLUX = 1e33         # W/m^2. AIAA 2017-5343 eq. 2-3 as recorded in R34.md.
SOLAR_CONSTANT = 1361.0          # W/m^2. Total solar irradiance at 1 au.
COSMIC_RAY_ENERGY_DENSITY = 1e6*E_CHARGE  # J/m^3. 1 eV/cm^3, local interstellar order of magnitude.
MORAY_CLAIMED_POWER = 50e3       # W. MOR-12.


def _positive(*values):
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not isfinite(v) or v <= 0:
            raise ValueError("finite positive inputs required")


def schwinger_field():
    """Critical field m^2 c^3/(e hbar) of QED vacuum pair production, V/m."""
    return M_ELECTRON**2*C**3/(E_CHARGE*HBAR)


def vacuum_nonlinearity(field):
    """Leading nonlinear vacuum term relative to the Maxwell term.

    For a pure electric field the Euler-Heisenberg quartic term divided by
    the quadratic Lagrangian is (alpha/45 pi)(E/E_S)^2. Weak-field expansion
    only, so fields within two decades of the Schwinger field are rejected.
    """
    _positive(field)
    ratio = field/schwinger_field()
    if ratio > 1e-2:
        raise ValueError("outside the weak-field expansion")
    return ALPHA/(45*pi)*ratio**2


def surface_flux_scale(field=SURFACE_FIELD_CEILING, speed=SPEED_CEILING):
    """Scale of the Poynting flux at a charged surface moving tangentially, W/m^2.

    Surface charge sigma = eps0 E gives normal field E. Convecting it at speed
    v gives sheet current K = sigma v, and the tangential field jumps by mu0 K
    across the surface, so |E x B|/mu0 is of order eps0 E^2 v. This flux
    circulates with the surface. It is not radiated power.

    This is a scale, not a ceiling. It is exact for slow rigid translation,
    where B = v x E/c^2 whatever the shape. The sphere solution in
    max_sphere.py gives one third of it for rotation, and for vibration up to
    1.216 times it with bound charge and 1.468 times it on a conductor, once
    the sphere is comparable with the wavelength. An earlier version of this
    function was named a ceiling and claimed the tangential field was at most
    mu0 K; that holds in the static limit only.
    """
    _positive(field, speed)
    if speed >= C:
        raise ValueError("subluminal speed required")
    return EPS0*field**2*speed


def sheet_radiation_flux(field=SURFACE_FIELD_CEILING, speed=SPEED_CEILING):
    """Peak intensity radiated to one side by an oscillating charge sheet, W/m^2.

    A planar sheet current K(t) radiates E = mu0 c K/2 to each side at every
    frequency, so S = mu0 c K^2/4 = eps0 E^2 v^2/(4 c) at velocity amplitude v.

    The sheet is a reference, not the most favourable radiator, as an earlier
    version of this docstring claimed. It sends half its power to each side,
    and the solved sphere does not approach it. With the same surface current, the
    sphere in max_sphere.py sends four times this intensity from its equator,
    at an interior antinode when the charge is bound and at any large kR when
    it is a conductor; and the standing wave inside a hollow bound-charge
    shell is larger again by (kR)^2.
    """
    _positive(field, speed)
    if speed >= C:
        raise ValueError("subluminal speed required")
    return EPS0*field**2*speed**2/(4*C)


def planck_force(factor=1.0):
    """factor c^4/G, the only force scale that c and G form, N."""
    _positive(factor)
    return factor*C**4/G_NEWTON


def isotropic_flux(energy_density):
    """One-sided flux u c/4 of an isotropic relativistic energy density, W/m^2."""
    _positive(energy_density)
    return energy_density*C/4


def collector_area(power, flux):
    """Smallest perfectly absorbing area intercepting the stated power, m^2."""
    _positive(power, flux)
    return power/flux


def photon_recoil(power, reflectivity=1.0):
    """Force of a normally incident beam, (1 + R) P/c, N."""
    _positive(power)
    if isinstance(reflectivity, bool) or not isinstance(reflectivity, (int, float)) \
            or not 0 <= reflectivity <= 1:
        raise ValueError("reflectivity must lie in [0, 1]")
    return (1+reflectivity)*power/C


def rayleigh_free_free():
    """Critical Rayleigh number 27 pi^4/4 between two stress-free boundaries."""
    return 27*pi**4/4


def _rigid_determinant(rayleigh, wavenumber):
    """Even-mode boundary determinant of (D^2 - a^2)^3 W = -R a^2 W.

    Rigid conducting plates at z = +-1/2 require W = DW = (D^2 - a^2)^2 W = 0.
    Even solutions are sums of cosh(q z) with q^2 = a^2 + lambda over the three
    cube roots lambda of -R a^2. Two columns are complex conjugates, which
    makes the determinant purely imaginary; its imaginary part is returned.
    """
    scale = (rayleigh*wavenumber**2)**(1/3)
    columns = []
    for k in range(3):
        root = scale*cmath.exp(1j*pi*(2*k+1)/3)
        q = cmath.sqrt(wavenumber**2+root)
        columns.append((cmath.cosh(q/2), q*cmath.sinh(q/2), root**2*cmath.cosh(q/2)))
    (a, d, g), (b, e, h), (c, f, i) = columns
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)).imag


def _lowest_rigid_rayleigh(wavenumber, start=1000.0, step=25.0, limit=5000.0):
    """Smallest Rayleigh number above start at which the determinant vanishes."""
    low, f_low = start, _rigid_determinant(start, wavenumber)
    while low < limit:
        high = low+step
        f_high = _rigid_determinant(high, wavenumber)
        if f_low == 0:
            return low
        if f_low*f_high < 0:
            for _ in range(200):
                mid = (low+high)/2
                f_mid = _rigid_determinant(mid, wavenumber)
                if f_low*f_mid <= 0:
                    high = mid
                else:
                    low, f_low = mid, f_mid
                if high-low <= 1e-13*high:
                    break
            return (low+high)/2
        low, f_low = high, f_high
    raise ArithmeticError("no marginal state bracketed")


def rayleigh_rigid_rigid(lower=2.6, upper=3.6):
    """Critical Rayleigh number and wavenumber between two rigid plates.

    Linear stability of the Boussinesq layer: the marginal Rayleigh number is
    minimized over the horizontal wavenumber by golden-section search. The
    threshold is independent of the Prandtl number. Reference values are
    1707.762 at a = 3.117 (Reid and Harris 1958; Chandrasekhar 1961).
    """
    _positive(lower, upper)
    if not lower < upper:
        raise ValueError("empty wavenumber interval")
    ratio = (sqrt(5)-1)/2
    x1, x2 = upper-ratio*(upper-lower), lower+ratio*(upper-lower)
    r1, r2 = _lowest_rigid_rayleigh(x1), _lowest_rigid_rayleigh(x2)
    while upper-lower > 1e-8:
        if r1 < r2:
            upper, x2, r2 = x2, x1, r1
            x1 = upper-ratio*(upper-lower)
            r1 = _lowest_rigid_rayleigh(x1)
        else:
            lower, x1, r1 = x1, x2, r2
            x2 = lower+ratio*(upper-lower)
            r2 = _lowest_rigid_rayleigh(x2)
    wavenumber = (lower+upper)/2
    return _lowest_rigid_rayleigh(wavenumber), wavenumber


def report():
    field = schwinger_field()
    surface = surface_flux_scale()
    cosmic = isotropic_flux(COSMIC_RAY_ENERGY_DENSITY)
    recoil = photon_recoil(1e-3)
    rayleigh, wavenumber = rayleigh_rigid_rigid()
    return dict(
        physical_success=False,
        schwinger_field_V_m=field,
        surface_field_ceiling_V_m=SURFACE_FIELD_CEILING,
        surface_field_over_schwinger=SURFACE_FIELD_CEILING/field,
        vacuum_nonlinearity_at_ceiling=vacuum_nonlinearity(SURFACE_FIELD_CEILING),
        surface_charge_ceiling_C_m2=EPS0*SURFACE_FIELD_CEILING,
        speed_ceiling_m_s=SPEED_CEILING,
        surface_flux_scale_W_m2=surface,
        sheet_radiated_flux_W_m2=sheet_radiation_flux(),
        claimed_pais_flux_W_m2=CLAIMED_PAIS_FLUX,
        claim_over_surface_scale=CLAIMED_PAIS_FLUX/surface,
        planck_force_N=planck_force(),
        planck_force_quarter_N=planck_force(1/4),
        planck_force_einstein_N=planck_force(1/(8*pi)),
        solar_constant_W_m2=SOLAR_CONSTANT,
        cosmic_ray_flux_ceiling_W_m2=cosmic,
        moray_claimed_power_W=MORAY_CLAIMED_POWER,
        moray_area_cosmic_m2=collector_area(MORAY_CLAIMED_POWER, cosmic),
        moray_area_sunlight_m2=collector_area(MORAY_CLAIMED_POWER, SOLAR_CONSTANT),
        probe_recoil_1mW_N=recoil,
        probe_recoil_over_1mg_weight=recoil/(1e-6*STANDARD_G),
        rayleigh_free_free=rayleigh_free_free(),
        rayleigh_rigid_rigid=rayleigh,
        rayleigh_rigid_rigid_wavenumber=wavenumber)


if __name__ == '__main__':
    print(json.dumps(report(), allow_nan=False, indent=2))
