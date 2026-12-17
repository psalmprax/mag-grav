"""OMEGA R1: scoped inverse screening and numerical accounting, not a lift certificate."""
from dataclasses import dataclass
from math import isfinite, expm1, sqrt, fsum

G = 6.67430e-11
C = 299792458.
MU0 = 4e-7*3.141592653589793
EARTH_MU = 3.986004418e14
EARTH_R = 6371000.


def positive(*x):
    if not all(isfinite(v) and v > 0 for v in x):
        raise ValueError('finite positive quantities required')


def nonnegative(*x):
    if not all(isfinite(v) and v >= 0 for v in x):
        raise ValueError('finite nonnegative quantities required')


@dataclass(frozen=True)
class Mission:
    mass: float
    duration: float
    onboard_energy: float
    gravity: float = 9.81
    fraction: float = 1.

    def __post_init__(self):
        positive(self.mass, self.duration, self.gravity, self.fraction)
        nonnegative(self.onboard_energy)
        if self.fraction > 1:
            raise ValueError('fraction exceeds one')

    @property
    def target(self):
        return self.mass*self.gravity*self.fraction

    @property
    def max_average_power(self):
        return self.onboard_energy/self.duration


@dataclass(frozen=True)
class Mechanism:
    id: str
    name: str
    physics: str
    boundary: str
    next_test: str


REGISTRY = tuple(Mechanism(*x) for x in (
    ('AG01','Induction','established','environment','EDFI loaded force and bare-source control'),
    ('AG02','Diamagnetism/superconductivity','established','environment','external field and complete mass budget'),
    ('AG03','Magnetoelectric coupling','established','internal','DMCE and exterior field backreaction'),
    ('AG04','Material phase transitions','established','internal','state-dependent mass-energy and thermal control'),
    ('AG05','Rotating fields','established','internal','closed momentum ledger and external field control'),
    ('AG06','Metamaterials','established','environment','finite source and passive loss constraints'),
    ('AG07','Magnetoelastic/piezo dynamics','established','internal','reciprocal coupling and complete apparatus forces'),
    ('AG08','Collective quantum states','established','internal','Q-CERT observable bound and physical calibration'),
    ('AG09','Frame dragging','established','earth','weak-field baseline and covariant dynamics'),
    ('AG10','Cyclic spacetime deformation','theoretical','earth','covariant multipole cycle; distinguish displacement from hover'),
    ('AG11','Stored energy and stresses','established','earth','closed stress-energy and rest energy accounting'),
    ('AG12','Beyond-GR electromagnetic gravity','hypothetical','unknown','action, source law, scoped independent constraints'),
    ('AG13','Inertia modification','hypothetical','unknown','total inertia vs quasiparticle effective mass'),
    ('AG14','Vacuum interactions','hypothetical','unknown','full boundaries, source energy and external exchange'),
    ('AG15','Fifth forces','hypothetical','earth','reciprocal source law and composition/range constraints'),
    ('AG16','Exotic stress-energy','hypothetical','unknown','realizable stress tensor and energy conditions'),
    ('AG17','Equation discovery','method','unknown','held-out prediction and independent falsification'),
    ('CTRL1','Directed photon thrust','established','excluded','P/c reference only'),
    ('CTRL2','Aerodynamic/ionic lift','established','excluded','ambient medium momentum control'),
    ('CTRL3','Manufactured magnetic track','established','excluded','external support control'),
))

# Sources are scoped evidence, not proof of any new mechanism.
EVIDENCE = (
    ('E01','https://doi.org/10.1103/PhysRevLett.129.121102','Ti/Pt free-fall differential eta; not every activated material'),
    ('E02','https://doi.org/10.1103/PhysRevLett.106.221101','Earth frame-dragging gyroscope precession; not lift'),
    ('E03','https://doi.org/10.1038/22444','Diamagnetically stabilized magnet with external field'),
    ('E04','https://doi.org/10.1007/s12567-021-00385-1','EMDrive artifact and null controls; not all propulsion mechanisms'),
)


def inverse(mission, efficiency):
    """Conditional constant force/power model; no extrapolation validity implied."""
    nonnegative(efficiency)
    available = mission.max_average_power*efficiency
    return {'target_N': mission.target, 'available_N': available,
            'fraction_of_target': available/mission.target,
            'required_N_per_W': mission.target/mission.max_average_power if mission.max_average_power else None,
            'required_power_W': mission.target/efficiency if efficiency else None}


def gravity_baseline(mission, extent=1., altitude=0., source_mass=1., separation=1., earth_J=5.86e33):
    """Newtonian and weak-field scale estimates, not universal GR bounds."""
    positive(extent, source_mass, separation, earth_J)
    nonnegative(altitude)
    r=EARTH_R+altitude
    if extent >= r: raise ValueError('extent must be smaller than radius')
    g=EARTH_MU/r**2
    # Maximum radial acceleration difference within +/- extent, not net lift.
    tide=g*extent*(2*r-extent)/(r-extent)**2
    return {'local_g':g, 'tidal_difference_m_s2':tide,
            'equatorial_frame_drag_rate_rad_s':G*earth_J/(C*C*r**3),
            'added_rest_mass_kg':mission.onboard_energy/C**2,
            'mass_energy_equivalent_J':mission.mass*C**2,
            'external_point_mass_acceleration':G*source_mass/separation**2,
            'external_point_mass_required_kg':mission.target/mission.mass*separation**2/G}


def diamagnetic_gradient(mission, density, susceptibility, active_mass):
    """Favorable external gradient, small weak isotropic linear specimen."""
    positive(density, active_mass)
    if active_mass>mission.mass or not isfinite(susceptibility) or not -0.01<=susceptibility<0:
        raise ValueError('invalid weak diamagnetic specimen')
    return mission.target*MU0*density/(active_mass*abs(susceptibility))


def radial_candidates(radius, state, stiffness, max_n=16):
    """Synthetic SELF-LIFT R4.2 inverse potential; local radial Hessian only."""
    positive(radius,state,stiffness)
    if radius<1 or type(max_n) is not int or not 1<=max_n<=16:
        raise ValueError('unsupported radial grid')
    out=[]
    for n in range(1,max_n+1):
        coupling=radius**(n-1)/(n*state)
        bias=state+coupling/(stiffness*radius**n)
        reduced=(n-1)/radius**3-1/(stiffness*radius**4*state**2)
        out.append({'n':n,'coupling':coupling,'bias':bias,'reduced_stiffness':reduced,'radial_minimum':reduced>0})
    return out


def microscope_screen(predicted_eta, scope):
    """Conservative illustrative 3-sigma statistical+systematic linear envelope.
    Only for a directly predicted Ti/Pt differential in the tested conditions.
    Not a confidence interval or a universal bound on gravity modifications.
    """
    if not isfinite(predicted_eta): raise ValueError('finite prediction required')
    if scope!='MICROSCOPE-TiPt-tested': return 'not_applicable'
    return 'outside_screen' if abs(predicted_eta+1.5e-15)>3*(2.3e-15+1.5e-15) else 'not_excluded'


def ledger(delta_energy, supplied, dissipated, exported, delta_momentum, external_impulse, exported_momentum, energy_tol, momentum_tol):
    """Residual check on supplied data, not independent conservation proof."""
    positive(energy_tol,momentum_tol)
    nonnegative(dissipated,exported)
    if not all(isfinite(x) for x in (delta_energy,supplied)): raise ValueError('nonfinite energy')
    vectors=tuple(tuple(v) for v in (delta_momentum,external_impulse,exported_momentum))
    if any(len(v)!=3 or not all(isfinite(x) for x in v) for v in vectors): raise ValueError('three finite momentum components required')
    er=fsum((delta_energy,-supplied,dissipated,exported))
    p=tuple(fsum((a,-b,c)) for a,b,c in zip(*vectors))
    pr=sqrt(fsum(x*x for x in p))
    return {'energy_residual_J':er,'momentum_residual_Ns':pr,'consistent':abs(er)<=energy_tol and pr<=momentum_tol}


def thermal_step(temperature, ambient, watts, capacity, conductance, dt):
    """Exact constant-input lumped heat model, no hotspot or safety claim."""
    positive(temperature,ambient,capacity,dt)
    nonnegative(watts,conductance)
    if conductance==0: return temperature+watts*dt/capacity
    x=-expm1(-conductance*dt/capacity)
    return temperature+(ambient-temperature)*x+(watts/conductance)*x


def screen_candidate(mechanism_id, mission, efficiency=None):
    """Never promotes a numerical candidate to physical success."""
    m=next((x for x in REGISTRY if x.id==mechanism_id),None)
    if m is None: raise ValueError('unknown mechanism')
    if efficiency is not None: nonnegative(efficiency)
    if m.boundary=='excluded': status='excluded_by_mission'
    elif m.boundary=='internal': status='needs_external_coupling'
    elif efficiency is None: status='unquantified'
    elif inverse(mission,efficiency)['fraction_of_target']<1: status='insufficient_in_declared_model'
    else: status='conditional_target_only'
    return {'id':m.id,'status':status,'physical_success':False,'next_test':m.next_test}


def report():
    m=Mission(100,60,1e6)
    return {'mission':{'mass_kg':m.mass,'duration_s':m.duration,'energy_J':m.onboard_energy},
            'inverse':inverse(m,1.792186731e-19), 'gravity':gravity_baseline(m),
            'diamagnetic_gradient_T2_m':diamagnetic_gradient(m,9780,-1.7e-4,1),
            'radial_candidates':radial_candidates(1.01,1,4),
            'registry':[screen_candidate(x.id,m,1.792186731e-19 if x.id=='AG01' else None) for x in REGISTRY]}


if __name__=='__main__':
    import json
    print(json.dumps(report(),indent=2,allow_nan=False))
