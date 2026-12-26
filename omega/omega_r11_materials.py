"""Experimental material equilibrium reference audit and physical-law diagnostics."""
import math
import numpy as np

def equilibrium_reference(symbol):
    """Optimize EMT independently of the tabulated lattice; verify a local energy stencil."""
    from ase.build import bulk
    from ase.calculators.emt import EMT
    from ase.data import reference_states,atomic_numbers
    from scipy.optimize import minimize_scalar
    if symbol not in ('Al','Cu','Ni','Ag','Au','Pd','Pt'):raise ValueError('supported fcc EMT elements')
    def energy(a):
        if not math.isfinite(a) or a<=0:raise ValueError('lattice')
        atom=bulk(symbol,'fcc',a=float(a),cubic=True);atom.calc=EMT()
        return float(atom.get_potential_energy()/len(atom))
    fit=minimize_scalar(energy,bounds=(2.7,5.2),method='bounded',options={'xatol':1e-7})
    lattice=float(fit.x);h=1e-3;e0=energy(lattice);em=energy(lattice-h);ep=energy(lattice+h)
    reference=reference_states[atomic_numbers[symbol]]
    if reference['symmetry']!='fcc':raise ValueError('not fcc')
    a=float(reference['a']);gradient=(ep-em)/(2*h);curvature=(ep+em-2*e0)/(h*h)
    if not all(math.isfinite(x) for x in (a,gradient,curvature,e0)):raise ValueError('nonfinite energy stencil')
    return {'element':symbol,'reference_angstrom':a,'EMT_equilibrium_angstrom':lattice,'relative_error':abs(lattice-a)/a,'computed_energy_ev_atom':e0,'evaluations':int(fit.nfev)+3,'converged':bool(fit.success),'independent_stencil_gradient_ev_angstrom':gradient,'independent_stencil_curvature_ev_angstrom2':curvature,'local_minimum_stencil':bool(em>e0 and ep>e0 and curvature>0)}

def kepler_invariant(distance,period):
    d=np.asarray(distance,float);p=np.asarray(period,float)
    if d.shape!=p.shape or d.ndim!=1 or len(d)<2 or not np.isfinite(d).all() or not np.isfinite(p).all() or np.any(d<=0) or np.any(p<=0):raise ValueError('positive orbital values')
    v=p**2/d**3
    if not np.isfinite(v).all() or np.any(v<=0):raise ValueError('invalid invariant')
    return {'samples':len(d),'mean_ratio':float(v.mean()),'relative_std':float(v.std()/v.mean()),'max_relative_deviation':float(np.max(np.abs(v/v.mean()-1)))}
