import json
import sympy as s
from r09_piezo import solve,zno
from r09_source import screen
from r09_covariant import geometry,planar_shift,divergence
from r08_geometry import em_tensor
import numpy as np

t,x,y,z=s.symbols('t x y z'); b=s.Function('b')(y)
r=geometry(planar_shift(b,y),(t,x,y,z)); n=s.Matrix([1,b,0,0]); basis=s.eye(4); basis[:,0]=n
T=(basis.T*r['required_T']*basis).applyfunc(s.simplify)
# Sample local jet with b=0,b'=1,b''=0 (geometrized units); not a physical field configuration.
sample=np.array(T.subs({b:0,s.diff(b,y):1,s.diff(b,y,2):0}),float)
print(json.dumps({'ZnO_example':solve([zno(.001)],voltage=100),'opposite_polarity_pair':solve([zno(.001),zno(.001,-1)],voltage=100),'planar_shift_density':str(T[0,0]),'planar_shift_T_orthonormal':str(T),'bianchi_divergence':str(divergence(r)),'planar_shift_sample_source_screen':screen(sample),'magnetic_field_screen':screen(em_tensor([0,0,0],[0,0,1])),'positive_isotropic_radiation_source_screen':screen(np.diag([3.,1.,1.,1.]))},indent=2))
