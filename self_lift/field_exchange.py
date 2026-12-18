"""Static canonical scalar exchange between disjoint uniform spherical shells.

Hypothetical signed charges; no material realization or dynamic field solution.
Units must be consistent. G is the chosen field normalization and gravity constant.
"""
from dataclasses import dataclass
import math


def shell_factor(z):
    if not math.isfinite(z) or z < 0:
        raise ValueError('invalid shell argument')
    return -math.expm1(-2*z)/(2*z) if z else 1.0


@dataclass(frozen=True)
class Exchange:
    G: float
    M: float
    m: float
    R: float
    a: float
    mu: float
    Q: float
    q: float
    k: float
    b: float

    def __post_init__(self):
        if not all(math.isfinite(v) for v in vars(self).values()) or min(
                self.G,self.M,self.m,self.R,self.a,self.k) <= 0 or self.mu < 0:
            raise ValueError('invalid parameters')

    def kernel(self,d):
        if not math.isfinite(d) or d <= self.R+self.a:
            raise ValueError('disjoint shells required')
        return (self.G*shell_factor(self.mu*self.R)*shell_factor(self.mu*self.a)
                *math.exp(-self.mu*(d-self.R-self.a))/d)

    @property
    def self_coefficient(self):
        return self.G*self.q**2/self.a*shell_factor(self.mu*self.a)

    @property
    def effective_k(self):
        return self.k-self.self_coefficient

    def ledger(self,d,s):
        if not math.isfinite(s):
            raise ValueError('nonfinite state')
        pair = self.kernel(d)*self.Q*self.q*s
        field = (self.G*self.Q**2/(2*self.R)*shell_factor(self.mu*self.R)
                 +self.self_coefficient*s*s/2+pair)
        source = -2*field
        spring = self.k*(s-self.b)**2/2
        gravity = -self.G*self.M*self.m/d
        return dict(field=field,source=source,spring=spring,gravity=gravity,
                    total=gravity-field+spring)

    def derivatives(self,d,s):
        """Gradient and Hessian of the on-shell energy (Earth self term constant)."""
        self.ledger(d,s)
        A=self.G*self.M*self.m
        B=self.kernel(d)*self.Q*self.q
        L=self.mu+1/d
        return ((A/d**2+B*s*L, -B-self.self_coefficient*s+self.k*(s-self.b)),
                (-2*A/d**3-B*s*(L*L+1/d**2), B*L, self.effective_k))

    def relaxed(self,d):
        if self.effective_k <= 0:
            raise ValueError('nonpositive internal stiffness; no strict minimum')
        return (self.k*self.b+self.kernel(d)*self.Q*self.q)/self.effective_k

    def screen(self,d,s):
        grad,(rr,rs,ss)=self.derivatives(d,s)
        return dict(radial_force=-grad[0],state_force=-grad[1],clamped=rr,
                    relaxed=rr-rs*rs/ss if ss>0 else None,
                    internal_stable=ss>0)


def inverse(G,M,m,R,a,mu,Q,d,s,k):
    """Solve force and state stationarity, conditional on signed scalar charge."""
    if not math.isfinite(s) or s<=0 or not math.isfinite(Q) or Q==0:
        raise ValueError('nonzero Earth charge and positive target state required')
    proto=Exchange(G,M,m,R,a,mu,Q,0,k,0)
    kernel=proto.kernel(d)
    if kernel==0:
        raise ValueError('kernel underflow; no finite numerical inverse')
    q=-G*M*m/(d*d*kernel*Q*s*(mu+1/d))
    proto=Exchange(G,M,m,R,a,mu,Q,q,k,0)
    if proto.effective_k<=0:
        raise ValueError('scalar self-energy destabilizes internal state')
    b=(proto.effective_k*s-proto.kernel(d)*Q*q)/k
    return Exchange(G,M,m,R,a,mu,Q,q,k,b)
