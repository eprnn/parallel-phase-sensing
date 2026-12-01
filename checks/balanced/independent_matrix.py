"""Standalone audit. Python 3 and NumPy. Run python independent_matrix.py."""
from dataclasses import dataclass
from itertools import product
from math import comb, cos, isqrt, sin, sqrt
from functools import reduce
import numpy as np

BITS = 256
S = 1 << BITS


def ceildiv(x, y):
    return -((-x) // y)


@dataclass(frozen=True)
class I:
    # Integers are endpoints in units of 2**-BITS. All arithmetic rounds outward.
    lo: int
    hi: int

    def __add__(x, y):
        y = box(y)
        return I(x.lo + y.lo, x.hi + y.hi)

    __radd__ = __add__

    def __neg__(x):
        return I(-x.hi, -x.lo)

    def __sub__(x, y):
        return x + (-box(y))

    def __rsub__(x, y):
        return box(y) + (-x)

    def __mul__(x, y):
        y = box(y)
        corners = [a*b for a in (x.lo, x.hi) for b in (y.lo, y.hi)]
        return I(min(corners)//S, ceildiv(max(corners), S))

    __rmul__ = __mul__

    def __truediv__(x, y):
        y = box(y)
        assert y.lo > 0
        return x * I(S*S//y.hi, ceildiv(S*S, y.lo))

    def __pow__(x, k):
        assert k >= 0
        value = box(1)
        while k:
            if k % 2:
                value *= x
            x = x*x
            k //= 2
        return value

    def root(x):
        assert x.lo >= 0
        return I(isqrt(x.lo*S), isqrt(x.hi*S)+1)

    def display(x, digits=12):
        def fmt(i):
            sign = '-' if i < 0 else ''
            integer, decimal = divmod(abs(i), 10**digits)
            return f'{sign}{integer}.{decimal:0{digits}d}'
        return '[' + fmt(x.lo*10**digits//S) + ', ' + fmt(ceildiv(x.hi*10**digits,S)) + ']'


def box(x):
    return x if isinstance(x, I) else I(x*S, x*S)


def half_twist(n):
    # Largest grid point h with h**3*n**2 <= 1.
    lo, hi = 0, S
    while hi - lo > 1:
        mid = (lo + hi)//2
        if mid**3*n*n <= S**3:
            lo = mid
        else:
            hi = mid
    return I(lo, hi)


def trig(x, odd):
    # Alternating series. At stopping, the next term bounds the remainder.
    assert 0 <= x.lo and x.hi <= 2*S
    term = x if odd else box(1)
    total = term
    step = 0
    while True:
        j = int(odd) + 2*step
        term = term*x*x/((j+1)*(j+2))
        step += 1
        if term.hi < 16:
            return total + I(-term.hi, term.hi)
        total += -term if step % 2 else term


def finite_interval(n, p, u):
    h = half_twist(n)
    c = trig(h, False)
    a = (n-1)*(1-trig(2*h, False)**(n-2))/2
    b = (n-1)*trig(h, True)*c**(n-2)
    large = 1+a/2+((a/2)**2+b*b).root()
    v = (1+a-b*b)/large  # determinant / larger eigenvalue
    eta = 1-p
    floor = p - 2*p*p*u*(1-u)
    return 2*eta**2*c**(2*n-2)/(eta**2*v+floor)


def moments_formula(n, p, u):
    h = n**(-2/3)
    a = (n-1)*(1-cos(2*h)**(n-2))/2
    b = (n-1)*sin(h)*cos(h)**(n-2)
    v = n/4*(1+a/2-sqrt((a/2)**2+b*b))
    eta = 1-p
    slope = n*eta*cos(h)**(n-1)
    sq = (eta + p*p*((1-u)**2+u**2))/4
    cross = eta**2*(v-n/4)/(n*(n-1))
    return np.array([slope, sq, cross, n*sq+n*(n-1)*cross])


def dicke(n, p, u):
    # Work in excitation-number basis. Spin actions and a 2x2 diagonalization
    # replace the closed-form spin moments entirely.
    k = np.arange(n+1)
    m = n/2-k
    h = n**(-2/3)
    psi = np.array([sqrt(comb(n,j)/2**n) for j in k.tolist()])*np.exp(-1j*h*m*m)
    ladder = np.sqrt((n-k[:-1])*(k[:-1]+1))
    raised = np.r_[ladder*psi[1:], 0]
    lowered = np.r_[0, ladder*psi[:-1]]
    x = (raised+lowered)/2
    y = (raised-lowered)/(2j)
    z = m*psi
    centered = [w-np.vdot(psi,w)*psi for w in (y,z)]
    cov = np.array([[np.vdot(a,b).real for b in centered] for a in centered])
    minv = np.linalg.eigvalsh(cov)[0]
    eta = 1-p
    slope = 2*eta*np.vdot(psi,x).real
    var = eta**2*minv+n*(p-2*p*p*u*(1-u))/4
    return slope**2/(2*n*var)


def tensor(ops):
    return reduce(np.kron, ops)


def lifted(op, site, count):
    return tensor(op if j == site else np.eye(2) for j in range(count))


def physical(n, p, u):
    # Prepare in the logical computational basis, actually apply the x rotation,
    # and embed. Subsequent dynamics and final readout are all on 2n qubits.
    X = np.array([[0,1],[1,0]])
    Y = np.array([[0,-1j],[1j,0]])
    Z = np.diag([1.,-1.])
    jy, jz = [sum(lifted(a,j,n) for j in range(n))/2 for a in (Y,Z)]
    psi0 = np.exp(-1j*n**(-2/3)*np.diag(jz)**2)/sqrt(2**n)
    yz = [a@psi0 for a in (jy,jz)]
    cov = np.array([[np.vdot(a,b).real for b in yz] for a in yz])
    ey, ez = np.linalg.eigh(cov)[1][:,0]
    angle = np.arctan2(-ez,ey)  # Rx† Jy Rx = Jy cos(phi) - Jz sin(phi)
    rx = np.eye(2)*cos(angle/2)-1j*X*sin(angle/2)
    enc = np.array([[1.,0.],[0.,0.],[0.,0.],[0.,1.]])
    psi = tensor([enc@rx]*n) @ psi0
    rho = np.outer(psi,psi.conj())
    count = 2*n
    g = sum(lifted(Z,j,count) for j in range(count))/2
    deriv = -1j*(g@rho-rho@g)
    k0 = np.diag([1.,sqrt(1-p)])
    k1 = np.array([[0.,sqrt(p)],[0.,0.]])
    kraus = [sqrt(1-u)*a for a in (k0,k1)] + [sqrt(u)*X@a@X for a in (k0,k1)]
    for j in range(count):
        ops = [lifted(a,j,count) for a in kraus]
        rho, deriv = [sum(t@a@t.conj().T for t in ops) for a in (rho,deriv)]
    # Columns are physical |Y+>, |Y->, |01>, |10>. Keep both odd outcomes.
    read = np.array([[1/sqrt(2),1/sqrt(2),0,0],[0,0,1,0],
                     [0,0,0,1],[1j/sqrt(2),-1j/sqrt(2),0,0]])
    basis = tensor([read]*n)
    prob, dp = [np.diag(basis.conj().T@a@basis).real for a in (rho,deriv)]
    assert np.min(prob) > -1e-14 and abs(sum(prob)-1) < 1e-12 and abs(sum(dp)) < 1e-12
    outcomes = np.array(list(product([0.5,-0.5,0.,0.], repeat=n)))
    score = outcomes.sum(axis=1)
    values = np.array([dp@score, prob@(outcomes[:,0]**2), prob@(outcomes[:,0]*outcomes[:,1]),
                       prob@(score**2)-(prob@score)**2])
    return values, prob@score, sum(prob[np.any(outcomes==0,axis=1)])


if __name__ == '__main__':
    for u in (0.,0.01):
        vals, mean, flagged = physical(3,0.1,u)
        err = np.max(np.abs(vals-moments_formula(3,0.1,u)))
        print('six-qubit u=%g slope/single-square/cross/variance' % u, vals.tolist(),
              'mean', mean, 'any-flag mass', flagged, 'max error', err)
        assert err < 1e-8 and abs(mean) < 1e-12
    for n, den in [(100,10),(200,10),(500,10),(216,10),(125,8),(216,2)]:
        p = box(1)/den
        cold = finite_interval(n,p,box(0))
        for thermal in ([False,True] if den==10 and n in (100,200,500) else [False]):
            u = box(1)/100 if thermal else box(0)
            bound = finite_interval(n,p,u)
            independent = dicke(n,1/den,0.01 if thermal else 0.)
            err = max(abs(independent-bound.lo/S),abs(independent-bound.hi/S))
            print(n, 'p=1/'+str(den), 'u='+str(0.01 if thermal else 0.), bound.display(),
                  'Dicke', format(independent,'.14f'), 'delta vs u=0',
                  (bound-cold).display() if thermal else '-', 'Dicke err', format(err,'.3g'))
            assert err < 1e-10
