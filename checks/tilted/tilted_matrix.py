"""Six physical probes. Python 3 and NumPy. OPENBLAS_NUM_THREADS=1 python tilted_matrix.py"""
from functools import reduce
from itertools import product
from math import asin, cos, sin, sqrt
import numpy as np

M = 3
P = 51/100
U0 = 1/3
DIM = 4**M
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1., -1.])
ID = np.eye(2)
PLUS = (np.array([1.,0.,0.,1.])/sqrt(2))


def kron(ops):
    return reduce(np.kron, ops)


def at_pair(op, i):
    return kron([op if j == i else np.eye(4) for j in range(M)])


def at_qubit(op, i):
    return kron([op if j == i else ID for j in range(2*M)])


def spin_rotation(pair_pauli, angle):
    # The physical generators XX and YX equal logical X and Y in the even code.
    gate = cos(angle/2)*np.eye(4)-1j*sin(angle/2)*pair_pauli
    return kron([gate]*M)


def expectation(state, observable):
    return np.vdot(state,observable@state).real


def emit(name, value):
    print(f'{name:47s} {value: .15f}')


def main():
    lx, ly, lz = np.kron(X,X), np.kron(Y,X), np.kron(Z,ID)
    Jy, Jz = [sum(at_pair(op,i) for i in range(M))/2 for op in (ly,lz)]
    h = M**(-2/3)
    tw = np.exp(-1j*h*np.diag(Jz)**2)*kron([PLUS]*M)
    tangents = [op@tw-expectation(tw,op)*tw for op in (Jy,Jz)]
    covariance = np.array([[np.vdot(a,b).real for b in tangents] for a in tangents])
    _, axes = np.linalg.eigh(covariance)
    ey, ez = axes[:,0]
    if ey < 0:
        ey, ez = -ey,-ez
    x_angle = np.arctan2(-ez,ey)
    aligned = spin_rotation(lx,x_angle)@tw
    alpha = asin(1-2*U0)
    psi = spin_rotation(ly,alpha)@aligned
    rho0 = np.outer(psi,psi.conj())
    assert abs(np.linalg.norm(psi)-1)<1e-13
    ground = np.diag([1.,0.,0.,0.])
    excited = np.diag([0.,0.,0.,1.])
    g = expectation(psi,at_pair(ground,0))
    e = expectation(psi,at_pair(excited,0))
    assert abs(g+e-1)<1e-13
    source_z = expectation(aligned,Jz)
    Jx = sum(at_pair(lx,i) for i in range(M))/2
    g_spin = 0.5+(cos(alpha)*source_z-sin(alpha)*expectation(aligned,Jx))/M
    assert abs(g-g_spin)<1e-13
    # Signal and tangent on the full physical Hilbert space.
    diag_H = np.diag(sum(at_qubit(Z,i) for i in range(2*M))/2)
    drho0 = -1j*(diag_H[:,None]-diag_H[None,:])*rho0
    k0 = np.diag([1,sqrt(1-P)])
    k1 = np.array([[0,sqrt(P)],[0,0]])
    # Explicitly enumerate all 64 environment records. Hidden double jumps
    # are an internal diagnostic only. The physical output sums over records.
    channels = [kron([k0 if x == 0 else k1 for x in jumps])
                for jumps in product((0,1), repeat=2*M)]
    local_read = np.array([[1/sqrt(2),1/sqrt(2),0,0],[0,0,1,0],
                           [0,0,0,1],[1j/sqrt(2),-1j/sqrt(2),0,0]])
    read = kron([local_read]*M)

    def output(rho):
        return sum(k@rho@k.conj().T for k in channels)

    def diag_read(rho):
        return np.diag(read.conj().T@rho@read).real

    rho = output(rho0)
    dist = diag_read(rho)
    deriv = diag_read(output(drho0))
    score = np.array(list(product([0.5,-0.5,0.,0.],repeat=M)))
    total = score.sum(axis=1)
    assert np.min(dist)>0 and abs(np.sum(dist)-1)<1e-13 and abs(sum(deriv))<1e-13
    avg, slope = dist@total, deriv@total
    var = dist@(total**2)-avg**2
    local_sq = dist@(score[:,0]**2)
    cross = dist@(score[:,0]*score[:,1])
    local_double = channels[3*16:]  # first pair's two Kraus bits are both 1
    hidden = sum(k@rho0@k.conj().T for k in local_double)
    hidden_prob = np.trace(hidden).real
    assert abs(hidden_prob - e*P**2)<1e-13
    hidden_read = diag_read(hidden)
    assert abs(hidden_read@(score[:,0]**2)-hidden_prob/4)<1e-13
    assert abs(local_sq - (g+e*((1-P)**2+P**2))/4)<1e-13
    Jy_e = np.zeros((4,4),dtype=complex)
    Jy_e[0,3],Jy_e[3,0] = -0.5j,0.5j
    s0,s1 = [at_pair(Jy_e,i) for i in (0,1)]
    assert abs(cross - (1-P)**2*expectation(psi,s0@s1)) < 1e-13
    assert abs(slope-2*(1-P)*expectation(psi,Jx))<1e-13
    assert abs(var-M*local_sq-M*(M-1)*cross+avg**2)<1e-13
    def mean(theta):
        ph = np.exp(-1j*theta*diag_H)
        return diag_read(output(ph[:,None]*rho0*ph.conj()[None,:]))@total
    d = 1e-5
    finite_slope = (mean(d)-mean(-d))/(2*d)
    assert abs(finite_slope-slope)<1e-9
    for name,val in [
        ('twist mu',2*h),('alignment angle about +x',x_angle),('tilt angle about +y',alpha),
        ('logical ground population before tilt',expectation(aligned,at_pair(ground,0))),
        ('logical ground population after tilt',g),('logical excited population after tilt',e),
        ('pre-tilt <Jx>',expectation(aligned,Jx)),('post-tilt <Jx>',expectation(psi,Jx)),
        ('post-tilt <Jz>',expectation(psi,Jz)),('physical outcome probability sum',sum(dist)),
        ('minimum of 64 physical outcome probabilities',min(dist)),
        ('sum of physical probability derivatives',sum(deriv)),
        ('Pr(any terminal odd flag)',np.sum(dist[np.any(score==0,axis=1)])),
        ('Pr(pair 1 silently decays twice)',hidden_prob),
        ('pair 1 square from silent double jumps',hidden_read@(score[:,0]**2)),
        ('mean of summed score',avg),('derivative from commutator',slope),
        ('derivative from central difference',finite_slope),
        ('single-pair square',local_sq),('distinct-pair product',cross),
        ('variance of summed score',var),('squared slope / variance / 6',slope**2/var/(2*M))]:
        emit(name,val)
    print('outcome ordering per pair: Y+, Y-, 01, 10')
    print('record,probability,derivative')
    for indices,w,dw in zip(product(range(4),repeat=M),dist,deriv):
        print(''.join(map(str,indices))+f',{w:.16g},{dw:.16g}')


if __name__ == '__main__':
    main()
