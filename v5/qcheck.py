"""Small exact-target tests, using the unnormalised input-first Choi convention."""
from itertools import product
import numpy as np

def near(x, y):
    np.testing.assert_allclose(x, y, atol=1e-11, rtol=1e-11)

def project(v):
    return np.outer(v, np.conjugate(v))

def inspect(d):
    I = np.eye(d)
    W = np.eye(d*d).reshape(d,d,d,d).transpose(0,1,3,2).reshape(d*d,d*d)
    J0 = (np.eye(d*d)+W)/(d+1)
    M0 = J0/d
    omega = np.exp(2j*np.pi/3)
    weighted = [(project(v), 1/(d*(d+1))) for v in I]
    for powers in product(range(3), repeat=d-1):
        v = omega**np.array([0,*powers])/np.sqrt(d)
        weighted.append((project(v), d/((d+1)*3**(d-1))))
    near(sum(w*np.kron(P,P) for P,w in weighted), M0)
    if d==2:
        tet = [project([1,0])] + [project([1/np.sqrt(3),np.sqrt(2/3)*omega**k]) for k in range(3)]
        near(sum(np.kron(P,P) for P in tet)/4, M0)
        near([[np.trace(P@Q) for P in tet] for Q in tet], np.eye(4)*2/3+1/3)

    def tr2(X):
        return np.einsum('ikjk->ij',X.reshape(d,d,d,d))

    # Test a deliberately unbalanced prior on the same list.
    M = .8*M0 + .2*np.kron(*([weighted[-1][0]]*2))
    L = M-M0
    ell = tr2(L)
    H = L-(np.kron(ell,I)-np.kron(I,ell))/d
    near(tr2(H),0)
    beta = .25
    S = (1-beta)*M+beta*np.kron(I,tr2(M))/d
    near(np.trace(H@S), (1-beta)*np.linalg.norm(L)**2 + 2*beta*np.linalg.norm(ell)**2/d)
    t = 1/(2*(d+1))
    z = d*(d+1)*t*t
    for sign in [-1,1]:
        J = (1-z)*J0+z*np.eye(d*d)/d+sign*t*H/np.linalg.norm(H)
        near(tr2(J),I)
        assert np.linalg.eigvalsh(J)[0] >= -1e-11

    P = weighted[-1][0]
    for beta in [0,.25,1]:
        rho=(1-beta)*P+beta*I/d
        out=np.einsum('ijkl,ik->jl',J0.reshape(d,d,d,d),rho)
        near(out,(I+rho.T)/(d+1))
        loss=.5*sum(abs(np.linalg.eigvalsh(out-rho.T)))
        near(loss,(1-beta)*(d-1)/(d+1))
        if d==2:
            print(f'd={d} p=1 q=4 beta={beta:.2f} routed error={.75*loss:.8f}')
    print(f'd={d} rays={len(weighted)} design, Choi, tangent checks passed')

for d in range(2,7):
    inspect(d)
