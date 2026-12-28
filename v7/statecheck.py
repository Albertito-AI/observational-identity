"""Independent finite-graph checks for the two state-count arguments."""
import itertools
import math
import numpy as np


def signed_probability(t):
    return (1 + np.tanh(t))/2


def graph(next_pair, a, theta):
    n = len(a)
    f = np.zeros(n+2)
    f[-1] = 1
    mu = np.zeros(n+2)
    mu[0] = 1
    p = signed_probability(a*theta)
    for i, (l,r) in enumerate(next_pair):
        mu[l] += mu[i]*(1-p[i])
        mu[r] += mu[i]*p[i]
    d = np.zeros(n)
    der = 0.
    for i in range(n-1,-1,-1):
        l,r = next_pair[i]
        f[i] = (1-p[i])*f[l]+p[i]*f[r]
        d[i] = 2*p[i]*(1-p[i])*abs(f[l]-f[r])
        der += 2*a[i]*mu[i]*p[i]*(1-p[i])*(f[r]-f[l])
    assert abs(f[0]-mu[-1]) < 1.e-12
    arrival = mu[:n]
    assert (arrival*d**2).sum() <= .25+1e-12
    assert (arrival**2*d).sum() <= .5+1e-12
    assert abs(der) <= a.max()*n**(1/3)/2+1e-12
    return f[0], der


def check_states():
    rng = np.random.default_rng(5941)
    for n in range(1,41):
        for h in (.01,.08,.3,.75):
            a = h*rng.uniform(size=n)
            pairs = [rng.integers(i+1,n+2,size=2) for i in range(n)]
            lo = graph(pairs,a,-1.)[0]
            hi = graph(pairs,a,1.)[0]
            assert abs(hi-lo) <= h*n**(1/3)+1.e-12
            z = rng.uniform(-.9,.9)
            step = 1.e-5
            finite = (graph(pairs,a,z+step)[0]-graph(pairs,a,z-step)[0])/(2*step)
            assert abs(finite-graph(pairs,a,z)[1]) < 5.e-10
    print('160 acyclic controllers: variance, independent-traveller and derivative bounds checked')
    for n in range(1,6):
        for h in (.05,.2,.8):
            # Transition kernels for either observed sign, positive at every edge.
            k = rng.dirichlet(np.ones(n+2),size=(2,n))
            a = h*rng.uniform(size=n)
            ans = []
            for sign in (-1.,1.):
                p = signed_probability(sign*a[:,None])
                q = p*k[0]+(1-p)*k[1]
                answer = np.linalg.solve(np.eye(n)-q[:,:n],q[:,-1])[0]
                ans.append(answer)
                totals = [0.,0.]
                for edges in itertools.product(range(n+2),repeat=n):
                    dest = []
                    for src in range(n):
                        v = src
                        for _ in range(n):
                            if v>=n:
                                break
                            v = edges[v]
                        if v<n:
                            break
                        dest.append(v)
                    if len(dest)==n:
                        totals[dest[0]-n] += math.prod(q[i,j] for i,j in enumerate(edges))
                assert abs(answer-totals[1]/sum(totals)) < 1.e-12
            assert abs(ans[0]-ans[1]) <= math.tanh(n*h)+1.e-12
    print('15 pairs of absorbing chains: complete forest sums and variation bounds checked')


if __name__ == '__main__':
    check_states()
