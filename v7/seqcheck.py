"""Deterministic checks for the two binary budgets in Observational Identity VII.

Run the file or call check_seq(). No sampling or hidden inputs. These small
trees test accounting and the adaptive rule, not global finite-mesh optimality.
"""
import math as m
from collections import defaultdict
import numpy as np
from scipy.special import ndtr


def cost(a):
    return a*m.tanh(a)


def size(b):
    l, u = 0., b+1.
    for _ in range(80):
        a = (u+l)/2
        if cost(a) > b:
            u = a
        else:
            l = a
    return (u+l)/2


def verify_mean(T, h):
    A = size(T)
    n = m.ceil(A/h)
    a = A/n
    for sign in (1,-1):
        p = (1+m.tanh(sign*a))/2
        mat = np.eye(2*n-1) - p*np.eye(2*n-1,k=1) - (1-p)*np.eye(2*n-1,k=-1)
        rhs = np.zeros((2*n-1,2))
        rhs[-1,0] = p
        rhs[:,1] = cost(a)
        prob, spent = np.linalg.solve(mat,rhs)[n-1]
        assert abs(prob-(1+m.tanh(sign*A))/2)<1e-11
        assert abs(spent-T)<1e-10
    assert m.erf(m.sqrt(T/2)) < m.tanh(A)


def finite_tree(T, k, adaptive):
    # h=1/k, so a strong and a weak reading have lattice widths k and 1.
    h = 1./k
    current = {(0,0):1.}
    depth = 0
    hit, tv, seen = [], [], 0
    while current:
        nex = defaultdict(float)
        for (j,ix),p in current.items():
            seen += 1
            left = T-(j*cost(h)+(depth-j)*cost(h*h))
            x = ix*h*h
            r = left+h*h
            wide = (not adaptive) or x*x < r*(1+r)
            a, width = (h,k) if wide else (h*h,1)
            last = cost(a) >= left-1e-14
            if last:
                a = size(max(0.,left))
            pp = (1+m.tanh(a))/2
            for d,prob in ((1,p*pp),(-1,p*(1-pp))):
                if last:
                    hit.append(prob)
                    tv.append(prob*max(0.,-m.expm1(-2*(x+d*a))))
                else:
                    nex[(j+int(wide),ix+d*width)] += prob
        depth += 1
        current = nex
    assert abs(m.fsum(hit)-1)<1e-11
    return m.fsum(tv), seen


def K(r,x):
    return m.exp(-.5*(r+x*x/r))/m.sqrt(2*m.pi*r)


def F(r,x):
    return m.exp(-x)*ndtr((x-r)/m.sqrt(r))+m.exp(x)*ndtr((-x-r)/m.sqrt(r))


def check_seq():
    for T in (.03,.2,.5,1.,2.,4.):
        for h in (.7,.3,.05,.02):
            verify_mean(T,h)
    print('Mean budget: 48 absorbing chains checked in both sign groups combined')
    errors = []
    for r in (.06,.25,.5,1.):
        for z in (0.,.5,1.8,2.4):
            x = z*m.sqrt(r)
            approx = []
            for a in (.03,.015):
                v = F(r+cost(a),x)-(F(r,x+a)+F(r,x-a))/(2*m.cosh(a))
                approx.append(6*v/a**4)
            ref = (1+1/r-x*x/r**2)*K(r,x)
            errors.append(abs((4*approx[1]-approx[0])/3-ref)/(1+abs(ref)))
    assert max(errors)<1e-4
    print('16 fourth-order limits at both signs of the correction verified within 1e-4 scaled error')
    T = .5
    print('h, full-strength schedule TV, sign-rule TV, adaptive tree nodes after aggregation')
    for k in (3,4,5,6):
        f,_ = finite_tree(T,k,False)
        a,N = finite_tree(T,k,True)
        assert max(a,f)<m.tanh(size(T))+1e-12
        print(f'{1/k:.6f} {f:.9f} {a:.9f} {N}')
    print('At budget .5, Gaussian baseline and adaptive coefficient:',
          '%.9f %.9f'%(m.erf(m.sqrt(T/2)),(2/3)*K(T,0)*m.exp(-.5)/m.sqrt(2*m.pi)))


if __name__ == '__main__':
    check_seq()
