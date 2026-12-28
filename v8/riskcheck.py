"""Numerical checks for rare overruns, simultaneous arbitrary charges and cycles."""
import math
import numpy as np
from scipy.stats import binom, nbinom


def clock(h, k, t1=.6, T=1.0, L=2):
    """Exact-state recursion to cap n, then solve the eventual decision using the geometric ticks."""
    b = h*math.tanh(h)
    n, m, p = math.floor(T/b), math.ceil(L/h), k*b/t1
    assert 0 < p <= 1
    r = (T+t1)/(2*t1)
    assert n*b >= t1*r
    over = binom.cdf(k-1, n, p)
    assert abs(over - nbinom.sf(n-k, k, p)) < 1.e-12
    assert over <= math.exp(-k*(r-1-math.log(r)))+1.e-12
    # Running sum in the interior of [-m,m]. Positive sign taken as true.
    w = 2*m-1
    plus = (1+math.tanh(h))/2
    P = np.diag(np.full(w-1, plus), 1) + np.diag(np.full(w-1, 1-plus), -1)
    gain = np.zeros(w)
    gain[-1] = plus
    initial = np.eye(w)[m-1]
    # A tail event requires no score exit and fewer than k ticks after n dates.
    score_tail = initial @ np.linalg.matrix_power(P, n) @ np.ones(w)
    tail = over*score_tail
    # Verify by the joint recursion for the two memories.
    state = np.zeros((k, w))
    state[0] = initial
    for _ in range(n):
        R = state@P
        state = (1-p)*R
        state[1:] += p*R[:-1]
    assert abs(state.sum()-tail) < 3.e-12
    # Solve for the eventual answer and time by ticks remaining.
    terminal = np.column_stack((np.heaviside(np.arange(1-m, m), .5), np.zeros(w)))
    one = np.column_stack((gain, np.ones(w)))
    resolvent = np.linalg.inv(np.eye(w)-(1-p)*P)
    for _ in range(k):
        terminal = resolvent@(one+p*P@terminal)
    yes, dates = initial @ terminal
    V, cost = 2*yes-1, b*dates
    assert 0 < V < 1 and 0 < cost <= t1+1.e-10
    assert V*math.atanh(V) < cost+1.e-10
    return V, cost, tail, over


def collision(seed, z):
    """Check the stopped two-copy inequalities using cyclic chains with random settings.

    Each state chooses zero or a common positive strength at random. The
    probability of paying is an integer multiple of 1/4. This makes all
    expected charges commensurable and permits deterministic summation.
    """
    rng = np.random.default_rng(seed)
    n = 10
    h = .25
    b = h*math.tanh(h)
    # States n and n+1 mean decision − and +.
    ticks = rng.integers(1, 5, n)
    paid = ticks[:, None]/4
    Z, N, A = np.zeros((3, n, n+2))
    for i in range(n):
        for arr in [Z, N, A]:
            # Local drift towards one of two terminals with backtracking.
            left = i-1 if i else n
            right = i+1 if i+1 < n else n+1
            if arr is A:
                bias = rng.uniform(.66, .96)
            elif arr is N:
                bias = rng.uniform(.04, .34)
            else:
                bias = .5
            arr[i, left], arr[i, right] = 1-bias, bias
            arr[i] *= .93
            arr[i, i] += .07
    def matrix(y):
        mix = (1+math.tanh(y*h))/2
        return (1-paid)*Z+paid*((1-mix)*N+mix*A)
    P = matrix(z)
    def answer(P):
        return np.r_[np.linalg.solve(np.eye(n)-P[:, :n], P[:, -1]), 0., 1.]
    f = answer(P)
    full = np.linalg.inv(np.eye(n)-P[:, :n])[n//2]
    delta = f[None, :]-f[:n, None]
    d = (P*abs(delta)).sum(axis=1)
    w = (P*delta**2).sum(axis=1)
    assert abs(full@w - f[n//2]*(1-f[n//2])) < 1.e-11
    derivative = full@((paid*(h/2/math.cosh(z*h)**2)*(A-N))@f)
    step = 1.e-5
    numeric = (answer(matrix(z+step))-answer(matrix(z-step)))[n//2]/(2*step)
    assert abs(derivative-numeric) < 1.e-8
    # Positive F tilt inside the interval of convergence.
    rate = .75
    while True:
        tilt = P + math.expm1(rate)*(P-(1-paid)*Z)
        if np.max(np.abs(np.linalg.eigvals(tilt[:, :n]))) < .998:
            break
        rate *= .95
    F = np.r_[np.linalg.solve(np.eye(n)-tilt[:, :n], tilt[:, n:].sum(axis=1)), 1., 1.]
    assert np.all(F >= 1)
    W, alpha = np.log(F), rate/b
    B = ticks*b/4
    L, R = 1, 1
    H = L/alpha+b
    # At each epoch sum the kept visit counts until expected spending
    # crosses the cut. The actual exit law also includes later departures.
    start = np.zeros(n+2)
    start[n//2] = 1
    pair = abs(f[:, None]-f[None, :])
    kept = np.zeros(n)
    for q in range(math.ceil(max(W)), 0, -1):
        interior = W[:n] > q-1
        I = np.flatnonzero(interior)
        fmat = np.linalg.inv(np.eye(len(I))-P[np.ix_(I, I)])
        counts = start[I] @ fmat
        end = start.copy()
        end[I] = 0.
        end += counts @ P[I]
        end[I] = 0.
        assert abs(end.sum()-1) < 1.e-11
        limit = math.ceil(4*L/rate)
        work = np.zeros((limit+4, n))
        work[0] = start[:n]
        for t in range(limit):
            for j in I:
                work[t+ticks[j]] += work[t, j]*P[j, :n]
        p = work[:limit].sum(axis=0)*interior*(W[:n] <= q+R)
        kept += p
        D = (end-start)@pair
        inc = end@pair@end-start@pair@start
        assert np.min(D[:n]-p*d) > -1.e-11
        first = (p*B)@D[:n]
        assert (p*p*B)@d <= first+1.e-11
        assert first <= H*inc+1.e-11
        start = end
    assert abs(start[-1]-f[n//2]) < 1.e-10
    assert (kept**2*B)@d <= (R+1)*H/2+1.e-10
    return math.ceil(max(W))


def run():
    h_grid = [.125, .1, .08, .0625]
    k_grid = [1, 3, 7, 12, 24, 32]
    for h in h_grid:
        for k in k_grid:
            result = clock(h, k)
            if h == .1 and k in (3, 12, 32):
                print(f'Clock h=.1 k={k} | variation, mean charge, tail, clock-only tail:',
                      ' '.join(f'{x:.9g}' for x in result))
    print(f'{len(h_grid)*len(k_grid)} clock designs, each checked by both survival factorisation and state recursion.')
    cuts = [collision(seed,z) for seed in range(16) for z in (-.8, -.2, .1, .7)]
    print(f'{len(cuts)} cyclic systems, {sum(cuts)} intervals checked for the weighted collision inequality.')


if __name__ == '__main__':
    run()
