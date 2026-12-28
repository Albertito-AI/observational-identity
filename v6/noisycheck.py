"""Numerical checks for the noisy qubit theorem in Observational Identity VI.

Run python3 noisycheck.py or call test_noisy(). Requires NumPy and SciPy.
Small cases integrate rays on the sphere in the original tensor basis and
diagonalise each score matrix. Asymptotic tests use an independent binomial
representation and quadrature. Finite samples are diagnostics, not proofs.
"""
from itertools import product
from math import comb, pi, sqrt
import numpy as np
from scipy import integrate, special, stats


def _sym(length):
    """Real isometry from occupation basis to binary strings, including H_0."""
    return np.array([[int(sum(bits) == j) / sqrt(comb(length, j))
                      for j in range(length + 1)]
                     for bits in product((0, 1), repeat=length)])


def _tensor(mat, count):
    result = np.array([[1.]])
    for _ in range(count):
        result = np.kron(result, mat)
    return result


def _block(length, m, w):
    """Haar quadrature in phase and latitude on one spin block.

    The phase grid removes all nonconstant modes and leaves a polynomial
    in the squared first coordinate of degree at most length + m. The
    quadrature is therefore exact in exact arithmetic.
    """
    v = (1 - w) / 2
    inp, out = _sym(length), _sym(m)
    dim = (length + 1) * (m + 1)
    matrix = np.zeros((dim, dim), dtype=complex)
    returned = np.zeros((m + 1, m + 1), dtype=complex)
    grid = 2 * (length + m) + 3
    for y, weight in zip(*special.roots_legendre(length + m + 2)):
        z = (1 + y) / 2
        for k in range(grid):
            ray = np.array([sqrt(z), sqrt(1 - z) * np.exp(2j * pi * k / grid)])
            vec = np.outer(ray, ray.conj())
            rho = v * np.eye(2) + w * vec
            inp_t = inp.T @ _tensor(rho.T, length) @ inp
            target = out.T @ _tensor(vec.T, m) @ out
            measure = weight / (2 * grid)
            matrix += measure * np.kron(inp_t, target)
            # For north pole input, the measured ray law has this density.
            returned += measure * (length + 1) * (v + w * z)**length * target

    # Independent polynomial sum and Choi certificate for the optimum.
    top = sum(comb(length, s) * v**(length - s) * w**s / (s + m + 1)
              for s in range(length + 1))
    embedding = np.kron(inp.T, out.T) @ _sym(length + m)
    choi = (length + 1) * embedding @ embedding.T / (length + m + 1)
    shape = (length + 1, m + 1, length + 1, m + 1)
    np.testing.assert_allclose(choi.reshape(shape).trace(axis1=1, axis2=3),
                               np.eye(length + 1), atol=1e-11, rtol=0)
    np.testing.assert_allclose(np.linalg.eigvalsh(matrix)[-1], top,
                               atol=1e-11, rtol=0)
    np.testing.assert_allclose(matrix @ choi, top * choi, atol=1e-11, rtol=0)
    np.testing.assert_allclose(np.trace(matrix @ choi), returned[0, 0],
                               atol=1e-11, rtol=0)
    return (length + 1) * top, returned


def _finite(n, m, w):
    """Reassemble all unnormalised blocks and test the joint trace loss."""
    h, v = (1 + w) / 2, (1 - w) / 2
    score = 0.
    output = np.zeros((m + 1, m + 1), dtype=complex)
    for j in range(n // 2 + 1):
        mult = comb(n, j) - (comb(n, j - 1) if j else 0)
        factor = mult * (h * v)**j
        top, state = _block(n - 2 * j, m, w)
        score += factor * top
        output += factor * state
    np.testing.assert_allclose(np.trace(output), 1, atol=1e-11, rtol=0)
    target = np.zeros_like(output)
    target[0, 0] = 1
    for a in (1., .75):
        mixture = (1 - a) * target + a * output
        loss = np.linalg.norm(mixture - target, ord='nuc') / 2
        np.testing.assert_allclose(loss, a * (1 - score), atol=1e-11, rtol=0)
    return score


def _binomial_score(n, m, w):
    """Untruncated block sum and quadrature with a change near z=1.

    In the variable y = (K+m+1)(1-z), split the entire integration range
    into dyadic intervals to capture a narrow peak on large tests.
    """
    h, v = (1 + w) / 2, (1 - w) / 2
    j = np.arange(n // 2 + 1)
    length = n - 2 * j
    weights = stats.binom.pmf(j, n, v) * (length + 1.)**2 / (n - j + 1.)
    rate = n * w * w / h + m + 1

    def integrand(y):
        t = y / rate
        return (np.exp(m * np.log1p(-t)) *
                np.sum(weights * np.exp(length * np.log1p(-t * w / h))) / rate)

    points = 2. ** np.arange(0, np.ceil(np.log2(rate)))
    return integrate.quad(integrand, 0., rate, points=points, epsabs=1e-13,
                          epsrel=1e-11, limit=200)[0]


def _gaussian(c, m):
    """Critical score for fixed m, or the rescaled limit when m=None."""
    def integrand(y):
        ray = (1. if m is None else
               integrate.quad(lambda z: z**m * np.exp(-2*c*y*(1-z)), 0., 1.)[0])
        return 2 * y**2 * np.exp(-.5 * (y-c)**2) * ray / sqrt(2 * pi)
    return integrate.quad(integrand, 0., np.inf, epsabs=1e-11)[0]


def test_noisy():
    """Compare exact finite formulae and five numerical limiting regimes."""
    tests = 0
    for n, m, w in product(range(1, 5), range(1, 4), (0., .35, .9, 1.)):
        value = _finite(n, m, w)
        np.testing.assert_allclose(value, _binomial_score(n, m, w),
                                   atol=1e-11, rtol=0)
        tests += 1
    print(f'Noisy qubits: {tests} joint score, channel and trace checks passed')
    n, w = 40000, .5
    k = n * w**2 / ((1 + w) / 2)
    m = n // 2
    bounded = _binomial_score(n, m, w)
    small = k * (1 - _binomial_score(n, 1, w))
    large = (n*n + 1) * _binomial_score(n, n*n, w) / k
    np.testing.assert_allclose([bounded, small, large],
                               [1 / (1 + m/k), 1, 1], atol=2e-3, rtol=0)
    print(f'n={n}, w={w}: B(m=n/2)={bounded:.6f}, '
          f'K(1-B(m=1))={small:.6f}, (m+1)B/K(m=n^2)={large:.6f}')
    c = 1.
    fixed = _binomial_score(n, 1, c / sqrt(n))
    many = (n + 1) * _binomial_score(n, n, c / sqrt(n))
    limits = [_gaussian(c, 1), _gaussian(c, None)]
    np.testing.assert_allclose([fixed, many], limits, rtol=.02, atol=0)
    print(f'n={n}, sqrt(n)w=1: B(m=1)={fixed:.6f} vs {limits[0]:.6f}, '
          f'(m+1)B(m=n)={many:.6f} vs {limits[1]:.6f}')


if __name__ == '__main__':
    test_noisy()
