"""Finite checks of the meridian grid, phase rounding rule and Haar moments."""
from fractions import Fraction
from itertools import product
from math import comb, exp, factorial, pi, prod

import numpy as np


def grid(n, m):
    """Worst-ray score of the m-meridian grid. Not the unrestricted optimum."""
    if m == 1:
        return 0.0
    x = pi * ((np.arange(m) + .5 + m / 2) % m - m / 2) / m
    return float(np.mean(np.cos(x) ** (2 * n)))


def midpoint_checks():
    count = 0
    for m in range(1, 19):
        v = np.exp(-2j * pi * np.arange(m) / m)
        z = np.exp(2j * np.linspace(0.0, pi / m, 801))
        fidelity = np.abs((1 + z[:, None] * v) / 2) ** 2
        for n in range(1, 37):
            joint = np.mean(fidelity ** n, axis=1)
            expected = grid(n, m)
            assert abs(joint.min() - expected) < 8e-14
            assert abs(joint[400] - expected) < 8e-14
            if n < m:
                assert abs(expected - comb(2 * n, n) / 4 ** n) < 8e-14
            count += 1
    print(f'Meridian grid | {count} horizon and memory pairs, 801 equatorial samples apiece')
    print('n/M^2, M times grid score at M=512, limiting sum')
    for tau in (1 / 16, 1 / 4, 1.0, 2.0):
        m = 512
        n = round(tau * m ** 2)
        actual = m * grid(n, m)
        target = sum(exp(-pi ** 2 * tau * (j + 0.5) ** 2) for j in range(-64, 64))
        assert abs(actual - target) < 2.2e-5
        print(f'{tau:.4f} {actual:.8f} {target:.8f}')


def rounding_checks():
    rng = np.random.default_rng(1508)
    total = 0
    for d in range(2, 10):
        for k in (d, 2 * d, 4 * d, 8 * d):
            for i in range(64):
                y = rng.uniform(-k, k, d)
                if i % 4 == 0:
                    y = np.round(2 * y) / 2
                m = np.floor(y).astype(int)
                r = (-int(np.sum(m))) % d
                m[np.argsort(m - y)[:r]] += 1
                assert np.ptp(y - m) <= 1 + 1e-13
                label = (m - m[0]) % k
                assert np.sum(label) % d == 0 and label[0] == 0
                psi = np.sqrt(rng.dirichlet(np.ones(d))) * np.exp(1j * pi * y / k)
                out = np.exp(-2j * pi * label / k) * psi
                assert abs(np.vdot(np.conj(psi), out)) ** 2 >= np.cos(pi / k) ** 2 - 1e-13
                total += 1
    print(f'Phase rounding | {total} tests in dimensions 2 through 9, including ties')
    for d in range(2, 6):
        for k in (d, 2 * d, 3 * d):
            count = sum(sum(v) % d == 0 for v in product(range(k), repeat=d - 1))
            assert d * count == k ** (d - 1)
    print('Phase labels | 12 quotient sizes checked by enumeration')


def haar_checks():
    count = 0
    for d in range(2, 13):
        for n in range(1, 16):
            seq = [comb(2 * i, i) for i in range(n + 1)]
            current = [1] + [0] * n
            for _ in range(d):
                current = [sum(seq[j] * current[i - j] for j in range(i + 1))
                           for i in range(n + 1)]
            numerator = factorial(d - 1) * factorial(n) ** 2 * current[n]
            moment = Fraction(numerator, factorial(d + 2 * n - 1))
            expected = prod(Fraction(2 * j, 2 * j + d - 1) for j in range(1, n + 1))
            assert moment == expected
            count += 1
    print(f'Haar mean | {count} polynomial moments checked in exact rational arithmetic')


def run():
    midpoint_checks()
    rounding_checks()
    haar_checks()


if __name__ == '__main__':
    run()
