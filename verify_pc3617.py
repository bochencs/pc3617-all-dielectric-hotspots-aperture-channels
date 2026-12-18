"""Offline checks for the algebra in the dielectric packing and channel proof.

Run with python3 -I -B verify_pc3617.py. No frequency-domain field solve is
attempted. The dimensional claims depend on the analysis in the manuscript.
"""
from fractions import Fraction as Q
from math import comb, factorial
from random import Random


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[1] * y[0] + x[0] * y[1]


def bar(x):
    return x[0], -x[1]


def imag_pair(x, y):
    return mul(x, bar(y))[1]


def test_current():
    """Complex rational coherent jets, with adversarially small radial weights."""
    rng = Random(3617)
    error_controls = 0
    for i in range(900):
        m = 4 * rng.randrange(1, 2000) ** 2
        t = Q(rng.randrange(1, 2000), 1 << rng.randrange(101))
        if i % 5 == 0:
            t = Q(2 * m, 3)  # equality in 5 |p|^2 >= (m+t)^2
        if i % 5 == 1:
            t = Q(m)
        if i % 5 == 2:
            t = 1 / t
        p = (m - t, t)
        # r*d/dr of f is p*f, so r^2*(f''+f'/r) is B*f.
        B = add(mul(p, p), (-2 * t, 2 * t))
        p2 = mul(p, bar(p))[0]
        q = p2 + 2 * m
        check(5 * p2 - (m + t) ** 2 == (2 * m - 3 * t) ** 2, "radial weight")
        check(imag_pair(B, p) == t * q > 0, "radial current")
        # A, A', A'' need not have a common complex phase.
        def jet():
            return tuple(Q(rng.randrange(-100, 101), rng.randrange(1, 11))
                         for _ in range(2))
        a, b, c = jet(), jet(), jet()
        lap = add(mul(B, a), c)
        direct = imag_pair(lap, mul(p, a))
        split = t * q * mul(a, bar(a))[0] + imag_pair(c, mul(p, a))
        check(direct == split, "coherent radial split")
        check(imag_pair(lap, b) == imag_pair(mul(B, a), b) + imag_pair(c, b),
              "coherent angular split")
        real_lap = add(mul(B, (a[0], 0)), (c[0], 0))
        check(imag_pair(real_lap, (b[0], 0)) == 2 * t * (m + 1 - t) * a[0] * b[0],
              "diagonal angular term")
        if direct != t * q * mul(a, bar(a))[0]:
            error_controls += 1
    check(error_controls > 800, "negative control failed to detect lost angular derivative")


def test_integral_scales():
    """Exact radial gamma moments and angular overlap in orthogonal sectors."""
    for h in range(2, 122, 2):
        m = h * h
        # F / (Gamma(m)/2) from |p|^2 = m^2 - 2 m t + 2 t^2.
        moment = m**2 - 2 * m * m + 2 * m * (m + 1)
        check(moment == m * (m + 2), "radial gamma moment")
        H = Q(comb(2 * h, h), 4**h)  # angular mean of cos^(2h)
        Hprev = Q(comb(2 * h - 2, h - 1), 4 ** (h - 1))
        check((Hprev - H) * (2 * h - 1) == H, "angular derivative integral")
        overlap = Q(comb(h, h // 2), 4**h)
        check(0 < overlap <= Q(1, 2**h), "angular overlap bound")
        check(h**2 * (Hprev - H) / H <= h, "diagonal angular error")
    # Outside the trigger radius, T = - integral_r^infinity W.
    # With t=r^2 remove the e^-t/2 factor, and check the tail polynomial
    # derivative symbolically, including the sign.
    for m in (4, 16, 36, 64, 100):
        W = [0] * (m - 1) + [m*m, -2*m, 2]
        T = [0] * (len(W) + 1)
        for j in reversed(range(len(W))):
            T[j] = (j+1)*T[j+1] - W[j]
        D = [(j+1)*T[j+1] - T[j] for j in range(len(W))]
        check(D == W and T[0] == -factorial(m-1)*m*(m+2), "tail transport")
        check([-x for x in D] != W, "negative control missed reversed transport")


def quarter(y, state):
    return state[1] / y, -y * state[0]


def test_transfer():
    """Matching layer, both polarizations, determinant and outgoing load."""
    for q in (Q(101, 100), Q(3, 2), Q(7, 3)):
        for b in (Q(9, 8), Q(5, 4)):
            s = 1 / b**2
            for y, d in ((q, 1 / b), (1 / q, b)):
                for initial in ((Q(1), Q(0)), (Q(0), Q(1))):
                    state = initial
                    for j in range(100):
                        expected = (initial[0] * (-y)**j, initial[1] / (-y)**j)
                        check(state == expected, "reciprocal gains")
                        a, p = quarter(d, state)
                        check((d*a, p/d) == (state[1], -state[0]), "exterior normalization")
                        state = quarter(Q(1), quarter(y, state))
            check(s != 1 and b*b*s == 1, "negative control needs non-unit exterior")
            check(quarter(1/b, (Q(1), Q(0))) != (0, -1), "matching without power units")
    rng = Random(562)
    for _ in range(300):
        # Product of two real unit-determinant shears.
        x, y = (Q(rng.randint(-2000, 2000), rng.randint(1, 40)) for _ in range(2))
        a, b, c, d = 1 + x*y, x, y, Q(1)
        alpha, beta = (d, -b), (-c, a)
        check(imag_pair(alpha, beta) == -1, "outgoing current")
        check(mul(beta, bar(beta))[0] == a*a + c*c > 0, "denominator")
        check(imag_pair(bar(alpha), bar(beta)) == 1, "negative control lost radiation sign")


def test_hankel():
    """Build |xi|^2 as a polynomial in 1/x and verify every coefficient."""
    for l in range(1, 61):
        coeff = [Q(factorial(l+j), 2**j * factorial(j) * factorial(l-j))
                 for j in range(l+1)]
        product = [Q(0)] * (2*l + 1)
        for j, u in enumerate(coeff):
            for k, v in enumerate(coeff):
                product[j+k] += u*v*(-1)**k
        check(all(x == 0 for x in product[1::2]), "odd Hankel term")
        even = [(-1)**j*x for j, x in enumerate(product[0::2])]
        check(even[0] == 1 and min(even) > 0, "Hankel monotonicity")
        for j in range(l):
            check(2*(j+1)*even[j+1] == (2*j+1)*(l*(l+1)-j*(j+1))*even[j],
                  "Hankel recurrence")
            check(coeff[l-j] * factorial(j) <= coeff[l], "reversed coefficient")


def check_channels():
    test_current()
    test_integral_scales()
    test_transfer()
    test_hankel()
    print("PASS channels: 900 complex jets, 60 sector sizes, 5 symbolic tails, "
          "2400 layer states, 300 loads, 60 Hankel polynomials and negative controls")


def check_modal_identities():
    """Exact derivatives of the two dielectric profiles and cutoff estimates."""
    from itertools import product
    if not __debug__:
        raise RuntimeError("The modal tests require assertions to be enabled.")

    def deriv(poly, axis):
        result = {}
        for m, value in poly.items():
            if m[axis]:
                key = list(m)
                key[axis] -= 1
                result[tuple(key)] = m[axis] * value
        return result

    def add(*polys):
        total = {}
        for p in polys:
            for k, v in p.items():
                total[k] = total.get(k, 0) + v
        return {k: v for k, v in total.items() if v}

    def profiles(g):
        hessian = [deriv(deriv(g, i), i) for i in range(3)]
        lap = add(*hessian)
        bare = {k: -2*c for k, c in hessian[2].items()}
        return lap, bare, add(lap, bare)

    xx, yy, zz = (2, 0, 0), (0, 2, 0), (0, 0, 2)
    shell = {xx: Q(1, 4), yy: Q(1, 4), zz: -Q(1, 2)}
    assert profiles(shell) == ({}, {(0, 0, 0): 2}, {(0, 0, 0): 2})
    profile = {(2, 0, 2): 1, (0, 2, 2): 1, (0, 0, 4): 1}
    lap, bare, energy = profiles(profile)
    assert lap == {xx: 2, yy: 2, zz: 16}
    assert bare == {xx: -4, yy: -4, zz: -24}
    assert energy == {xx: -2, yy: -2, zz: -8}

    # Corrupt the axial term. The weighted variation now grows on the axis.
    assert profiles({**profile, (0, 0, 4): 0})[2][zz] > 0
    assert profiles({**shell, zz: Q(1, 2)})[0] != {}

    # Saturate all five inequalities in the cutoff iteration at distinct scales.
    for ell, coeff in product(range(2, 258), [1, 3, 17, 103]):
        q = Q(coeff, ell)
        cap = Q(coeff)**4
        val = Q(ell)**4
        for _ in range(5):
            val = cap + q*val
        assert val == cap*(1 + 2*q + q*q + q**3 + q**4)
        assert val > cap*sum(q**j for j in range(5))

    # The first inverse-radius Riccati coefficient and the first correction
    # to the sphere-pole equation. P_out = 1 + i*a/x + O(x^-2).
    for ell, n in product(range(1, 97), [Q(101,100), Q(5,4), Q(2)]):
        a = Q(ell*(ell+1), 2)
        # From the two products in the transmission determinant, after the
        # incoming/outgoing constant phase and leading coefficient are removed.
        plus = (n*(a+a/n) - (a+a/n))/(n-1)
        minus = (n*(a-a/n) + (a-a/n))/(n+1)
        assert minus - plus == -ell*(ell+1)/n
        assert minus - plus != -ell*(ell+1)*n
    print("Modal checks passed: shell and peak polynomials, 1024 cutoff chains,"
          " 288 pole expansions and negative controls.")



if __name__ == "__main__":
    check_channels()
    check_modal_identities()
