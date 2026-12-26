#!/usr/bin/env python3
"""Offline exact checks for main.tex. Requires Python 3.8+, standard library only.

No discretization of a spectrum. The paper proves the spectral comparisons
analytically and distinguishes them from equality of trial quotients.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


# Sparse polynomials with integer or rational coefficients.
def monomial(*powers):
    return {powers: 1}


def coord(d, j):
    return monomial(*(int(i == j) for i in range(d)))


def lin(*terms):
    out = {}
    for scalar, poly in terms:
        for p, value in poly.items():
            out[p] = out.get(p, 0) + scalar * value
    return {p: v for p, v in out.items() if v}


def mul(left, right):
    out = {}
    for a, x in left.items():
        for b, y in right.items():
            power = tuple(i + j for i, j in zip(a, b))
            out[power] = out.get(power, 0) + x * y
    return {p: v for p, v in out.items() if v}


def deriv(poly, i):
    return {p[:i] + (p[i]-1,) + p[i+1:]: v*p[i]
            for p, v in poly.items() if p[i]}


def cube_integral(poly):
    value = F(0)
    for powers, c in poly.items():
        term = F(c)
        for j in powers:
            term /= j + 1
        value += term
    return value


def inner(p, q):
    return cube_integral(mul(p, q))


def bubble(k):
    # [x(1-x)y(1-y)]^k
    return {(k+i, k+j): (-1)**(i+j)*comb(k, i)*comb(k, j)
            for i, j in product(range(k+1), repeat=2)}


def project(p):
    # Used for bubbles symmetric about the two midlines.
    v = lin((1, p), (-cube_integral(p), monomial(0, 0)))
    assert all(inner(v, q) == 0 for q in (monomial(0, 0), coord(2, 0), coord(2, 1)))
    assert inner(v, v) == inner(p, p) - cube_integral(p)**2
    return v


def plate_tests():
    for sign in (-1, 1):
        sigma = F(sign*3, 5)
        # Extract sqrt(2/5) from the positive square root on Sym^2.
        t0, t1 = ((1, 2) if sign == 1 else (2, 1))
        beta = F(t1-t0, 2)
        for x, y, z in product(range(-2, 3), repeat=3):
            norm = x*x + 2*y*y + z*z
            tr = x + z
            assert tr*tr - norm == 2*(x*z-y*y)
            transformed = (t0*x+beta*tr)**2 + 2*(t0*y)**2 + (t0*z+beta*tr)**2
            assert F(2, 5)*transformed == (1-sigma)*norm + sigma*tr**2
        u = monomial(3, 0)
        tr_h = lin((1, deriv(deriv(u, 0), 0)), (1, deriv(deriv(u, 1), 1)))
        row_21 = lin((t0, deriv(deriv(u, 1), 0)))
        row_22 = lin((t0, deriv(deriv(u, 1), 1)), (beta, tr_h))
        curl = lin((1, deriv(row_22, 0)), (-1, deriv(row_21, 1)))
        assert curl == {(0, 0): 3*sign}
    u = bubble(2)
    v = project(u)
    assert inner(v, v)/inner(u, u) == F(51, 100)
    print("Plate: 250 Hessian tests, signed cubic curls, mass fraction 51/100")


def moment_screen():
    # Two unit masses. A = diag(1,1,c) in orthonormal tensor coordinates.
    points = [(1, 0), (0, 1), (2, 0), (0, 2)]
    negatives, ties = [], 0
    for c in range(1, 10):
        for pair in combinations(points, 2):
            q = [x**4+2*x*x*y*y+c*y**4 for x, y in pair]
            t = [x*x+y*y for x, y in pair]
            gap = sum(a*a for a in q)*sum(t)-sum(a*b for a, b in zip(q, t))*sum(q)
            if gap < 0:
                negatives.append((c, pair, gap))
            if gap == 0:
                ties += 1
                # Each surviving tie violates at least one instance of the quadratic-weight identity.
                residuals = []
                for h, k in ((1, 0), (0, 1), (1, 1)):
                    for a, b in ((1, 0), (0, 1), (1, 1)):
                        residuals.append(sum(
                            4*(h*x*(x*x+y*y)+k*y*(x*x+c*y*y))*(h*y-k*x)*(a*x+b*y)**2
                            for x, y in pair))
                assert any(residuals)
    assert len(negatives) == 5 and negatives[0] == (5, ((0, 1), (2, 0)), -44)
    assert ties == 3
    print("Moment test: 54 pairs with parameters, 5 negative, 3 ties rejected by quadratic tests")


def toggle(mask, j):
    return mask ^ (1 << j), (-1)**bin(mask & ((1 << j)-1)).count('1')


def clifford_tests():
    # Work on a single column at a time. No large dense matrices.
    columns = 0
    for n in range(1, 11):
        b = [(-1)**j*(j+1) for j in range(n)]
        for mask in range(1 << n):
            columns += 1
            square = {}
            for i in range(n):
                p, s = toggle(mask, i)
                assert toggle(p, i) == (mask, s)
                for j in range(n):
                    q, t = toggle(p, j)
                    if i != j:
                        r, a = toggle(mask, j)
                        z, v = toggle(r, i)
                        assert z == q and s*t == -a*v
                    square[q] = square.get(q, 0) + s*t*b[i]*b[j]
            assert {p: a for p, a in square.items() if a} == {mask: sum(x*x for x in b)}
    print("Clifford: N=1..10, all", columns, "basis columns")


def plate_root(vec):
    # b = (xi_1^2+xi_1 xi_2, 2 xi_1 xi_2+xi_2^2, 2 xi_2^2).
    # b(D) with D=-i grad. The coefficient map on the three Hessian
    # entries is invertible, and the quadratic energy is a sum of squares.
    result = [{} for _ in range(8)]
    energy = F(0)
    for mask, w in enumerate(vec):
        xx, xy, yy = (deriv(deriv(w, i), j) for i, j in ((0, 0), (0, 1), (1, 1)))
        rows = [lin((-1, xx), (-1, xy)), lin((-2, xy), (-1, yy)), lin((-2, yy))]
        for j, row in enumerate(rows):
            pos, sign = toggle(mask, j)
            result[pos] = lin((1, result[pos]), (sign, row))
            energy += inner(row, row)
    return result, energy


def vector_trial():
    # V is extended by zero. Its derivatives through order 3 vanish on
    # each edge, so U=PV is clamped. Only the empty-set component of V is used.
    V = bubble(4)
    v = project(V)
    U, energy_V = plate_root([V] + [{} for _ in range(7)])
    f, energy_U = plate_root(U)
    assert not any(f[1:])
    mass_U = sum(inner(u, u) for u in U)
    mass_v = inner(v, v)
    assert mass_U == energy_V == inner(v, f[0]) > 0
    assert energy_U == inner(f[0], f[0]) > 0
    assert energy_V/mass_v < energy_U/mass_U
    print("Anisotropic square trial: R(v) =", energy_V/mass_v, "< R(u) =", energy_U/mass_U)


def annulus_trial():
    # In R^2 let 1 < t = |x|^2 < 4. Drop the common factor pi from all
    # integrals. The potential has two different constants off the annulus.
    t, one = monomial(1), monomial(0)

    def value(poly, arg):
        return sum(v * arg**j for (j,), v in poly.items())

    def primitive(poly):
        return {(j+1,): F(v, j+1) for (j,), v in poly.items()}

    def integral(poly):
        anti = primitive(poly)
        return value(anti, 4) - value(anti, 1)

    def curvatures(poly):
        first = deriv(poly, 0)
        tangential = lin((2, first))
        radial = lin((1, tangential), (4, mul(t, deriv(first, 0))))
        return radial, tangential

    def minus_laplace(poly):
        r, s = curvatures(poly)
        return lin((-1, r), (-1, s))

    def energy(poly, sigma):
        r, s = curvatures(poly)
        tr = lin((1, r), (1, s))
        return integral(lin((1-sigma, mul(r, r)), (1-sigma, mul(s, s)),
                            (sigma, mul(tr, tr))))

    base = mul(lin((1, t), (-1, one)), lin((1, t), (-4, one)))
    raw = primitive(mul(mul(base, base), base))
    W = lin((1, raw), (-value(raw, 4), one))
    # W is continued by W(1) inside and by 0 outside. Its first three
    # radial derivatives vanish at both ends. Symmetry kills linear moments.
    assert value(W, 1) == F(2187, 140) and value(W, 4) == 0
    for _ in range(3):
        raw = deriv(raw, 0)
        assert value(raw, 1) == value(raw, 4) == 0
    v = lin((1, W), (-integral(W)/3, one))
    assert integral(v) == 0
    assert value(v, 1) == -value(v, 4) == F(2187, 280)
    u = minus_laplace(W)
    f = minus_laplace(u)
    for end in (1, 4):
        assert value(u, end) == value(deriv(u, 0), end) == 0
    mv, mu, mf = (integral(mul(a, a)) for a in (v, u, f))
    assert integral(mul(v, f)) == mu > 0
    assert mu/mv < mf/mu
    for sigma in (F(-3, 5), F(0), F(3, 5)):
        assert energy(v, sigma) == mu and energy(u, sigma) == mf
    print("Annulus: distinct exterior constants, R(v) =", mu/mv, "< R(u) =", mf/mu)


def homogeneous(d, total):
    if d == 1:
        yield (total,)
    else:
        for a in range(total+1):
            for tail in homogeneous(d-1, total-a):
                yield (a,) + tail


def multiplier_tests():
    # The formal variables are xi[0:d] and G[0:d] (the entries of grad Q).
    # Verify coefficient by coefficient that a linear combination of the quadratic-weight identity
    # has integrand (xi . G) C^2, before multiplication by |a_*|^2.
    total_euler = total_cert = 0
    for d in range(2, 6):
        x = [coord(2*d, i) for i in range(d)]
        g = [coord(2*d, d+i) for i in range(d)]
        for m in range(2, 7):
            # Basis check of Euler's identity on homogeneous symbols.
            count = 0
            for power in homogeneous(d, 2*m):
                q = monomial(*power)
                euler = lin(*[(1, mul(coord(d, i), deriv(q, i))) for i in range(d)])
                assert euler == {power: 2*m}
                count += 1
            assert count == comb(d+2*m-1, d-1)
            total_euler += count

            def residual(i, j, dirs, c):
                # h = sum(e_l for l in dirs), with i != j.
                fi, fj = mul(x[i], c), mul(x[j], c)
                di = lin(*[(1, deriv(fi, l)) for l in dirs])
                dj = lin(*[(1, deriv(fj, l)) for l in dirs])
                wronskian = lin((1, mul(di, fj)), (-1, mul(fi, dj)))
                skew = lin((int(i in dirs), x[j]), (-int(j in dirs), x[i]))
                assert wronskian == mul(skew, mul(c, c))
                return mul(lin(*[(1, g[l]) for l in dirs]), wronskian)

            h = monomial(0, m-2, *([0]*(2*d-2)))
            C, D = mul(x[1], h), mul(x[0], h)
            plus = residual(0, 1, (0,), lin((1, C), (1, D)))
            minus = residual(0, 1, (0,), lin((1, C), (-1, D)))
            diag = lin((F(1, 4), plus), (F(-1, 4), minus))
            assert diag == mul(mul(x[0], g[0]), mul(C, C))
            terms = [(d, diag)]
            for j in range(1, d):
                terms += [(1, residual(0, j, (0, j), C)),
                          (-1, residual(0, j, (0,), C)),
                          (-1, residual(0, j, (j,), C))]
            trace = lin(*[(1, mul(x[j], g[j])) for j in range(d)])
            assert lin(*terms) == mul(trace, mul(C, C))
            total_cert += 1
    print("Multiplier: exact formal-gradient identities for", total_cert,
          "(d,m) pairs and Euler on", total_euler, "monomials")


def gaussian(poly):
    # Integral against pi^(-1) exp(-|xi|^2) on the plane.
    value = F(0)
    for (i, j), coeff in poly.items():
        if i % 2 == j % 2 == 0:
            value += F(coeff*factorial(i)*factorial(j),
                       2**(i+j)*factorial(i//2)*factorial(j//2))
    return value


def fourier_brackets():
    # F_i = xi_i C (1+xi_1 + i xi_2^2) exp(-|xi|^2/2). Take the
    # real part by summing the two real amplitudes. No eigenfunction
    # assumption here, so the two sides of integration by parts can be nonzero.
    x, y = coord(2, 0), coord(2, 1)
    one = monomial(0, 0)
    Q = {(4, 0): 1, (3, 1): 2, (2, 2): 5, (1, 3): 4, (0, 4): 5}
    real, imag = lin((1, one), (1, x)), mul(y, y)
    mass = lin((1, mul(real, real)), (1, mul(imag, imag)))
    checks = nonzero = 0
    for a, b in ((1, 0), (0, 1), (1, 1), (2, -3)):
        def d_h(w):
            return lin((a, deriv(w, 0)), (b, deriv(w, 1)))

        def d_gauss(w):
            return lin((1, d_h(w)), (-1, mul(lin((a, x), (b, y)), w)))

        for C in (x, y, lin((1, x), (-1, y)), lin((1, x), (1, y))):
            lhs = F(0)
            for amp in (real, imag):
                f, g = mul(x, mul(C, amp)), mul(y, mul(C, amp))
                bracket = lin((1, mul(d_gauss(d_gauss(f)), g)),
                              (-1, mul(f, d_gauss(d_gauss(g)))))
                lhs += gaussian(mul(Q, bracket))
            skew = lin((a, y), (-b, x))
            rhs = -gaussian(mul(mul(d_h(Q), skew), mul(mul(C, C), mass)))
            assert lhs == rhs
            nonzero += int(lhs != 0)
            checks += 1
    assert nonzero > 0
    print("Fourier integration by parts:", checks, "Gaussian checks,", nonzero, "nonzero")


def dilation_tests():
    # On Fourier-side fields f exp(-|xi|^2/2), X=x.grad transforms to
    # -(2+xi.grad). Differentiate L*f as a product.
    x, y, one = coord(2, 0), coord(2, 1), monomial(0, 0)
    radius = lin((1, mul(x, x)), (1, mul(y, y)))

    def s(poly, L, ell):
        w = mul(L, poly)
        return lin((F(2+ell, 2)-2, w), (-1, mul(x, deriv(w, 0))),
                   (-1, mul(y, deriv(w, 1))), (1, mul(radius, w)))

    count = 0
    for m in range(2, 8):
        a, b = monomial(m, 0), monomial(0, m)
        c = lin((1, a), (-2, monomial(m-1, 1)), (1, b))
        for rows in ((a, b), (a, b, c)):
            Q = lin(*[(1, mul(t, t)) for t in rows])
            ell = 2*m-2
            for L in (monomial(ell, 0), monomial(m, m-2)):
                f = lin((1, one), (2, x), (-3, y), (1, mul(x, y)))
                g = lin((1, x), (3, mul(y, y)), (-1, a))
                sf, sg = s(f, L, ell), s(g, L, ell)
                comm = lin((1, mul(Q, sf)), (-1, s(mul(Q, f), L, ell)))
                assert comm == lin((2*m, mul(Q, mul(L, f))))
                assert gaussian(mul(f, sg)) == -gaussian(mul(sf, g))
                lhs = gaussian(mul(mul(Q, f), sf))
                rhs = m*gaussian(mul(mul(Q, L), mul(f, f)))
                assert lhs == rhs
                if L == monomial(ell, 0):
                    assert rhs > 0
                count += 1
    print("Dilation:", count, "commutators, skew pairings and Gaussian integrals")


def harmonic_tests():
    # Re and Im of (x+i*y)^m. Use ordinary derivatives, removing (-i)^m
    # on both sides. Check the radial Laplacian before taking its m-th power.
    def power(poly, n, d):
        p = monomial(*([0]*d))
        for _ in range(n):
            p = mul(p, poly)
        return p

    def apply_operator(symbol, poly):
        terms = []
        for powers, c in symbol.items():
            w = poly
            for axis, n in enumerate(powers):
                for _ in range(n):
                    w = deriv(w, axis)
            terms.append((c, w))
        return lin(*terms)

    count = 0
    for d in (2, 3):
        t = lin(*[(1, mul(coord(d, i), coord(d, i))) for i in range(d)])
        for m in range(2, 7):
            for parity in (0, 1):
                H = {(m-j, j)+(0,)*(d-2): (-1)**(j//2)*comb(m, j)
                     for j in range(parity, m+1, 2)}
                assert not apply_operator(t, H)
                for n in (m-1, m, m+1, m+3):
                    actual = apply_operator(H, power(t, n, d))
                    expected = {}
                    if n >= m:
                        scale = 2**m * factorial(n)//factorial(n-m)
                        expected = lin((scale, mul(H, power(t, n-m, d))))
                    assert actual == expected
                    j = n-m+1
                    left = apply_operator(t, mul(H, power(t, j, d)))
                    right = (lin((2*j*(2*j+d+2*m-2), mul(H, power(t, j-1, d))))
                             if j else {})
                    assert left == right
                    count += 1
    print("Harmonic differentiation and radial Laplacian:", count, "tests")


def kernel_and_cluster_tests():
    # Count the surviving monomials independently of the product formula.
    cases = 0
    for d in range(2, 5):
        for m in range(2, 6):
            top = d*(m-1)
            actual = [sum(all(i < m for i in alpha) for alpha in homogeneous(d, k))
                      for k in range(top+2)]
            base = {(i,): 1 for i in range(m)}
            series = monomial(0)
            for _ in range(d):
                series = mul(series, base)
            assert actual == [series.get((k,), 0) for k in range(top+2)]
            assert sum(actual) == m**d and actual[-1] == 0
            assert sum(actual[:m]) == comb(d+m-1, m-1)
            cases += 1
    # Admissible values of dim G under the bound of the multiplicity lemma.
    clusters = 0
    for r, a, q in product(range(2, 9), range(1, 7), range(1, 14)):
        c, s = a+q-1, 1 << r
        for p in range(max(0, q-r+1)+1):
            strict_slots = c-p
            assert strict_slots >= a-1+min(q, r-1)
            assert (s*strict_slots+s-1)//s == strict_slots
            clusters += 1
    print("Pure-power Hilbert series:", cases, "cases. Cluster counts:", clusters)


def angular_trials():
    # With t=|x|^2 and Y_j a unit spherical harmonic, coefficients below
    # multiply Y_j(x) (a solid harmonic). Remove the common phase (-i)^j.
    # Psi=(1-t)^(M+3m) in the ball, zero outside. Put Phi=(-Delta)^m Psi.
    # Then Y_(M+m)(D) Psi is the inverse potential in the angular test.
    t = monomial(1)

    def apply_laplacian_power(p, j, d, m):
        for _ in range(m):
            dp = deriv(p, 0)
            p = lin((-4, mul(t, deriv(dp, 0))), (-2*(d+2*j), dp))
        return p

    def radial_derivative(p, j):
        for _ in range(j):
            p = deriv(p, 0)
        return lin((2**j, p))

    def pairing(p, w, j, d):
        return sum(F(c)/(d+2*j+2*i) for (i,), c in mul(p, w).items())

    def check_jets(p, order):
        for _ in range(order):
            assert sum(p.values()) == 0
            p = deriv(p, 0)

    count = 0
    for d, m, step in product((2, 3, 5), (2, 3, 4), (0, 1, 3)):
        M = m+step
        degree = M+3*m
        psi = {(i,): (-1)**i*comb(degree, i) for i in range(degree+1)}
        phi = apply_laplacian_power(psi, 0, d, m)
        u = radial_derivative(phi, M)
        v = radial_derivative(psi, M+m)
        z = radial_derivative(phi, M+m)
        check_jets(phi, M+m)
        check_jets(u, m)
        check_jets(v, 2*m)
        assert apply_laplacian_power(v, M+m, d, m) == z
        mu, mv = pairing(u, u, M, d), pairing(v, v, M+m, d)
        qu = pairing(u, apply_laplacian_power(u, M, d, m), M, d)
        qv = pairing(v, z, M+m, d)
        assert qv == mu > 0 and mv > 0
        assert qu == pairing(z, z, M+m, d) > 0
        assert qv/mv < qu/mu
        count += 1
    print("Angular trials:", count, "radial polynomial pairs with clamped jets")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    plate_tests()
    moment_screen()
    clifford_tests()
    vector_trial()
    annulus_trial()
    multiplier_tests()
    fourier_brackets()
    dilation_tests()
    harmonic_tests()
    kernel_and_cluster_tests()
    angular_trials()
    print("PASS: finite exact checks only")
