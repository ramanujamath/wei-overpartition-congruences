"""
check_lift.py -- Sections 2 and 4 of the manuscript (Theorem 1.1 = Theorem 4.3).

  (a) exact identities between Theta, F, Y = Theta^4, T = Y - 16F = Theta(-q)^4 and the
      Eisenstein series E4, E6, the Serre derivatives (2.6)-(2.7), and the four-dissection
      sum pbar(4n) q^n = Theta^3 / T;
  (b) the polynomial recursion of Lemma 4.2, computed purely inside F_p[Y,F], and the
      divisibility V_p = (Y - 16F) W_p of Theorem 3.2, for p = 5, 7, ..., 23;
  (c) the q-expansion of Theta^3 W_p agrees with the filtered series
      sum (n^m + eps_p n) pbar(4n) q^n mod p far beyond the polynomial degree;
  (d) the explicit polynomial W_5.
"""
from fractions import Fraction as Fr
import numpy as np
import oplib as o

R = o.Report("polynomial lift (Sections 2 and 4)")
N = 200
Th = o.theta(N)
Thm = o.theta(N, -1)
F = o.Fser(N)
Y = o.pow_exact(Th, 4, N)
T = [Y[i] - 16 * F[i] for i in range(N + 1)]
R.check(T == o.pow_exact(Thm, 4, N), "T = Y - 16F equals Theta(-q)^4 (through q^200)")
# eta-product definitions
etaF = o.eta_product({4: 8, 2: -4}, N + 1)  # eta(4t)^8/eta(2t)^4 = q * prod
R.check([0] + etaF[:N] == F, "F = eta(4t)^8/eta(2t)^4 = sum_{n odd} sigma_1(n) q^n")
etaY = o.eta_product({2: 20, 1: -8, 4: -8}, N)
R.check(etaY == Y, "Theta^4 = eta(2t)^20 / (eta(t)^8 eta(4t)^8)")
etaT = o.eta_product({1: 8, 2: -4}, N)
R.check(etaT == T, "T = eta(t)^8 / eta(2t)^4")

E2 = o.eisenstein(2, N)
E4 = o.eisenstein(4, N)
E6 = o.eisenstein(6, N)
M = lambda a, b: o.mul_exact(a, b, N)
add = lambda *xs: [sum(t) for t in zip(*xs)]
sc = lambda c, a: [c * x for x in a]
YY, YF, FF = M(Y, Y), M(Y, F), M(F, F)
R.check(E4 == add(YY, sc(224, YF), sc(256, FF)), "E4 = Y^2 + 224 Y F + 256 F^2")
R.check(E6 == add(M(YY, Y), sc(-528, M(YY, F)), sc(-8448, M(Y, FF)), sc(4096, M(FF, F))),
        "E6 = Y^3 - 528 Y^2 F - 8448 Y F^2 + 4096 F^3")
D = lambda a: [n * a[n] for n in range(len(a))]
serre = lambda a, k: [x - Fr(k, 12) * y for x, y in zip(D(a), M(E2, a))]
R.check(serre(Y, 2) == [Fr(x, 6) for x in add(sc(-1, YY), sc(80, YF))], "delta_2 Y = (-Y^2 + 80 Y F)/6")
R.check(serre(F, 2) == [Fr(x, 6) for x in add(sc(5, YF), sc(-16, FF))], "delta_2 F = (5 Y F - 16 F^2)/6")
# rho_Theta = D Theta / Theta - E2/24 = (-Y + 80F)/24
lhs = [x - Fr(1, 24) * y for x, y in zip(D(Th), M(E2, Th))]
rhs = M(Th, [Fr(-Y[i] + 80 * F[i], 24) for i in range(N + 1)])
R.check(lhs == rhs, "D Theta - (E2/24) Theta = Theta (-Y + 80 F)/24")
J = M(Y, o.inv_exact(T, N))
R.check(D(J) == sc(16, M(F, J)), "D J = 16 F J for J = Y/T")
pb = o.overpartitions_exact(4 * N)
A = M(o.pow_exact(Th, 3, N), o.inv_exact(T, N))
R.check(A == [pb[4 * n] for n in range(N + 1)], "sum pbar(4n) q^n = Theta^3 / Theta(-q)^4 (through q^200)")
R.check(o.mul_exact(o.theta(4 * N, -1), pb, 4 * N) == [1] + [0] * (4 * N), "Theta(-q) * sum pbar(n) q^n = 1")

# ------------------------------------------------------------ polynomial algebra in F_p[Y,F]
# a homogeneous polynomial of degree d is the coefficient list c[j] of Y^{d-j} F^j.

def pmul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return out


def padd(a, b, p):
    n = max(len(a), len(b))
    a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b))
    return [(x + y) % p for x, y in zip(a, b)]


def pscale(c, a, p):
    return [(c * x) % p for x in a]


def delta(a, p):
    """Serre derivative of a homogeneous polynomial in Y, F: delta U = U_Y delta Y + U_F delta F."""
    d = len(a) - 1
    inv6 = pow(6, -1, p)
    dY = [(-inv6) % p, (80 * inv6) % p, 0]      # (-Y^2 + 80YF)/6
    dF = [0, (5 * inv6) % p, (-16 * inv6) % p]  # (5YF - 16F^2)/6
    if d == 0:
        return [0, 0]
    UY = [((d - j) * a[j]) % p for j in range(d)]          # coefficient of Y^{d-1-j} F^j
    UF = [((j + 1) * a[j + 1]) % p for j in range(d)]      # from Y^{d-j-1} F^{j+1}
    return padd(pmul(UY, dY, p), pmul(UF, dF, p), p)


def modform_to_poly(series, k, p):
    """Express a weight-k form on Gamma0(4) (given mod p) as a polynomial in Y, F by the
    triangular basis Y^{k/2-j} F^j = q^j + O(q^{j+1}); checks 30 extra coefficients."""
    d = k // 2
    L = d + 31
    Yp = o.powp(o.theta_p(L, p), 4, p, L)
    Fp = o.F_p(L, p)
    basis = [o.mulp(o.powp(Yp, d - j, p, L), o.powp(Fp, j, p, L), p, L) for j in range(d + 1)]
    s = np.array(series[: L + 1], dtype=np.int64) % p
    coeff = []
    r = s.copy()
    for j in range(d + 1):
        c = int(r[j]) * pow(int(basis[j][j]), -1, p) % p
        coeff.append(c)
        r = (r - c * basis[j]) % p
    return coeff, not r.any()


def eisen_poly(k, p):
    L = k // 2 + 31
    e = o.eisenstein_p(k, L, p)
    c, ok = modform_to_poly(e, k, p)
    assert ok
    return c


W5_paper = {(5, 3): 1, (4, 4): 4, (3, 5): 4, (1, 7): 2, (0, 8): 4}   # Y^a F^b : coefficient

for p in [5, 7, 11, 13, 17, 19, 23]:
    m = (p + 1) // 2
    eps = (-1) ** m
    h = m * m
    Em = eisen_poly(p - 1, p)          # E_{p-1}, degree (p-1)/2
    Ep = eisen_poly(p + 1, p)          # E_{p+1}, degree (p+1)/2
    inv24 = pow(24, -1, p)
    Y304F = [1, 304 % p]
    def S(U, k):
        t1 = pmul(Em, delta(U, p), p)
        t2 = pscale(inv24, padd(pmul(Em, pmul(Y304F, U, p), p), pscale(2 * k - 1, pmul(Ep, U, p), p), p), p)
        return padd(t1, t2, p)
    U = [1]
    Us = [U]
    for r in range(m):
        U = S(U, r * (p + 1))
        Us.append(U)
    Emm = [1]
    for _ in range(m):
        Emm = pmul(Emm, Em, p)
    V = padd(Us[m], pscale(eps, pmul(Emm, Us[1], p), p), p)
    R.check(len(V) - 1 == h, f"p={p}: V_p is homogeneous of degree m^2 = {h}")
    # value at (Y,F) = (16,1)
    val = sum(c * pow(16, h - j, p) for j, c in enumerate(V)) % p
    R.check(val == 0, f"p={p}: V_p(16,1) = 0 in F_p, so (Y - 16F) | V_p")
    # synthetic division by (Y - 16F): V = (Y-16F) W
    W = [0] * h
    rem = list(V)
    for j in range(h):
        W[j] = rem[j]
        rem[j] = 0
        rem[j + 1] = (rem[j + 1] + 16 * W[j]) % p
    R.check(rem[h] % p == 0, f"p={p}: exact division V_p = (Y-16F) W_p, deg W_p = {h - 1}")
    # q-expansion check: Theta^3 W_p versus the filtered overpartition series
    L = 6 * h + 200
    Yp = o.powp(o.theta_p(L, p), 4, p, L)
    Fp = o.F_p(L, p)
    Th3 = o.powp(o.theta_p(L, p), 3, p, L)
    Fpow = np.zeros(L + 1, dtype=np.int64); Fpow[0] = 1
    terms = np.zeros(L + 1, dtype=np.int64)
    Ypow = np.zeros(L + 1, dtype=np.int64); Ypow[0] = 1
    Ypows = [Ypow]
    for j in range(1, h):
        Ypows.append(o.mulp(Ypows[-1], Yp, p, L))
    Fpw = Fpow
    for j, c in enumerate(W):
        if c:
            terms = (terms + c * o.mulp(Ypows[h - 1 - j], Fpw, p, L)) % p
        Fpw = o.mulp(Fpw, Fp, p, L)
    B = o.mulp(Th3, terms, p, L)
    pbp = o.load_pbar(p) if p in (5, 7, 13, 17, 19, 23) else o.red(o.overpartitions_exact(4 * L), p)
    n = np.arange(L + 1)
    filt = np.array([(pow(int(k), m, p) + eps * int(k)) % p for k in n], dtype=np.int64)
    target = (filt * pbp[4 * n]) % p
    R.check(np.array_equal(B, target),
            f"p={p}: Theta^3 W_p = sum (n^{m} {'+' if eps > 0 else '-'} n) pbar(4n) q^n mod {p} through q^{L}")
    # support (Lemma 4.6): coefficients vanish unless (n/p) = eps
    supp = all(B[k] == 0 for k in range(L + 1) if o.legendre(k, p) != eps)
    R.check(supp, f"p={p}: Lemma 4.6: coefficients vanish unless (n/{p}) = {eps:+d} (and p does not divide n)")
    if p == 5:
        W5 = {(h - 1 - j, j): c for j, c in enumerate(W) if c}
        R.check(W5 == W5_paper, f"p=5: W_5 = Y^5F^3 + 4Y^4F^4 + 4Y^3F^5 + 2YF^7 + 4F^8 (computed {W5})")
    R.info(f"p={p}: weight of Theta^3 W_p = {Fr(3, 2) + 2 * (h - 1)} = p(p+2)/2 = {Fr(p * (p + 2), 2)}")

sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
