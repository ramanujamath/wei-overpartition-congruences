"""
check_mod5.py -- Section 9: the characteristic-5 filter B_5 and Cohen's series of weight 35/2.

  * H_35/2 = sum_j c_j Theta^(35-4j) F^j with 5-integral c_j (exact, Cohen numbers from Bernoulli);
  * [q^n] B_5 = 2 (n^4 - n^2) H(17, n) mod 5  (i.e. E_4^6 B_5 = 4 P_5(C));
  * B_5 | T(Q^2) = (1+Q) B_5 mod 5 for odd Q != 5 (weight 35/2), and B_5 | T(25) = 0;
  * Theorem 1.6, the tower of Corollary 9.3, the Dou--Lin progressions;
  * the second eigenform Theta(-q)^3 with the same away-from-5 eigenvalues.
"""
from fractions import Fraction as Fr
import numpy as np
import oplib as o

R = o.Report("characteristic 5 (Section 9)")
p = 5
k = 17
pb = o.load_pbar(5)
a = pb[0::4]
nn = np.arange(len(a))
b = ((nn ** 3 - nn) % p * a) % p
R.check([int(x) for x in b[:13]] == [0, 0, 0, 1, 0, 0, 0, 3, 3, 0, 0, 0, 4], "B_5 = q^3 + 3q^7 + 3q^8 + 4q^12 + O(q^13) mod 5")

# exact Cohen identity in the basis Theta^(35-4j) F^j, j = 0..8
NE = 40
Th, F = o.theta(NE), o.Fser(NE)
basis = []
Fj = [1] + [0] * NE
for j in range(9):
    basis.append(o.mul_exact(Fj, o.pow_exact(Th, 35 - 4 * j, NE), NE))
    Fj = o.mul_exact(Fj, F, NE)
H17 = [o.cohen_H(17, n) for n in range(NE + 1)]
c = []
r = list(H17)
for j in range(9):
    cj = Fr(r[j]) / basis[j][j]
    c.append(cj)
    r = [x - cj * y for x, y in zip(r, basis[j])]
R.check(all(x == 0 for x in r), f"H_35/2 lies in span(Theta^(35-4j) F^j, 0<=j<=8): residual zero through q^{NE} (Sturm bound 9)")
R.check(all(x.denominator % 5 for x in c), "all nine basis coefficients are 5-integral")
R.check([o.fmod(x, 5) for x in c] == [2, 0, 0, 4, 1, 3, 0, 3, 1], f"their reductions are (2,0,0,4,1,3,0,3,1); exact values {[str(x) for x in c]}")
# C mod 5 to long range from the basis
L = 50000
th, Fp = o.theta_p(L, p), o.F_p(L, p)
Cp = np.zeros(L + 1, dtype=np.int64)
Fj = np.zeros(L + 1, dtype=np.int64); Fj[0] = 1
for j in range(9):
    cj = o.fmod(c[j], p)
    if cj:
        Cp = (Cp + cj * o.mulp(Fj, o.powp(th, 35 - 4 * j, p, L), p, L)) % p
    Fj = o.mulp(Fj, Fp, p, L)
R.check([int(x) for x in Cp[:22]] == [2, 0, 0, 4, 0, 0, 0, 2, 2, 0, 0, 0, 1, 0, 0, 2, 0, 0, 0, 0, 2, 0], "C = 2 + 4q^3 + 2q^7 + 2q^8 + q^12 + 2q^15 + 2q^20 + O(q^22) mod 5")
Rn = np.array([((x ** 4 - x ** 2) * pow(2, -1, 5)) % 5 for x in nn[: L + 1] % 5])
R.check(np.array_equal(b[: L + 1], (4 * Rn * Cp) % p), f"Prop 9.1: E4^6 B_5 = 4 P_5(C): [q^n]B_5 = 4 (n^4-n^2)/2 H(17,n) mod 5 for n <= {L}")
# Hecke eigenrelation
cnt = 0
ok = True
for Q in o.odd_primes(3, 97):
    if Q == 5:
        continue
    nmax = (len(b) - 1) // (Q * Q)
    hb = o.hecke_half(b, Q, k, p, nmax)
    ok &= np.array_equal(hb, ((1 + Q) * b[: nmax + 1]) % p)
    cnt += nmax + 1
R.check(ok, f"Theorem 9.2: B_5 | T(Q^2) = (1+Q) B_5 mod 5 for all odd Q < 100, Q != 5 ({cnt} coefficients)")
hb = o.hecke_half(b, 5, k, p, (len(b) - 1) // 25)
R.check(not hb.any(), "B_5 | T(25) = 0 mod 5 (Hecke annihilation at the characteristic)")
# Theorem 1.6 coefficient form and tower
ok = True
for Q in [3, 7, 11, 13, 17, 19, 23]:
    for x in range(1, (len(a) - 1) // (Q * Q) + 1):
        if o.legendre(x, 5) != -1:
            continue
        rhs = pow(Q * Q, -1, 5) * (1 + Q - o.kronecker(-x, Q)) * a[x] - (pow(Q ** 3, -1, 5) * a[x // (Q * Q)] if x % (Q * Q) == 0 else 0)
        ok &= (a[Q * Q * x] - rhs) % 5 == 0
R.check(ok, "Theorem 1.6 (all n with (n/5) = -1): a(Q^2 n) = Q^-2 (1+Q-(-n/Q)) a(n) - Q^-3 a(n/Q^2) mod 5")
u = [1, 0]
for j in range(1, 200):
    u.append((u[j] - 3 * u[j - 1]) % 5)
R.check(all(u[j] == (pow(4, j + 1, 5) + pow(2, j + 1, 5)) % 5 for j in range(200)) and [j for j in range(200) if u[j] == 0] == list(range(1, 200, 4)),
        "Cor. 9.3: u_j = 4^(j+1) + 2^(j+1) mod 5, zero exactly for j = 1 mod 4")
ex = [(Q, x) for Q in (3, 13, 23) for x in range(1, (len(a) - 1) // (Q ** 2) + 1)
      if o.legendre(x, 5) == -1 and x % Q and o.kronecker(-x, Q) == -1]
R.check(all(a[Q * Q * x] == 0 for Q, x in ex), f"pbar(4 Q^2 n) = 0 mod 5 for Q = 3, 13, 23 under the stated conditions ({len(ex)} cases)")
ex = [x for x in range(1, (len(a) - 1) // 3 ** 10 + 1) if o.legendre(x, 5) == -1 and x % 3 and o.kronecker(-x, 3) == -1]
R.check(all(a[3 ** 10 * x] == 0 for x in ex), f"pbar(4 * 3^10 n) = 0 mod 5 (t = 1 in Cor. 9.3) ({len(ex)} cases)")
# Dou--Lin progressions
R.check(all(pb[80 * t + r] == 0 for t in range((len(pb) - 80) // 80) for r in (8, 52, 68, 72)), "Dou--Lin: pbar(80t + r) = 0 mod 5, r = 8, 52, 68, 72")
# second eigenform Theta(-q)^3 (weight 3/2), equivalently E4^4 Theta(-q)^3
Lg = 20000
g = o.powp(o.theta_p(Lg, p, -1), 3, p, Lg)
ok = True
for Q in o.odd_primes(3, 47):
    if Q == 5:
        continue
    nmax = Lg // (Q * Q)
    ok &= np.array_equal(o.hecke_half(g, Q, 1, p, nmax), ((1 + Q) * g[: nmax + 1]) % p)
    ok &= np.array_equal(o.hecke_half(g, Q, 17, p, nmax), ((1 + Q) * g[: nmax + 1]) % p)
R.check(ok, "Theta(-q)^3 | T(Q^2) = (1+Q) Theta(-q)^3 mod 5 in weights 3/2 and 35/2 (odd Q < 47, Q != 5)")
R.check(int(g[0]) == 1 and int(b[0]) == 0 and int(b[3]) == 1, "Theta(-q)^3 and B_5 are linearly independent ([q^0], [q^3])")
w32 = o.hecke_half(g, 5, 1, p, 1)
w352 = o.hecke_half(g, 5, 17, p, 1)
R.check(int(g[1]) == 4 and int(g[25]) == 0 and int(w32[1]) == 4 and int(w352[1]) == 0,
        "at Q = 5 the weight-3/2 and weight-35/2 operators differ: [q](g|T(25)) = 4 resp. 0")
sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
