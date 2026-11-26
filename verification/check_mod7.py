"""
check_mod7.py -- Theorem 1.2 (Section 5): pbar(896n + t) = 0 mod 7 for t in {176, 688, 816}.

Recomputes every ingredient of the Radu--Sellers certificate exactly:
  * the square-class orbit P_{m,r}(t);
  * the six conditions defining Delta^* (Radu--Sellers, Lemma 2.4 / definition of Delta^*);
  * the cusp inequalities p_{m,r}(gamma_c) + p*_{r'}(gamma_c) >= 0 over the 8 cusps 1/c, c | 56;
  * the bound nu;
and then checks the 3 * (floor(nu) + 1) required coefficients from the overpartition table.
Also verifies the equivalent formulation  pbar(16m) = 0 when m = 3 mod 8 and (m/7) = 1.
"""
from fractions import Fraction as Fr
from math import gcd, floor
import numpy as np
import oplib as o

R = o.Report("mod 7 Radu--Sellers certificate (Theorem 1.2)")
m, M, N, t = 896, 2, 56, 176
r = {1: -2, 2: 1}            # overpartition generating function = eta(2t)/eta(t)^2
rp = {1: 1830, 2: -915, 7: -256, 14: 128}
divN = o.divisors(N)
kappa = gcd(m * m - 1, 24)
R.check(kappa == 3, "kappa = gcd(m^2 - 1, 24) = 3")

# square-class orbit: P_{m,r}(t) = { t' : t' = t s + (s-1)/24 * sum delta r_delta mod m, 0<=t'<m, s square mod 24m coprime to 6 }
sdr = sum(d * x for d, x in r.items())
R.check(sdr == 0, "sum delta r_delta = 0")
orbit = set()
squares = {(x * x) % (24 * m) for x in range(24 * m) if gcd(x, 6 * m) == 1}
for s in squares:
    if gcd(s, 6) != 1:
        continue
    tp = (t * s + Fr(s - 1, 24) * sdr) % m
    orbit.add(int(tp))
R.check(sorted(orbit) == [176, 688, 816], f"square-class orbit P_(896,r)(176) = {sorted(orbit)}")

# Delta^* conditions
cond1 = all(N % pp == 0 for pp in [2, 7])          # primes dividing m = 2^7 * 7
cond2 = all((m * N) % d == 0 for d in r if r[d])
c3 = kappa * N * sum(x * m * N // d for d, x in r.items())
c4 = kappa * N * sum(r.values())
g = gcd(kappa * (-24 * t - sdr), 24 * m)
c5 = (24 * m) // g
prod = 1
for d, x in r.items():
    prod *= d ** abs(x)
s_ = 0
j_ = prod
while j_ % 2 == 0:
    j_ //= 2; s_ += 1
cond6 = (kappa * N % 4 == 0 and (N * s_) % 8 == 0) or (s_ % 2 == 0 and (N * (1 - j_)) % 8 == 0)
R.check(cond1, "(i) every prime dividing m divides N")
R.check(cond2, "(ii) delta | mN whenever r_delta != 0")
R.check(c3 % 24 == 0, f"(iii) kappa N sum r_delta mN/delta = {c3} = 0 mod 24")
R.check(c4 % 8 == 0, f"(iv) kappa N sum r_delta = {c4} = 0 mod 8")
R.check(N % c5 == 0, f"(v) 24m / gcd(kappa(-24t - sum delta r_delta), 24m) = {c5} divides N")
R.check(cond6, f"(vi) m even: prod delta^|r_delta| = 2^{s_} * {j_}; 4 | kappa N = {kappa*N} and 8 | N s = {N*s_}")

# cusps of Gamma0(56): 1/c, c | 56, since phi(gcd(c, 56/c)) = 1 for all c
R.check(all(gcd(c, N // c) in (1, 2) for c in divN), "gcd(c, 56/c) in {1,2} for all c | 56, so {1/c} is a full set of cusps")

def p_mr(c):
    vals = []
    for lam in range(m):
        s = Fr(0)
        for d, x in r.items():
            s += x * Fr(gcd(d * (1 + kappa * lam * c), m * c) ** 2, d * m)
        vals.append(s / 24)
    return min(vals)

def p_star(c):
    return sum(Fr(x * gcd(d, c) ** 2, d) for d, x in rp.items()) / 24

table = []
allok = True
for c in divN:
    a, b = p_mr(c), p_star(c)
    table.append((c, a, b, a + b))
    allok &= (a + b >= 0)
for row in table:
    R.info(f"c={row[0]:>2}: p_mr = {row[1]}, p*_r' = {row[2]}, sum = {row[3]}")
R.check(allok, "all eight cusp inequalities p_mr + p*_r' >= 0 hold")
expected = {1: (-56, Fr(6277, 112)), 7: (Fr(-8, 7), Fr(19, 16))}
R.check(all((row[1], row[2]) == expected.get(row[0], (0, 0)) for row in table),
        "cusp values agree with Table 1 of the original manuscript")

idx = N
for pp in [2, 7]:
    idx = idx * (pp + 1) // pp
R.check(idx == 96, "[SL2(Z) : Gamma0(56)] = 96")
nu = Fr((sum(r.values()) + sum(rp.values())) * idx - sum(d * x for d, x in rp.items()), 24) - Fr(sdr, 24 * m) - Fr(t, m)
R.check(nu == Fr(3143) + Fr(45, 56), f"nu = {nu} = 3143 + 45/56")
nmax = floor(nu)

pb = o.load_pbar(7)
need = 896 * nmax + 816
R.check(len(pb) > need, f"overpartition table reaches index {need}")
zero = all(pb[896 * n + tt] == 0 for n in range(nmax + 1) for tt in (176, 688, 816))
R.check(zero, f"pbar(896n + t) = 0 mod 7 for all 0 <= n <= {nmax}, t in {{176, 688, 816}}  ({3 * (nmax + 1)} coefficients)")
# equivalent form
lim = len(pb) // 16
eq = all(pb[16 * mm] == 0 for mm in range(3, lim, 8) if o.legendre(mm, 7) == 1)
R.check(eq, f"pbar(16m) = 0 mod 7 for all m < {lim}, m = 3 mod 8, (m/7) = 1")
# consistency: 896n+t = 16m with m = 56n + t/16, t/16 in {11, 43, 51}; these are exactly the m = 3 mod 8 with (m/7)=1
R.check(sorted({(tt // 16) % 56 for tt in (176, 688, 816)}) ==
        sorted(x for x in range(56) if x % 8 == 3 and o.legendre(x, 7) == 1),
        "the classes t/16 mod 56 are exactly m = 3 mod 8 with (m/7) = 1")
sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
