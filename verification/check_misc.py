"""
check_misc.py -- remaining finite claims:
  * Kummer congruence L(1-k, chi_D) = (1 - chi_D(p)) L(0, chi_D) mod p for (p,k) = (13,97), (17,161)
    and p-integrality at the ramified discriminants -52, -68 (spot checks for Lemma 11.1);
  * multiplier invariance under rational translation (Lemma 3.1): conjugated matrices;
  * the obstruction tables (no polynomial twist P(D) or pair of extracted twists recovers B_p);
  * arithmetic of the comparison with the theta-raised forms of Ryan et al.;
  * the residue-class claim for Q = 12 mod 17 in Theorem 1.3;
  * elementary numerology (weights, uniform bounds).
"""
from fractions import Fraction as Fr
from math import gcd
import random
import numpy as np
import oplib as o

R = o.Report("miscellaneous finite claims")

# ---------------------------------------------------------------- Kummer congruence spot checks
for p, k in [(13, 97), (17, 161)]:
    ok = True
    for D in [-3, -4, -7, -8, -11, -15, -19, -20, -23, -24, -31]:
        lhs = o.fmod(o.L_neg(k, D), p)
        rhs = (1 - o.kronecker(D, p)) * o.fmod(o.L_neg(1, D), p) % p
        ok &= lhs == rhs
    R.check(ok, f"p={p}, k={k}: L(1-k,chi_D) = (1-chi_D(p)) L(0,chi_D) mod p for 11 fundamental D")
    Dr = -4 * p
    val = o.L_neg(k, Dr)
    R.check(val.denominator % p != 0, f"p={p}: L(1-k, chi_{Dr}) is p-integral (ramified case)")
    R.check(k % (p - 1) == 1 and (-o.bernoulli(2 * k) / (2 * k)).denominator % p != 0, f"p={p}: k = 1 mod p-1 and zeta(1-2k) is p-integral")

# ---------------------------------------------------------------- multiplier invariance
random.seed(1)
cnt = 0
ok = True
for (N, L) in [(4, 4), (4, 8)]:
    lev = N * L * L
    for _ in range(4000):
        v = random.randint(-50, 50)
        c = lev * v
        d = random.choice([x for x in range(-2001, 2002, 2) if gcd(x, c) == 1]) if c else random.choice([1, -1])
        if c == 0:
            continue
        for j in range(L):
            dp = d - N * L * j * v
            if gcd(dp, c) != 1:
                ok = False
            ok &= (dp - d) % N == 0 and dp % 4 == d % 4 and o.kronecker(c, d) == o.kronecker(c, dp)
            cnt += 1
R.check(ok, f"conjugation by translation j/L preserves d mod 4 and the Kronecker symbol (c/d) ({cnt} random cases)")

# ---------------------------------------------------------------- obstruction tables
pbars = {p: o.load_pbar(p) for p in (5, 7, 11, 13, 17, 19, 23)}
def pbar_mod(n, p):
    return int(pbars[p][n])
def bcoef(n, p):
    m = (p + 1) // 2
    return (pow(n, m, p) + (-1) ** m * n) * pbar_mod(4 * n, p) % p
tab = {5: (2, 7, 4), 7: (1, 22, 3), 11: (1, 12, 4), 13: (2, 15, 12), 17: (3, 20, 4), 19: (1, 20, 8), 23: (1, 24, 17)}
for p, (n, m_, D) in tab.items():
    cn, cm = pbar_mod(4 * p * n, p), pbar_mod(4 * p * m_, p)
    bn, bm = bcoef(n, p), bcoef(m_, p)
    R.check((bn * cm - bm * cn) % p == D, f"p={p}: Delta_p({n},{m_}) = {D} != 0, so B_p != P(D) (A|U(p))")
tab2 = {5: ((7, 12, 17), 3), 7: ((8, 15, 22), 4), 11: ((1, 12, 23), 7), 13: ((2, 15, 28), 1), 17: ((3, 20, 37), 6), 19: ((1, 20, 39), 16), 23: ((1, 24, 47), 12)}
for p, (ns, D) in tab2.items():
    f = lambda n: pbar_mod(n, p)
    M = [[f(4 * p * n), f(4 * p * p * n), bcoef(n, p)] for n in ns]
    R.check(o.det_p(M, p) == D, f"p={p}: det M_p for n = {ns} is {o.det_p(M, p)} != 0 (two extracted twists do not suffice)")

# ---------------------------------------------------------------- Ryan et al. comparison arithmetic
R.check(pow(2, 8, 13) * (1 + pow(2, 9, 13)) % 13 == 2 and 431 % 13 == 2, "p=13, Q=431: Q^8 (1 + Q^9) = 2 mod 13; 1 + Q = 3")
R.check(pow(10, 10, 17) * (1 + pow(10, 13, 17)) % 17 == 7 and 1999 % 17 == 10, "p=17, Q=1999: Q^10 (1 + Q^13) = 7 mod 17; 1 + Q = 11")
sol13 = [x for x in range(1, 13) if (pow(x, 8, 13) + pow(x, 5, 13) - 1 - x) % 13 == 0]
sol17 = [x for x in range(1, 17) if (pow(x, 10, 17) + pow(x, 7, 17) - 1 - x) % 17 == 0]
R.check(sol13 == [1, 5, 8, 12] and sol17 == [1, 16], f"coincidence sets x^(2r)+x^(2r-3) = 1+x: {sol13} (p=13), {sol17} (p=17)")
R.check(pbar_mod(26, 13) == 4 and pbar_mod(17, 17) == 8, "[q^2] g_13 = pbar(26) = 4 mod 13, [q] g_17 = pbar(17) = 8 mod 17")
R.check(pow(2, 4, 13) * 4 % 13 == 12, "[q^2] R_13 = 2^4 * 4 = 12 mod 13")
diffs = [Fr(p * (p + 2), 2) - Fr(p - 2, 2) for p in (5, 7, 11, 13, 17, 19)]
R.check(diffs == [16, 29, 67, 92, 154, 191] and [int(x) % (p - 1) == 0 for x, p in zip(diffs, (5, 7, 11, 13, 17, 19))] == [True] + [False] * 5,
        "weight differences 16, 29, 67, 92, 154, 191; only the first is divisible by p - 1")
# ---------------------------------------------------------------- Theorem 1.3, Q = 12 mod 17
pb17 = pbars[17]
for Q, s in [(29, -1), (11, 1), (113, 1)]:
    lim = (len(pb17) - 1) // (17 * Q * Q)
    exs = [m for m in range(3, lim + 1, 8) if o.kronecker(-m, Q) == s]
    R.check(all(pb17[17 * Q * Q * m] == 0 for m in exs), f"pbar(17 Q^2 m) = 0 mod 17 for Q = {Q} ({Q % 17} mod 17), (-m/Q) = {s:+d}, m = 3 mod 8 ({len(exs)} cases)")
# ---------------------------------------------------------------- numerology
for p in (13, 17):
    d = ((p + 1) // 2) ** 2 - 1
    R.check(6 * (2 * d + 1 + p * p) // 12 == {13: 133, 17: 225}[p], f"p={p}: Sturm bound for weight k_p + p^2 on Gamma0(4) is {6 * (2 * d + 1 + p * p) // 12}")
for p, B in [(7, 1024), (19, 6400)]:
    R.check(16 * (p + 1) ** 2 == B and (384 * (p * (p + 2) + 1) // 2) // 12 == B, f"p={p}: level-256 integral-weight Sturm bound 16(p+1)^2 = {B}")
R.check([(p, ((p + 1) // 2) ** 2 + 1) for p in (13, 17)] == [(13, 50), (17, 82)], "R_p = d_p + 2: 50 and 82, so N_p = 100 and 164")
sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
