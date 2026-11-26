"""
check_cohen.py -- Theorems 1.3 and 1.5 (Sections 6 and 8): the Cohen--Eisenstein congruence
modulo 17 and the Cohen--Shimura congruence modulo 23, with their Hecke consequences.

All Cohen numbers H(r, N) are computed from generalized Bernoulli numbers (Cohen's formula),
independently of the theta-polynomial expressions they are compared with.
"""
from fractions import Fraction as Fr
import numpy as np
import oplib as o

R = o.Report("Cohen--Eisenstein congruences mod 17 and 23")

# ------------------------------------------------------------------ exact theta polynomials
NE = 520
Th = o.theta(NE)
F = o.Fser(NE)
Thp = {}
def thpow(e):
    if e not in Thp:
        Thp[e] = o.pow_exact(Th, e, NE)
    return Thp[e]
Fp_ = {0: [1] + [0] * NE}
def fpow(j):
    if j not in Fp_:
        Fp_[j] = o.mul_exact(fpow(j - 1), F, NE)
    return Fp_[j]
def Bj(j, w):   # F^j Theta^{w - 4j}
    return o.mul_exact(fpow(j), thpow(w - 4 * j), NE)
lin = lambda coeffs, w: [sum(c * Bj(j, w)[n] for j, c in enumerate(coeffs)) for n in range(NE + 1)]

# ------------------------------------------------------------------ modulo 17
p = 17
H15 = lin([Fr(-1, 12), Fr(5, 2), -20, Fr(56, 3)], 15)
NC = 80
cohen7 = [o.cohen_H(7, n) for n in range(NC + 1)]
R.check(H15[: NC + 1] == cohen7, f"Prop 6.1: H_15/2 = -Th^15/12 + 5/2 F Th^11 - 20 F^2 Th^7 + 56/3 F^3 Th^3 exactly, through q^{NC}")
R.check(cohen7[:5] == [Fr(-1, 12), 0, 0, Fr(-14, 3), Fr(-61, 2)], "first coefficients -1/12, 0, 0, -14/3, -61/2")
C17 = lin([1, 13, 13], 15)
K = lin([2, 4, 1, 4], 15)
diff = [(C17[n] - 2 * H15[n] - 2 * K[n]) for n in range(NE + 1)]
R.check(all(o.fmod(x, p) == 0 for x in diff), "C - 2 H_15/2 = 2K mod 17 (all coefficients through q^520)")
R.check(all(K[n] % p == 0 for n in range(3, NE + 1, 8)), "R_3 K = 0 mod 17: [q^n]K = 0 for n = 3 mod 8, n <= 520 (Sturm bound 256)")
pb17 = o.load_pbar(17)
Lc = 20000
th = o.theta_p(Lc, p)
Fp = o.F_p(Lc, p)
t11 = o.powp(th, 11, p, Lc); t4 = o.powp(th, 4, p, Lc)
t15 = o.mulp(t11, t4, p, Lc); t7 = o.mulp(o.powp(th, 3, p, Lc), t4, p, Lc)
Cp = (t15 + 13 * o.mulp(Fp, t11, p, Lc) + 13 * o.mulp(o.mulp(Fp, Fp, p, Lc), t7, p, Lc)) % p
sgn = np.array([1 if n % 2 == 0 else p - 1 for n in range(Lc + 1)])
R.check(np.array_equal(Cp, (sgn * pb17[17 * np.arange(Lc + 1)]) % p), f"Wei's extraction: [q^n]C = (-1)^n pbar(17n) mod 17, n <= {Lc}")
# Theorem 1.3, (1.3)
ok = all((pb17[17 * mm] + 2 * o.fmod(cohen7[mm] if mm <= NC else o.cohen_H(7, mm), p)) % p == 0
         for mm in range(3, 600, 8))
R.check(ok, "Theorem 1.3: pbar(17m) = -2 H(7,m) mod 17 for m = 3 mod 8, m < 600 (Cohen numbers from Bernoulli numbers)")
# (3) on a longer range using the exact polynomial expression of H_15/2 modulo 17
Hp = (o.red([Fr(-1, 12)], p)[0] * t15 + o.fmod(Fr(5, 2), p) * o.mulp(Fp, t11, p, Lc)
      + o.fmod(-20, p) * o.mulp(o.mulp(Fp, Fp, p, Lc), t7, p, Lc)
      + o.fmod(Fr(56, 3), p) * o.mulp(o.powp(Fp, 3, p, Lc), o.powp(th, 3, p, Lc), p, Lc)) % p
ok = all((pb17[17 * mm] + 2 * Hp[mm]) % p == 0 for mm in range(3, Lc + 1, 8))
R.check(ok, f"Theorem 1.3: pbar(17m) = -2 H(7,m) mod 17 for all m = 3 mod 8, m <= {Lc}")
# Hecke recurrence (4)
cnt = 0; bad = 0
for Q in o.odd_primes(3, 60):
    for mm in range(3, len(pb17) // (17 * Q * Q), 8):
        lhs = pb17[17 * Q * Q * mm]
        rhs = (1 + pow(Q, 13, p) - pow(Q, 6, p) * o.kronecker(-mm, Q)) * pb17[17 * mm]
        if mm % (Q * Q) == 0:
            rhs -= pow(Q, 13, p) * pb17[17 * mm // (Q * Q)]
        cnt += 1
        bad += (lhs - rhs) % p != 0
R.check(bad == 0, f"(1.4) Hecke recurrence for pbar(17 Q^2 m), all odd Q < 60 incl. Q = 17, m = 3 mod 8 ({cnt} cases)")
for Qr, s in [(11, 1), (12, -1)]:
    R.check((1 + pow(Qr, 13, p) - pow(Qr, 6, p) * s) % p == 0, f"1 + Q^13 - Q^6 * ({s:+d}) = 0 mod 17 for Q = {Qr} mod 17")
# Corollary 5.1 table: zero classes of u_j = pbar(17 Q^{2j} m)
def tower17(Q, s, J=400):
    tt, v = pow(Q, 13, p), pow(Q, 6, p)
    u = [1, (1 + tt - s * v) % p]
    for j in range(1, J):
        u.append(((1 + tt) * u[j] - tt * u[j - 1]) % p)
    return [j for j in range(J) if u[j] == 0]
for Q, leg, cls in [(11, -1, (1, 16)), (11, 1, (4, 16)), (29, -1, (1, 16)), (29, 1, (3, 16))]:
    s = o.kronecker(-1, Q) * leg     # (-m/Q) = (-1/Q)(m/Q)
    zs = tower17(Q, s)
    R.check(zs and all(j % cls[1] == cls[0] for j in zs) and len(zs) == len(range(cls[0], 400, cls[1])),
            f"Cor. 6.2: Q={Q}, (m/Q)={leg:+d}: pbar(17 Q^(2j) m) = 0 exactly for j = {cls[0]} mod {cls[1]}")
# numerical confirmation of a tower on the data
Q = 11
ex = [mm for mm in range(3, len(pb17) // (17 * Q ** 2), 8) if o.kronecker(-mm, Q) == 1]
R.check(all(pb17[17 * Q * Q * mm] == 0 for mm in ex), f"pbar(17 * 11^2 m) = 0 mod 17 when m = 3 mod 8, (-m/11) = 1 ({len(ex)} cases)")

# ------------------------------------------------------------------ modulo 23
p = 23
U = lin([1, -42, 588, -2912, 2496], 21)
S = lin([0, 1, -34, 336, -800, 512], 21)
R.check((S[0], S[1], U[0], U[1]) == (0, 1, 1, 0), "S(0)=0, s(1)=1, U(0)=1, U(1)=0")
R.check((S[4], S[9], S[25]) == (-56, 30969, -4330535), "s(4), s(9), s(25) = -56, 30969, -4330535")
R.check(all(S[n] == 0 and U[n] == 0 for n in range(NE + 1) if n % 4 in (2, 3)),
        f"Kohnen plus-space support: [q^n]U = [q^n]S = 0 for n = 2,3 mod 4, n <= {NE} (exact integers)")
# factorization P(x) = x(2x-1)(16x-1)(16x^2-16x+1)
poly = [0, 1, -34, 336, -800, 512]
fac = [0, 1]
for f_ in ([-1, 2], [-1, 16], [1, -16, 16]):
    out = [0] * (len(fac) + len(f_) - 1)
    for i, a in enumerate(fac):
        for j, b in enumerate(f_):
            out[i + j] += a * b
    fac = out
R.check(fac == poly, "Prop 8.1(i): S = Theta^21 P(F/Theta^4), P(x) = x(2x-1)(16x-1)(16x^2-16x+1)")
# Delta * E8
Ndelta = 600
tau = o.eta_product({1: 24}, Ndelta)
tau = [0] + tau[:Ndelta]
E8 = [1] + [480 * o.sigma(n, 7) for n in range(1, Ndelta + 1)]
a20 = o.mul_exact(tau, E8, Ndelta)
sh = [sum(d ** 9 * S[(n // d) ** 2] for d in o.divisors(n)) for n in range(1, 23)]
R.check(sh == a20[1:23], "Sh_1(S) = Delta E8 (plus-space index-one lift, divisor character 1), n <= 22")
R.check((a20[2], a20[3], a20[5]) == (456, 50652, -2377410), "a20(2), a20(3), a20(5) = 456, 50652, -2377410")
R.check(S[4] + 2 ** 9 * S[1] == 456 and S[4] != 456, "normalisation check: q^2-coefficient s(4) + 2^9 s(1) = 456, not s(4) = -56")
H21 = [Fr(174611, 6600) * U[n] - Fr(1, 132) * S[n] for n in range(NE + 1)]
NC = 60
R.check(H21[: NC + 1] == [o.cohen_H(10, n) for n in range(NC + 1)], f"Prop 8.1(iii): H_21/2 = 174611/6600 U - S/132 exactly, through q^{NC}")
R.check((o.fmod(Fr(174611, 6600), p), o.fmod(Fr(-1, 132), p)) == (5, 4), "H_21/2 = 5U + 4S mod 23")
C23 = lin([1, 9, 5, 14, 17, 20], 21)
R.check(all((C23[n] - 7 * U[n] + S[n]) % p == 0 for n in range(5, NE + 1, 8)),
        f"projection onto n = 5 mod 8 of C23 - (7U - S) vanishes mod 23, n <= {NE} (Sturm bound 352)")
pb23 = o.load_pbar(23)
R.check(all((C23[n] - (1 if n % 2 == 0 else -1) * int(pb23[23 * n])) % p == 0 for n in range(NE + 1)),
        f"Wei's extraction: [q^n]C23 = (-1)^n pbar(23n) mod 23, n <= {NE}")
# Theorem 1.5 (1.7) with Cohen numbers from Bernoulli numbers
ok = all((int(pb23[23 * mm]) - (-6 * o.fmod(o.cohen_H(10, mm), p) + 2 * S[mm])) % p == 0 for mm in range(5, 400, 8))
R.check(ok, "Theorem 1.5: pbar(23m) = -6 H(10,m) + 2 s(m) mod 23 for m = 5 mod 8, m < 400")
# longer range via mod-23 theta polynomials
Lc = len(pb23) // 23 - 1
th = o.theta_p(Lc, p); Fp = o.F_p(Lc, p)
basis = []
Fj = np.zeros(Lc + 1, dtype=np.int64); Fj[0] = 1
for j in range(6):
    basis.append(o.mulp(Fj, o.powp(th, 21 - 4 * j, p, Lc), p, Lc))
    Fj = o.mulp(Fj, Fp, p, Lc)
Sp = sum(c * basis[j] for j, c in enumerate([0, 1, -34, 336, -800, 512])) % p
Up = sum(c * basis[j] for j, c in enumerate([1, -42, 588, -2912, 2496])) % p
Hp = (5 * Up + 4 * Sp) % p
ok = all((pb23[23 * mm] + 6 * Hp[mm] - 2 * Sp[mm]) % p == 0 for mm in range(5, Lc + 1, 8))
R.check(ok, f"Theorem 1.5 (1.7) for all m = 5 mod 8, m <= {Lc}")
# (8) Hecke formula
cnt = bad = 0
for Q in o.odd_primes(3, 40):
    a = a20[Q] % p
    for mm in range(5, Lc // (Q * Q) + 1, 8):
        rhs = (a - pow(Q, 9, p) * o.kronecker(mm, Q)) * pb23[23 * mm] - 6 * (1 + pow(Q, 19, p) - a) * Hp[mm]
        if mm % (Q * Q) == 0:
            rhs -= pow(Q, 19, p) * pb23[23 * mm // (Q * Q)]
        cnt += 1
        bad += (pb23[23 * Q * Q * mm] - rhs) % p != 0
R.check(bad == 0, f"(1.8) Hecke formula modulo 23, all odd Q < 40 incl. Q = 23 ({cnt} cases)")
# scalar primes, via (80)
scal = [Q for Q in o.odd_primes(3, 500) if (a20[Q] - 1 - pow(Q, 19, p)) % p == 0]
R.check(scal == [5, 13, 17, 31, 97, 103, 139, 167, 173, 181, 313, 421, 449], f"odd Q <= 500 with a20(Q) = 1 + Q^19 mod 23: {scal}")
R.check([a20[Q] % p for Q in (5, 13, 17, 31, 181)] == [8, 3, 6, 5, 18] and [pow(Q, 9, p) for Q in (5, 13, 17, 31, 181)] == [11, 3, 7, 9, 5],
        "residue table a20(Q), Q^9 mod 23 for Q = 5, 13, 17, 31, 181")
# Wei's mod-23 conjecture via Q = 13
R.check((1 + pow(13, 19, p) - pow(13, 9, p)) % p == 0, "1 + 13^19 - 13^9 = 0 mod 23, so pbar(23*169 m) = 0 if (m/13) = 1")
ex = [mm for mm in range(5, Lc // 169 + 1, 8) if o.kronecker(mm, 13) == 1]
R.check(all(pb23[23 * 169 * mm] == 0 for mm in ex), f"pbar(23 * 13^2 m) = 0 mod 23 for m = 5 mod 8, (m/13) = 1 ({len(ex)} cases)")
# towers (Corollary 7.1)
def tower23(Q, s, J=600):
    b, c = pow(Q, 19, p), pow(Q, 9, p) * s
    u = [1, (1 + b - c) % p]
    for j in range(1, J):
        u.append(((1 + b) * u[j] - b * u[j - 1]) % p)
    # closed form (42)
    for j in range(J):
        assert u[j] == (1 + (b - c) * sum(pow(b, i, p) for i in range(j))) % p
    return [j for j in range(J) if u[j] == 0]
for Q, s, (r0, md) in [(13, 1, (1, 11)), (5, -1, (12, 22)), (5, 1, (15, 22)), (17, -1, (8, 22)), (17, 1, (16, 22)), (181, -1, (1, 22)), (181, 1, (15, 22))]:
    zs = tower23(Q, s)
    R.check(len(zs) > 0 and all(j % md == r0 for j in zs) and len(zs) == len(range(r0, 600, md)),
            f"Cor. 8.2: Q={Q}, (m/Q)={s:+d}: zeros exactly at j = {r0} mod {md}")
R.check(tower23(31, 1) == [] and tower23(31, -1) == [], "Q = 31: no automatic zeros")
sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
