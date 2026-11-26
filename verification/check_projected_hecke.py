"""
check_projected_hecke.py -- Theorem 1.4 (modulo 19), Proposition 7.4 (modulo 7) and their
prime-power corollaries.

For p in {7, 19} the filtered form B_p has coefficients P_p(n) a(n), a(n) = pbar(4n),
P_p(X) = X^((p+1)/2) + X.  The certificate is the vanishing of the projection onto n = 3 mod 8 of
B_p | T(Q^2) - mu_Q B_p through the integral-weight Sturm bound 16 (p+1)^2 of level 256.
We test *every* index n <= 16 (p+1)^2 with n = 3 mod 8 (not only the nontrivial ones), and we
also record what happens on the other residue classes mod 8 (diagnostic, not claimed).
"""
import numpy as np
import oplib as o

R = o.Report("projected Hecke relations modulo 19 and 7")


def run(p, table, label):
    m = (p + 1) // 2
    k = (p * (p + 2) - 1) // 2        # weight k + 1/2 = p(p+2)/2
    pb = o.load_pbar(p)
    sturm = 16 * (p + 1) ** 2
    Qmax = max(table)
    need = 4 * Qmax * Qmax * sturm
    R.check(len(pb) > need, f"p={p}: overpartition table reaches 4 Q^2 B = {need}")
    a = pb[0::4]                      # a(n) = pbar(4n)
    n = np.arange(len(a))
    P = (np.array([pow(int(x), m, p) for x in (n % p)]) + n) % p
    b = (P * a) % p                   # coefficients of B_p
    for Q, lam in table.items():
        mu = (Q * Q * lam) % p
        hb = o.hecke_half(b, Q, k, p, sturm)
        err = (hb - mu * b[: sturm + 1]) % p
        idx3 = [x for x in range(3, sturm + 1, 8)]
        nontriv = sum(1 for x in idx3 if o.legendre(x, p) == 1)
        R.check(all(err[x] == 0 for x in idx3),
                f"p={p}, Q={Q}: [q^n](B|T(Q^2) - {mu} B) = 0 for all n <= {sturm}, n = 3 mod 8 ({nontriv} nontrivial)")
        other = {r: sum(1 for x in range(r, sturm + 1, 8) if err[x]) for r in range(8) if r != 3}
        R.info(f"    off-class diagnostic (number of nonzero errors on n = r mod 8): {other}")
        # coefficient form of the relation
        Qi2, Qi3 = pow(Q * Q, -1, p), pow(Q ** 3, -1, p)
        lim = (len(a) - 1) // (Q * Q)
        ok = True
        for x in range(3, lim + 1, 8):
            if o.legendre(x, p) != 1:
                continue
            rhs = (lam - Qi2 * o.kronecker(-x, Q)) * a[x] - (Qi3 * a[x // (Q * Q)] if x % (Q * Q) == 0 else 0)
            if (a[Q * Q * x] - rhs) % p:
                ok = False
                break
        R.check(ok, f"    {label}: a(Q^2 n) = (lambda - Q^-2 (-n/Q)) a(n) - Q^-3 a(n/Q^2), n = 3 mod 8, (n/{p})=1, n <= {lim}")
    return a


# ---------------- modulo 19: Theorem 1.4
a19 = run(19, {13: 12, 17: 14}, "Thm 1.4")
p = 19
R.check((pow(13, -2, p), pow(13, -3, p), pow(17, -2, p), pow(17, -3, p)) == (9, 8, 5, 7), "13^-2, 13^-3, 17^-2, 17^-3 = 9, 8, 5, 7 mod 19")
ex = [x for x in range(3, (len(a19) - 1) // 289 + 1, 8) if o.legendre(x, 19) == 1 and o.legendre(x, 17) == -1]
R.check(all(a19[289 * x] == 0 for x in ex), f"Wei's mod-19 progression: pbar(4 * 17^2 m) = 0 when m = 3 mod 8, (m/19)=1, (m/17)=-1 ({len(ex)} cases)")
# Corollary (closed forms)
for Q, lam, chi, form, (r0, md) in [(13, 12, 1, lambda j: pow(3, j, p), (None, None)), (13, 12, -1, lambda j: (3 * pow(9, j, p) - 2 * pow(3, j, p)) % p, (6, 18)),
                                    (17, 14, 1, lambda j: pow(9, j, p), (None, None)), (17, 14, -1, lambda j: (13 * pow(9, j, p) + 7 * pow(5, j, p)) % p, (1, 9))]:
    u = [1, (lam - pow(Q * Q, -1, p) * chi) % p]
    for j in range(1, 400):
        u.append((lam * u[j] - pow(Q ** 3, -1, p) * u[j - 1]) % p)
    R.check(all(u[j] == form(j) for j in range(400)), f"Cor. 7.3: closed form for a(Q^(2j) m), Q={Q}, chi_Q={chi:+d}")
    if md:
        zs = [j for j in range(400) if u[j] == 0]
        R.check(zs == list(range(r0, 400, md)), f"    zeros exactly at j = {r0} mod {md}")

# ---------------- modulo 7: Proposition 7.3
tab7 = {3: 2, 5: 5, 11: 6, 13: 0, 17: 2, 19: 5, 23: 6, 29: 2, 31: 2}
a7 = run(7, tab7, "Prop 7.4")
mu = {Q: (Q * Q * l) % 7 for Q, l in tab7.items()}
R.check([mu[Q] for Q in tab7] == [4, 6, 5, 0, 4, 6, 3, 2, 4], "mu_Q = Q^2 lambda_Q matches Table 3")
for Q, cond in [(5, -1), (19, 1)]:
    ex = [x for x in range(3, (len(a7) - 1) // (Q ** 4) + 1, 8) if o.legendre(x, 7) == 1 and o.kronecker(x, Q) == cond]
    good = all(a7[Q * Q * x] == 0 for x in ex) and all(a7[Q ** 14 * x] == 0 for x in ex if Q ** 14 * x < len(a7))
    R.check(all(a7[Q * Q * x] == 0 for x in ex), f"Cor. 7.5: pbar(4 * {Q}^2 n) = 0 mod 7 for n = 3 mod 8, (n/7)=1, (n/{Q})={cond:+d} ({len(ex)} cases)")
u = [1, 0]
for j in range(1, 300):
    u.append((5 * u[j] - 6 * u[j - 1]) % 7)
R.check([j for j in range(300) if u[j] == 0] == list(range(1, 300, 6)) and all(u[j] == (3 * 2 ** j - 2 * 3 ** j) % 7 for j in range(300)),
        "Cor. 7.5: u_j = u_0 (3 2^j - 2 3^j) vanishes exactly for j = 1 mod 6")
sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
