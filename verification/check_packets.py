"""
check_packets.py -- Sections 10-12 and 14: the Hecke packets in characteristics 13 and 17.

Everything is rebuilt from the q-expansions of Theta and F and from the overpartition table:
  * the basis G_j = Theta^3 Y^(d-j) F^j of M_{k+1/2}(Gamma0(4)) mod p, and the coordinates of B_p;
  * the matrices of T(9), T(25), U(4) (Sturm-checked) and of the Fricke involution W_4;
  * minimal polynomials of B_p under T(9), T(25); the spectral components e_{p,lambda};
  * the rank certificates for the support-constrained eigenspaces and the two-operator
    (U_4, W_4) certificate;
  * the simultaneous eigenvalues alpha_{p,lambda}(Q) for every odd prime Q <= 131, the period
    table, and the uniform period p(p^2-1);
  * the Hurwitz class-number identification of e_{p,4};
  * the cusp factor Theta^3 F^2 (Y - 16F) of every component;
  * the Shimura images Sh_2(e_{13,lambda}) = D^12 G_lambda and Sh_5(e_{17,5}) = G_34, the
    eigenvalue formulas, the filtration-34 argument and the separation determinants;
  * the obstruction for the theta-raised forms of Ryan et al. (computed from pbar(pn) alone).
"""
import numpy as np
from fractions import Fraction as Fr
import oplib as o

R = o.Report("Hecke packets in characteristics 13 and 17")
LAM = {13: [1, 2, 4], 17: [0, 3, 4, 5]}
TSH = {13: 2, 17: 5}
NSH = {13: 65, 17: 91}            # Shimura comparisons through q^NSH
PERIODS = {13: dict(zip([3, 5, 7, 11, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131],
                        [42, 168, 24, 168, 84, 168, 12, 84, 168, 168, 168, 84, 168, 364, 168, 84, 168, 168, 56, 1092, 56, 168, 168, 1092, 364, 42, 4, 546, 12, 182])),
           17: dict(zip([3, 5, 7, 11, 13, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131],
                        [96, 288, 288, 96, 144, 144, 288, 96, 288, 288, 16, 144, 16, 144, 48, 288, 612, 288, 288, 288, 2448, 816, 288, 144, 272, 288, 16, 288, 16, 16]))}
RESULTS = {}


def basis_series(p, d, L):
    th = o.theta_p(L, p)
    Y = o.powp(th, 4, p, L)
    F = o.F_p(L, p)
    th3 = o.powp(th, 3, p, L)
    Yp = [np.zeros(L + 1, dtype=np.int64)]; Yp[0][0] = 1
    Fp = [np.zeros(L + 1, dtype=np.int64)]; Fp[0][0] = 1
    for _ in range(d):
        Yp.append(o.mulp(Yp[-1], Y, p, L)); Fp.append(o.mulp(Fp[-1], F, p, L))
    G = np.zeros((d + 1, L + 1), dtype=np.int64)
    for j in range(d + 1):
        G[j] = o.mulp(th3, o.mulp(Yp[d - j], Fp[j], p, L), p, L)
    return G


def coords(series, G, p):
    """Triangular solve: series = sum c_j G_j using coefficients 0..d; returns (c, residual-ok at d+1)."""
    d = G.shape[0] - 1
    s = np.array(series[: d + 2], dtype=np.int64) % p
    c = np.zeros(d + 1, dtype=np.int64)
    for j in range(d + 1):
        c[j] = s[j] * pow(int(G[j, j]), -1, p) % p
        s = (s - c[j] * G[j, : d + 2]) % p
    return c, s[d + 1] == 0


def shimura(e, t, kk, p, nmax):
    """Full-space Shimura lift of index t: sum_n sum_{d|n} chi(d) d^(kk-1) e(t n^2/d^2) q^n,
    chi(d) = ((-1)^kk t / d) * chi_0^(4)(d) (zero at even d)."""
    D = (-1) ** kk * t
    out = np.zeros(nmax + 1, dtype=np.int64)
    for n in range(1, nmax + 1):
        s = 0
        for dd in o.divisors(n):
            if dd % 2 == 0:
                continue
            ch = o.kronecker(D, dd)
            if ch:
                s += ch * pow(dd, kk - 1, p) * int(e[t * (n // dd) ** 2])
        out[n] = s % p
    return out


def level2_forms(p, L):
    E2 = o.E2_p(L, p)
    E2_2 = np.zeros(L + 1, dtype=np.int64); E2_2[0::2] = E2[: L // 2 + 1]
    A2 = (2 * E2_2 - E2) % p
    E4 = o.eisenstein_p(4, L, p)
    eta1 = o.euler_p(L, p); eta2 = o.euler_p(L, p, 2)
    D2 = np.zeros(L + 1, dtype=np.int64)
    D2[1:] = o.mulp(o.powp(eta1, 8, p, L), o.powp(eta2, 8, p, L), p, L)[:L]    # q prod (1-q^n)^8 (1-q^2n)^8
    return A2, E4, D2


def level2_basis(A2, E4, w, p, L):
    """Triangular basis A2^(w/2-2j) (E4 - A2^2)^j of M_w(Gamma0(2)) mod p."""
    X = (E4 - o.mulp(A2, A2, p, L)) % p
    out = []
    for j in range(w // 4 + 1):
        out.append(o.mulp(o.powp(A2, w // 2 - 2 * j, p, L), o.powp(X, j, p, L), p, L))
    return np.array(out)


def tri_fit(series, Bs, p):
    """coefficients in a triangular basis Bs (Bs[j] = c q^j + ...)."""
    s = np.array(series[: Bs.shape[0]], dtype=np.int64) % p
    c = np.zeros(Bs.shape[0], dtype=np.int64)
    for j in range(Bs.shape[0]):
        c[j] = s[j] * pow(int(Bs[j, j]), -1, p) % p
        s = (s - c[j] * Bs[j, : Bs.shape[0]]) % p
    return (c @ Bs) % p


for p in (13, 17):
    m = (p + 1) // 2
    d = m * m - 1
    k = 2 * d + 1
    eps = (-1) ** m
    t = TSH[p]
    R.info(f"---------------- p = {p}: d = {d}, k = {k}, weight {k}+1/2")
    Lsh = t * NSH[p] ** 2
    L = max(Lsh, 25 * (d + 2), 4 * (d + 2)) + 10
    G = basis_series(p, d, L)
    R.check(all(G[j, j] == 1 and not G[j, :j].any() for j in range(d + 1)), f"G_j = q^j + O(q^(j+1)), 0 <= j <= {d}")
    pb = o.load_pbar(p)
    a = pb[0::4]
    nn = np.arange(len(a))
    filt = (np.array([pow(int(x), m, p) for x in nn % p]) + eps * nn) % p
    b = (filt * a) % p
    vB, ok = coords(b, G, p)
    R.check(ok, f"B_{p} lies in span(G_j) (coefficient d+1 = {d + 1} matches: Sturm)")
    Bser = (vB @ G) % p
    R.check(np.array_equal(Bser, b[: L + 1]), f"B_{p} = sum c_j G_j through q^{L} (beyond Sturm bound)")

    def hecke_matrix(Q):
        Mx = np.zeros((d + 1, d + 1), dtype=np.int64)
        allok = True
        for j in range(d + 1):
            h = o.hecke_half(G[j], Q, k, p, d + 1)
            c, ok = coords(h, G, p)
            Mx[:, j] = c
            allok &= ok
        return Mx, allok

    T9, ok9 = hecke_matrix(3)
    R.check(ok9, "matrix of T(9) on span(G_j): every column Sturm-checked at q^(d+1)")
    T25, ok25 = hecke_matrix(5)
    R.check(ok25, "matrix of T(25) on span(G_j): Sturm-checked")

    def minpoly(Mx, v):
        vecs = [v % p]
        while True:
            w = (Mx @ vecs[-1]) % p
            A = np.array(vecs).T
            sol = o.solve_p(A, w, p)
            if sol is not None:
                return [int((-x) % p) for x in sol] + [1], len(vecs)   # monic: X^r - sum sol_i X^i
            vecs.append(w)

    def roots_of(poly):
        return sorted(x for x in range(p) if sum(c * pow(x, i, p) for i, c in enumerate(poly)) % p == 0)

    mp3, deg3 = minpoly(T9, vB)
    mp5, deg5 = minpoly(T25, vB)
    exp3 = {13: [1, 2, 4], 17: [0, 3, 4, 5]}[p]
    exp5 = {13: sorted([6, (-3) % 13, (-4) % 13]), 17: sorted([8, 6, (-2) % 17, (-7) % 17])}[p]
    R.check(deg3 == len(exp3) and roots_of(mp3) == exp3, f"minimal polynomial of B_{p} under T(9) has degree {deg3}, simple roots {roots_of(mp3)}")
    R.check(deg5 == len(exp5) and roots_of(mp5) == exp5, f"minimal polynomial of B_{p} under T(25) has degree {deg5}, simple roots {roots_of(mp5)}")
    # spectral components
    I = np.eye(d + 1, dtype=np.int64)
    comps = {}
    for lam in LAM[p]:
        v = vB.copy()
        for mu in LAM[p]:
            if mu != lam:
                v = ((T9 - mu * I) @ v) % p * pow(lam - mu, -1, p) % p
        comps[lam] = v
        R.check(v.any() and np.array_equal((T9 @ v) % p, (lam * v) % p), f"e_({p},{lam}) is a nonzero T(9)-eigenvector with eigenvalue {lam}")
    R.check(np.array_equal(sum(comps.values()) % p, vB), f"B_{p} = sum_lambda e_({p},lambda)")
    eser = {lam: (comps[lam] @ G) % p for lam in LAM[p]}
    R.check(all(all(eser[l][n] == 0 for n in range(L + 1) if o.legendre(n, p) != -1) for l in LAM[p]),
            f"every component is supported on (n/{p}) = -1 (through q^{L})")
    # cusp factor Theta^3 F^2 (Y - 16F)
    okc = all(c[0] == 0 and c[1] == 0 and sum(int(c[j]) * pow(16, -j, p) for j in range(d + 1)) % p == 0 for c in comps.values())
    R.check(okc, "each component: coordinates c_0 = c_1 = 0 and sum c_j 16^-j = 0, i.e. factor Theta^3 F^2 (Y-16F)")
    # U4 and W4
    U4 = np.zeros((d + 1, d + 1), dtype=np.int64)
    okU = True
    for j in range(d + 1):
        c, ok = coords(G[j][0::4], G, p)
        U4[:, j] = c; okU &= ok
    R.check(okU, "matrix of U(4) on span(G_j): Sturm-checked")
    from math import comb
    W4 = np.zeros((d + 1, d + 1), dtype=np.int64)
    inv16 = pow(16, -1, p)
    for j in range(d + 1):
        for i in range(j + 1):
            W4[i, j] = comb(j, i) * (-1) ** i * pow(inv16, j - i, p) % p
    R.check(np.array_equal((W4 @ W4) % p, I), "W_4 (Theta -> Theta, F -> Y/16 - F) is an involution on span(G_j)")
    R.check(np.array_equal((T9 @ W4) % p, (W4 @ T9) % p) and np.array_equal((T9 @ U4) % p, (U4 @ T9) % p),
            "T(9) commutes with U(4) and with W_4 on the full space")
    R.check(np.array_equal((T25 @ W4) % p, (W4 @ T25) % p) and np.array_equal((T25 @ U4) % p, (U4 @ T25) % p),
            "T(25) commutes with U(4) and with W_4 on the full space")
    # constrained eigenspaces E_{p,lambda}
    supp_rows = [n for n in range(d + 2) if o.legendre(n, p) != -1]
    for lam in LAM[p]:
        # [q^n](T9 - lam) G_j for n <= d+1
        TG = np.array([o.hecke_half(G[j], 3, k, p, d + 1) for j in range(d + 1)])   # (d+1) x (d+2)
        rowsT = ((TG - lam * G[:, : d + 2]) % p).T
        rowsS = G[:, supp_rows].T
        Mc = np.vstack([rowsT, rowsS]) % p
        rk = o.rank_p(Mc, p)
        ker = o.nullspace_p(Mc, p)
        dim = len(ker)
        e = comps[lam]
        eU = (U4 @ e) % p
        if dim == 1:
            R.check(rk == d and o.rank_p(np.vstack([np.array(ker), e]), p) == 1,
                    f"lambda={lam}: support-constrained T(9)-eigenspace has rank {rk}/{d + 1}, dimension 1, spanned by e")
            RESULTS[(p, lam, "U4")] = None
        else:
            span = np.array([e, eU])
            indep = o.rank_p(span, p) == 2
            inker = all(not ((Mc @ v) % p).any() for v in span)
            WE = [(W4 @ v) % p for v in span]
            Wpres = all(not ((Mc @ v) % p).any() for v in WE)
            # matrices in basis (e, U4 e)
            def express(v):
                return o.solve_p(span.T, v, p)
            MU = np.array([express((U4 @ v) % p) for v in span]).T % p
            MW = np.array([express(v) for v in WE]).T % p
            comm = ((MU @ MW) - (MW @ MU)) % p
            R.check(dim == 2 and rk == d - 1 and indep and inker and Wpres and comm.any(),
                    f"lambda={lam}: rank {rk}/{d + 1}, dim 2 = span(e, U4 e); W4 preserves it; "
                    f"U4 = {MU.tolist()}, W4 = {MW.tolist()} in basis (e, U4 e); [U4,W4] != 0")
            RESULTS[(p, lam, "U4")] = (MU.tolist(), MW.tolist())
    # simultaneous eigenvalues for all odd Q <= 131
    alpha = {}
    allok = True
    E = np.array([comps[l] for l in LAM[p]]).T
    for Q in o.odd_primes(3, 131):
        if Q == p:
            continue
        hb = o.hecke_half(b, Q, k, p, d + 1)
        c, ok = coords(hb, G, p)
        sol = o.solve_p(E, c, p)
        allok &= ok and sol is not None
        alpha[Q] = [int(x) for x in sol]
    R.check(allok, f"for every odd prime Q <= 131, Q != {p}: T(Q^2) B_{p} = sum alpha(Q) e_lambda (Sturm-checked)")
    hbp = o.hecke_half(b, p, k, p, (len(b) - 1) // (p * p))
    R.check(not hbp.any(), f"B_{p} | T({p}^2) = 0 mod {p}")
    RESULTS[(p, "alpha")] = alpha
    R.check(alpha[131] == {13: [5, 5, 2], 17: [16, 9, 13, 13]}[p], f"alpha(131) = {alpha[131]}")
    R.check(all(alpha[Q][LAM[p].index(4)] == (1 + Q) % p for Q in alpha), "Eisenstein component: alpha_(p,4)(Q) = 1 + Q for all tested Q")
    R.check(alpha[3] == LAM[p], "alpha(3) = (lambda) for each component")
    # periods
    def comp_order(al, Q):
        return o.matrix_order([[al % p, (-Q) % p], [1, 0]], p)
    per = {Q: o.lcm(*[comp_order(x, Q) for x in alpha[Q]], o.mult_order(Q * Q, p)) for Q in alpha}
    RESULTS[(p, "periods")] = per
    R.check(per == PERIODS[p], f"period table L_(p,Q) reproduced for all 30 primes Q (shortest: {min(per.values())})")
    R.check(all((p * (p * p - 1)) % v == 0 for v in per.values()), f"every period divides p(p^2-1) = {p * (p * p - 1)}")
    if p == 13:
        R.check(per[3] == 42, "T(9)-periodicity along powers of 3: period 42 mod 13")
    else:
        R.check(per[3] == 96, "T(9)-periodicity along powers of 3: period 96 mod 17")
    # Euler-factor recurrences on the components directly
    okE = True
    for lam in LAM[p]:
        cser = eser[lam]
        for Q in (3, 5, 7):
            al = alpha[Q][LAM[p].index(lam)]
            for t0 in range(1, 60):
                if t0 % Q == 0:
                    continue
                u = []
                x = t0
                while x <= L:
                    u.append(int(cser[x])); x *= Q * Q
                if len(u) >= 2:
                    okE &= (u[1] - (al - o.kronecker(-t0, Q)) * u[0]) % p == 0
                for j in range(1, len(u) - 1):
                    okE &= (u[j + 1] - al * u[j] + Q * u[j - 1]) % p == 0
    R.check(okE, "square-index recurrences c(Q^2 t) = (alpha - (-t/Q)) c(t), c(Q^(2j+2)t) = alpha c(Q^(2j)t) - Q c(Q^(2j-2)t) on the series")
    # mixed-prime local factors at 3^2 5^2 n
    okM = True
    for lam in LAM[p]:
        a3, a5 = alpha[3][LAM[p].index(lam)], alpha[5][LAM[p].index(lam)]
        for n0 in range(1, L // 225 + 1):
            if n0 % 3 == 0 or n0 % 5 == 0:
                continue
            lhs = eser[lam][225 * n0]
            rhs = (a3 - o.kronecker(-n0, 3)) * (a5 - o.kronecker(-n0, 5)) * eser[lam][n0]
            okM &= (lhs - rhs) % p == 0
    R.check(okM, "mixed-prime first step: c(3^2 5^2 n) = (alpha3 - (-n/3))(alpha5 - (-n/5)) c(n)")

    # ---------------- Hurwitz identification of e_{p,4}
    ap, bp = {13: (7, 2), 17: (9, 3)}[p]
    bound = {13: 133, 17: 225}[p]
    NH = 600
    e4 = eser[4]
    okH = True
    for n in range(NH + 1):
        if o.legendre(n, p) != -1:
            val = 0
        else:
            val = (ap * o.fmod(o.hurwitz_H(n), p) + bp * o.fmod(o.hurwitz_H(4 * n), p)) % p
        okH &= (int(e4[n]) - val) % p == 0
    R.check(okH, f"e_({p},4) = N_{p}({ap} H + {bp} H|U4) mod {p} through q^{NH} (Sturm bound {bound})")
    if p == 13:
        R.check(int(e4[7]) != 0, "e_(13,4) has a nonzero q^7 coefficient (so it is not a multiple of Theta^3)")
    # ---------------- Shimura images
    A2, E4, D2 = level2_forms(p, max(NSH[p], 2000) * 1 + 10)
    LL = len(A2) - 1
    h = {lam: shimura(eser[lam], t, k, p, NSH[p]) for lam in LAM[p]}
    first = [int(h[l][1]) for l in LAM[p]]
    R.check(first == {13: [8, 6, 2], 17: [15, 15, 6, 10]}[p] and all(first), f"[q] Sh_{t}(e_(p,lambda)) = [q^{t}] e = {first} (all units)")
    R.check(first == [int(eser[l][t]) for l in LAM[p]], "first Shimura coefficient equals [q^t] e")
    # Hecke compatibility: alpha(Q) = [q^Q]h / [q]h
    okS = all(int(h[l][Q]) * pow(first[i], -1, p) % p == alpha[Q][i] for i, l in enumerate(LAM[p]) for Q in alpha if Q <= NSH[p])
    R.check(okS, f"alpha_(p,lambda)(Q) = [q^Q]h / [q]h for every odd Q <= {NSH[p]}, Q != p (Shimura--Hecke compatibility)")
    # integral-weight Hecke relations on h (weight 2k, level 2)
    okT = True
    for i, l in enumerate(LAM[p]):
        for Q in [3, 5, 7]:
            if Q == p:
                continue
            for n in range(1, NSH[p] // Q + 1):
                v = int(h[l][Q * n]) + (pow(Q, 2 * k - 1, p) * int(h[l][n // Q]) if n % Q == 0 else 0)
                okT &= (v - alpha[Q][i] * int(h[l][n])) % p == 0
    R.check(okT, "h_(p,lambda) | T(Q) = alpha(Q) h for Q = 3, 5, 7 on the computed range")
    if p == 13:
        V = E4
        A = lambda e_: o.powp(A2, e_, p, LL)
        Vp = lambda e_: o.powp(V, e_, p, LL)
        mul = lambda x, y: o.mulp(x, y, p, LL)
        G1 = (8 * mul(D2, A(3))) % p
        G4 = (3 * A(7) + 2 * mul(A(5), V) + 7 * mul(A(3), Vp(2)) + 12 * mul(A(1), Vp(3))) % p
        G2 = (9 * mul(A(11), V) + 2 * mul(A(9), Vp(2)) + 9 * mul(A(7), Vp(3)) + mul(A(5), Vp(4)) + 2 * mul(A(3), Vp(5)) + 8 * mul(A(1), Vp(6))) % p
        Gs = {1: G1, 2: G2, 4: G4}
        D12 = lambda g: o.D_p(g, p, 12)
        for l in LAM[p]:
            R.check(np.array_equal(h[l][1:NSH[p] + 1], D12(Gs[l])[1:NSH[p] + 1]), f"Sh_2(e_(13,{l})) = D^12 G_{l} mod 13 through q^{NSH[p]} (Sturm bound 48)")
        # G1 eigenform of T(3), eigenline
        B14 = level2_basis(A2, E4, 14, p, LL)
        # express T(3) B_j in the triangular basis
        T3m = np.zeros((4, 4), dtype=np.int64)
        for j in range(4):
            hj = o.hecke_int(B14[j], 3, 14, p, 40)
            s = hj[:4].copy(); cc = np.zeros(4, dtype=np.int64)
            for i in range(4):
                cc[i] = s[i] * pow(int(B14[i, i]), -1, p) % p; s = (s - cc[i] * B14[i, :4]) % p
            T3m[:, j] = cc
        R.check(o.rank_p((T3m - np.eye(4, dtype=np.int64)) % p, p) == 3, "M_14(Gamma0(2)) mod 13: rank(T(3) - 1) = 3 (one-dimensional eigenline)")
        R.check(np.array_equal(o.hecke_int(G1, 3, 14, p, 400), G1[:401]), "G_1 | T(3) = G_1 mod 13")
        D2A = mul(D2, A(3))
        R.check([int(D2A[Q]) for Q in (3, 5, 7)] == [1, 10, 12], "a_2(3), a_2(5), a_2(7) = 1, 10, 12 mod 13")
        R.check(all(int(D2A[Q]) == alpha[Q][0] for Q in alpha), "alpha_(13,1)(Q) = [q^Q](Delta_2 A_2^3) for all Q <= 131")
        R.check(all(int(G2[Q]) * pow(6, -1, p) % p == alpha[Q][1] for Q in alpha), "alpha_(13,2)(Q) = 6^-1 [q^Q] G_2 for all Q <= 131")
        R.check(all(int(G4[Q]) * pow(2, -1, p) % p == alpha[Q][2] for Q in alpha), "alpha_(13,4)(Q) = 2^-1 [q^Q] G_4 for all Q <= 131")
        # separation determinants (Theorem on Ryan module, p = 13, Q = 431)
        Hm = np.array([[pow(n, 12, p) * int(Gs[l][n]) % p for l in (1, 2, 4)] for n in (1, 2, 4)])
        Hm2 = np.array([[(pow(431 * n, 12, p) * int(Gs[l][431 * n]) - 2 * pow(n, 12, p) * int(Gs[l][n])) % p for l in (1, 2, 4)] for n in (1, 2, 4)])
        R.check(Hm.tolist() == [[8, 6, 2], [5, 9, 0], [8, 11, 9]] and o.det_p(Hm, p) == 6, f"[q^n]H_j (n=1,2,4) = {Hm.tolist()}, det = {o.det_p(Hm, p)}")
        R.check(Hm2.tolist() == [[6, 6, 2], [7, 9, 0], [6, 11, 9]] and o.det_p(Hm2, p) == 11, f"[q^n](T(431)-2)H_j = {Hm2.tolist()}, det = {o.det_p(Hm2, p)}")
    else:
        mul = lambda x, y: o.mulp(x, y, p, LL)
        A = lambda e_: o.powp(A2, e_, p, LL)
        Ee = lambda e_: o.powp(E4, e_, p, LL)
        G34 = (2 * A(17) + 13 * mul(A(13), Ee(2)) + 16 * mul(A(11), Ee(3)) + mul(A(9), Ee(4)) + 8 * mul(A(7), Ee(5)) + 6 * mul(A(5), Ee(6)) + 5 * mul(A(3), Ee(7))) % p
        R.check(np.array_equal(h[5][1:NSH[p] + 1], G34[1:NSH[p] + 1]) and G34[0] == 0, f"Sh_5(e_(17,5)) = G_34 mod 17 through q^{NSH[p]} (Sturm bound 80); [q^81] = {int(G34[81])}")
        R.check(np.array_equal(o.hecke_int(G34, 3, 34, p, 400), (5 * G34[:401]) % p), "G_34 | T(3) = 5 G_34 mod 17")
        B34 = level2_basis(A2, E4, 34, p, LL)
        nb = B34.shape[0]
        T3m = np.zeros((nb, nb), dtype=np.int64)
        for j in range(nb):
            hj = o.hecke_int(B34[j], 3, 34, p, 40)
            s = hj[:nb].copy(); cc = np.zeros(nb, dtype=np.int64)
            for i in range(nb):
                cc[i] = s[i] * pow(int(B34[i, i]), -1, p) % p; s = (s - cc[i] * B34[i, :nb]) % p
            T3m[:, j] = cc
        R.check(nb == 9 and o.rank_p((T3m - 5 * np.eye(nb, dtype=np.int64)) % p, p) == 8, "M_34(Gamma0(2)) mod 17 (dim 9): the 5-eigenspace of T(3) is one-dimensional")
        R.check(all(int(G34[Q]) * pow(10, -1, p) % p == alpha[Q][3] for Q in alpha), "alpha_(17,5)(Q) = 10^-1 [q^Q] G_34 for all Q <= 131 (incl. Q = 5)")
        # filtration: weight 18 and weight 2 excluded
        B18 = level2_basis(A2, E4, 18, p, LL)
        fit18 = tri_fit(G34, B18, p)
        R.check(int(fit18[5]) == 3 and int(G34[5]) == 15, "the weight-18 level-2 form matching q^0..q^4 has [q^5] = 3, whereas [q^5]h = 15")
        R.check(int(G34[0]) == 0 and int(G34[1]) == 10, "weight 2 excluded: M_2(Gamma0(2)) = F A_2 has nonzero constant term")
        # separation determinants (p = 17, Q = 1999) via the weight-322 level-2 basis
        L3 = 1999 * 5 + 5
        A2b, E4b, _ = level2_forms(p, L3)
        B322 = level2_basis(A2b, E4b, 322, p, L3)
        Hfull = {}
        for l in LAM[p]:
            hh = np.zeros(B322.shape[0] + 11, dtype=np.int64)
            hh[: len(h[l])] = h[l][: len(hh)]
            fit = tri_fit(hh, B322, p)
            R.check(np.array_equal(fit[: NSH[p] + 1], h[l][: NSH[p] + 1]), f"Sh_5(e_(17,{l})) agrees with its weight-322 level-2 interpolation through q^{NSH[p]}")
            Hfull[l] = fit
        H1 = np.array([[int(Hfull[l][n]) for l in LAM[p]] for n in (1, 2, 3, 5)])
        H2 = np.array([[(int(Hfull[l][1999 * n]) - 7 * int(Hfull[l][n])) % p for l in LAM[p]] for n in (1, 2, 3, 5)])
        R.check(H1.tolist() == [[15, 15, 6, 10], [6, 11, 2, 7], [0, 11, 7, 16], [4, 1, 2, 15]] and o.det_p(H1, p) == 12, f"[q^n]H_lambda (n=1,2,3,5) = {H1.tolist()}, det = {o.det_p(H1, p)}")
        R.check(H2.tolist() == [[5, 3, 7, 13], [2, 9, 8, 4], [0, 9, 11, 14], [7, 7, 8, 11]] and o.det_p(H2, p) == 13, f"[q^n](T(1999)-7)H_lambda = {H2.tolist()}, det = {o.det_p(H2, p)}")
    # ---------------- raised Ryan forms: R_p = sum n^r pbar(pn) q^n
    rr = {13: 4, 17: 5}[p]
    J = 5
    xs = [int(pow(9 ** j, rr, p) * pb[p * 9 ** j]) % p for j in range(J)]
    vals = [xs[0]]
    cur = xs
    for _ in range(4 if p == 17 else 3):
        nxt = [(cur[1] - cur[0]) % p] + [(cur[j + 1] + 3 * cur[j - 1]) % p for j in range(1, len(cur) - 1)]
        cur = nxt
        vals.append(cur[0])
    R.check(xs[: (5 if p == 17 else 4)] == {13: [0, 8, 9, 10], 17: [8, 13, 8, 10, 12]}[p], f"x_j = [q^(9^j)] R_{p} = {xs[: (5 if p == 17 else 4)]}")
    poly = {13: [5, 1, 6, 1], 17: [0, 8, 13, 5, 1]}[p]
    val = sum(c * vals[i] for i, c in enumerate(poly)) % p
    R.check(val == {13: 6, 17: 4}[p], f"[q] P(T_3) R_{p} = {val} != 0, so R_{p} lies outside the packet")

import json
out = {str(p): {"alpha": {str(Q): v for Q, v in RESULTS[(p, "alpha")].items()},
                "periods": {str(Q): v for Q, v in RESULTS[(p, "periods")].items()},
                "Lambda": LAM[p]} for p in (13, 17)}
with open(o.os.path.join(o.DATA, "packets.json"), "w") as fh:
    json.dump(out, fh, indent=1)
R.info("wrote data/packets.json (eigenvalues and periods)")
sys_exit = R.done()

import sys
sys.exit(0 if sys_exit else 1)
