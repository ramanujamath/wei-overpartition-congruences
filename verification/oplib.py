"""
oplib.py -- shared routines for the verification scripts of
"Polynomial lifts and Hecke arithmetic of overpartitions".

Everything here is built from first principles:
  * q-expansions of Theta, Theta(-q), F = eta(4t)^8/eta(2t)^4, Eisenstein series, eta products;
  * exact rational arithmetic (fractions.Fraction) for characteristic-zero identities;
  * numpy FFT convolution, reduced mod a small prime p, for characteristic-p series;
  * Bernoulli numbers, generalized Bernoulli numbers, Cohen's numbers H(r, N),
    Hurwitz class numbers H(N);
  * Gaussian elimination over F_p.
No precomputed coefficient tables are read except the overpartition residues produced by
src/overpartition_mod.c, which uses only the sparse theta recurrence.
"""
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# ---------------------------------------------------------------- elementary arithmetic

def legendre(a, p):
    """Legendre symbol (a/p) for an odd prime p, value 0 on multiples of p."""
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def kronecker(a, n):
    """Kronecker symbol (a/n) for integers a, n (n may be even or negative)."""
    if n == 0:
        return 1 if abs(a) == 1 else 0
    result = 1
    if n < 0:
        n = -n
        if a < 0:
            result = -result
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    if v:
        if a % 2 == 0:
            return 0
        if v % 2 == 1 and a % 8 in (3, 5):
            result = -result
    # now n odd positive: Jacobi symbol
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def is_prime(n):
    if n < 2:
        return False
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def odd_primes(lo, hi):
    return [q for q in range(max(3, lo), hi + 1) if is_prime(q)]


def divisors(n):
    small, large = [], []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            small.append(d)
            if d * d != n:
                large.append(n // d)
    return small + large[::-1]


def sigma(n, k):
    return sum(d ** k for d in divisors(n))


def mobius(n):
    res, m, d = 1, n, 2
    while d * d <= m:
        if m % d == 0:
            m //= d
            if m % d == 0:
                return 0
            res = -res
        d += 1
    if m > 1:
        res = -res
    return res


def fundamental_decomposition(Dn):
    """Write a discriminant Dn (= 0,1 mod 4, nonzero) as D f^2 with D fundamental."""
    assert Dn % 4 in (0, 1) and Dn != 0
    f = 1
    D = Dn
    for r in range(2, isqrt(abs(Dn)) + 1):
        while D % (r * r) == 0 and (D // (r * r)) % 4 in (0, 1):
            D //= r * r
            f *= r
    # D now has no odd square factor; may still be divisible by 4 with D/4 = 0,1 mod 4?
    return D, f


# ---------------------------------------------------------------- Bernoulli numbers

@lru_cache(maxsize=None)
def bernoulli(n):
    """Bernoulli numbers with B_1 = -1/2."""
    B = [Fraction(1)]
    for m in range(1, n + 1):
        s = Fraction(0)
        c = 1
        for k in range(m):
            # binom(m+1, k)
            s += _binom(m + 1, k) * B[k]
        B.append(-s / (m + 1))
    return B[n]


def _binom(n, k):
    from math import comb
    return comb(n, k)


def bernoulli_poly_coeffs(k):
    """Coefficients c_i with B_k(x) = sum_i c_i x^i."""
    return [Fraction(_binom(k, j)) * bernoulli(k - j) for j in range(k + 1)]  # coefficient of x^j


def gen_bernoulli(k, D):
    """Generalized Bernoulli number B_{k, chi_D} for the Kronecker character chi_D = (D/.)."""
    f = abs(D)
    if f == 1:
        return bernoulli(k) if k != 1 else Fraction(1, 2)  # B_{1,trivial} = +1/2 convention
    c = bernoulli_poly_coeffs(k)
    total = Fraction(0)
    for a in range(1, f + 1):
        ch = kronecker(D, a)
        if ch == 0:
            continue
        x = Fraction(a, f)
        val = sum(ci * x ** i for i, ci in enumerate(c))
        total += ch * val
    return Fraction(f) ** (k - 1) * total


def L_neg(k, D):
    """L(1-k, chi_D) = -B_{k,chi_D}/k for k >= 1 (D fundamental or 1)."""
    return -gen_bernoulli(k, D) / k


@lru_cache(maxsize=None)
def cohen_H(r, N):
    """Cohen's number H(r, N) (r >= 2): coefficient of q^N in Cohen's Eisenstein series of
    weight r + 1/2 on Gamma0(4)."""
    if N == 0:
        return -bernoulli(2 * r) / (2 * r)  # zeta(1-2r)
    Dn = (-1) ** r * N
    if Dn % 4 not in (0, 1):
        return Fraction(0)
    D, f = fundamental_decomposition(Dn)
    Lval = L_neg(r, D)
    s = 0
    for d in divisors(f):
        mu = mobius(d)
        if mu == 0:
            continue
        s += mu * kronecker(D, d) * d ** (r - 1) * sigma(f // d, 2 * r - 1)
    return Lval * s


@lru_cache(maxsize=None)
def hurwitz_H(N):
    """Hurwitz class number H(N): weighted count of SL2(Z)-classes of positive definite binary
    quadratic forms of discriminant -N (forms equivalent to a(x^2+y^2), a(x^2+xy+y^2) weighted
    1/2, 1/3).  H(0) = -1/12, H(N) = 0 for N = 1, 2 mod 4."""
    if N == 0:
        return Fraction(-1, 12)
    if N % 4 in (1, 2):
        return Fraction(0)
    total = Fraction(0)
    a = 1
    while 3 * a * a <= N:
        for b in range(-a + 1, a + 1):
            if (b * b + N) % (4 * a):
                continue
            c = (b * b + N) // (4 * a)
            if c < a:
                continue
            if c == a and b < 0:
                continue
            # reduced form (a,b,c): |b| <= a <= c, b >= 0 if |b| = a or a = c
            if abs(b) == a and b < 0:
                continue
            if a == b == c:
                total += Fraction(1, 3)
            elif b == 0 and a == c:
                total += Fraction(1, 2)
            else:
                total += 1
        a += 1
    return total


# ---------------------------------------------------------------- exact integer series

def mul_exact(a, b, N):
    """Product of two integer (or Fraction) lists truncated to degree N."""
    out = [0] * (N + 1)
    for i, x in enumerate(a[: N + 1]):
        if x == 0:
            continue
        for j, y in enumerate(b[: N + 1 - i]):
            if y:
                out[i + j] += x * y
    return out


def pow_exact(a, e, N):
    res = [1] + [0] * N
    base = a[: N + 1]
    while e:
        if e & 1:
            res = mul_exact(res, base, N)
        e >>= 1
        if e:
            base = mul_exact(base, base, N)
    return res


def inv_exact(a, N):
    """Inverse of a power series with a[0] = +-1 or a Fraction unit."""
    a0 = Fraction(a[0])
    out = [Fraction(0)] * (N + 1)
    out[0] = 1 / a0
    for n in range(1, N + 1):
        s = sum(a[k] * out[n - k] for k in range(1, min(n, len(a) - 1) + 1))
        out[n] = -s / a0
    return [int(x) if x.denominator == 1 else x for x in out]


def theta(N, sign=1):
    """Theta(q) = sum_{r in Z} q^{r^2}; sign=-1 gives Theta(-q)."""
    a = [0] * (N + 1)
    a[0] = 1
    r = 1
    while r * r <= N:
        a[r * r] += 2 * (sign ** r if sign == -1 else 1)
        r += 1
    return a


def Fser(N):
    """F = eta(4t)^8/eta(2t)^4 = sum_{n odd} sigma_1(n) q^n."""
    return [sigma(n, 1) if n % 2 else 0 for n in range(N + 1)]


def eta_product(exps, N):
    """prod_delta eta(delta t)^{r_delta} as a q-series, divided by q^{sum delta r/24}
    (i.e. the product of (q^delta; q^delta)_inf^{r_delta})."""
    res = [1] + [0] * N
    for delta, r in exps.items():
        # (q^delta;q^delta)_inf via Euler pentagonal theorem
        e = [0] * (N + 1)
        k = 0
        while True:
            done = True
            for kk in (k, -k) if k else (0,):
                m = delta * kk * (3 * kk - 1) // 2
                if m <= N:
                    e[m] += (-1) ** (kk % 2)
                    done = False
            if done and k > 0:
                break
            k += 1
        if r > 0:
            res = mul_exact(res, pow_exact(e, r, N), N)
        elif r < 0:
            res = mul_exact(res, inv_exact(pow_exact(e, -r, N), N), N)
    return res


def eisenstein(k, N):
    """Normalized Eisenstein series E_k (k even >= 2), exact Fractions."""
    c = Fraction(-2 * k) / bernoulli(k)
    return [Fraction(1)] + [c * sigma(n, k - 1) for n in range(1, N + 1)]


def overpartitions_exact(N):
    a = [0] * (N + 1)
    a[0] = 1
    for n in range(1, N + 1):
        for i in range(N, n - 1, -1):
            a[i] += a[i - n]
        for i in range(n, N + 1):
            a[i] += a[i - n]
    return a


# ---------------------------------------------------------------- mod-p series (numpy)

def red(a, p):
    """Reduce a list of ints/Fractions modulo p to a numpy int64 array."""
    out = np.zeros(len(a), dtype=np.int64)
    for i, x in enumerate(a):
        if isinstance(x, Fraction):
            if x.denominator % p == 0:
                raise ZeroDivisionError(f"denominator divisible by {p} at index {i}")
            out[i] = (x.numerator * pow(x.denominator, -1, p)) % p
        else:
            out[i] = int(x) % p
    return out


def fmod(x, p):
    if isinstance(x, Fraction):
        if x.denominator % p == 0:
            raise ZeroDivisionError("non-p-integral")
        return (x.numerator * pow(x.denominator, -1, p)) % p
    return int(x) % p


def mulp(a, b, p, N=None):
    """Product of two mod-p series (numpy int arrays) truncated to degree N, via FFT.
    Residues are centred so the convolution is exact in double precision for the sizes used."""
    if N is None:
        N = min(len(a), len(b)) - 1
    a = np.asarray(a[: N + 1], dtype=np.int64) % p
    b = np.asarray(b[: N + 1], dtype=np.int64) % p
    h = p // 2
    a = np.where(a > h, a - p, a).astype(np.float64)
    b = np.where(b > h, b - p, b).astype(np.float64)
    L = len(a) + len(b) - 1
    if min(len(a), len(b)) < 64:
        c = np.convolve(a, b)[: N + 1]
        return np.rint(c).astype(np.int64) % p
    size = 1 << (L - 1).bit_length()
    c = np.fft.irfft(np.fft.rfft(a, size) * np.fft.rfft(b, size), size)[: N + 1]
    bound = h * h * min(len(a), len(b))
    assert bound < 2 ** 50, "FFT size too large for exactness"
    return np.rint(c).astype(np.int64) % p


def powp(a, e, p, N):
    res = np.zeros(N + 1, dtype=np.int64)
    res[0] = 1
    base = np.asarray(a[: N + 1], dtype=np.int64) % p
    while e:
        if e & 1:
            res = mulp(res, base, p, N)
        e >>= 1
        if e:
            base = mulp(base, base, p, N)
    return res


def invp(a, p, N):
    """Power-series inverse mod p by Newton iteration."""
    a = np.asarray(a[: N + 1], dtype=np.int64) % p
    inv0 = pow(int(a[0]), -1, p)
    b = np.array([inv0], dtype=np.int64)
    n = 1
    while n < N + 1:
        n2 = min(2 * n, N + 1)
        ab = mulp(a[:n2], b, p, n2 - 1)
        t = (-ab) % p
        t[0] = (t[0] + 2) % p
        b = mulp(b, t, p, n2 - 1)
        n = n2
    return b[: N + 1]


def theta_p(N, p, sign=1):
    return red(theta(N, sign), p)


def F_p(N, p):
    """F mod p computed by a sieve for sigma_1 on odd n."""
    s = np.zeros(N + 1, dtype=np.int64)
    for d in range(1, N + 1, 2):
        s[d::2 * d] += d          # odd multiples of odd d
    s %= p
    return s


def sigma_sieve(N, k, p):
    s = np.zeros(N + 1, dtype=np.int64)
    for d in range(1, N + 1):
        s[d::d] = (s[d::d] + pow(d, k, p)) % p
    return s


def eisenstein_p(k, N, p):
    c = fmod(Fraction(-2 * k) / bernoulli(k), p)
    e = (c * sigma_sieve(N, k - 1, p)) % p
    e[0] = 1
    return e


def E2_p(N, p):
    e = (-24 * sigma_sieve(N, 1, p)) % p
    e[0] = 1
    return e


def euler_p(N, p, step=1):
    """(q^step; q^step)_inf mod p via the pentagonal theorem."""
    e = np.zeros(N + 1, dtype=np.int64)
    k = 0
    while True:
        hit = False
        for kk in ((k, -k) if k else (0,)):
            m = step * kk * (3 * kk - 1) // 2
            if m <= N:
                e[m] = (e[m] + (1 if kk % 2 == 0 else -1)) % p
                hit = True
        if not hit and k > 0:
            break
        k += 1
    return e


def D_p(a, p, r=1):
    """Ramanujan's theta operator D = q d/dq applied r times, mod p."""
    n = np.arange(len(a), dtype=np.int64) % p
    return (np.asarray(a, dtype=np.int64) * pow_arr(n, r, p)) % p


def pow_arr(n, r, p):
    out = np.ones_like(n)
    for _ in range(r):
        out = (out * n) % p
    return out


# ---------------------------------------------------------------- Hecke operators

def hecke_half(a, Q, k, p, nmax, chi=None):
    """Coefficients [q^n](f | T(Q^2)), 0 <= n <= nmax, for f = sum a(n) q^n of weight k + 1/2 on
    Gamma0(4) with trivial character (theta multiplier), reduced mod p:
        a(Q^2 n) + Q^{k-1} ((-1)^k n / Q) a(n) + Q^{2k-1} a(n/Q^2).
    `a` must have length > Q^2 nmax."""
    assert len(a) > Q * Q * nmax, (len(a), Q, nmax)
    out = np.zeros(nmax + 1, dtype=np.int64)
    c1 = pow(Q, k - 1, p)
    c2 = pow(Q, 2 * k - 1, p)
    sgn = -1 if k % 2 else 1
    for n in range(nmax + 1):
        v = int(a[Q * Q * n]) + c1 * kronecker(sgn * n, Q) * int(a[n])
        if n % (Q * Q) == 0:
            v += c2 * int(a[n // (Q * Q)])
        out[n] = v % p
    return out


def hecke_int(a, Q, k, p, nmax, level=1):
    """[q^n](f | T(Q)) for an integral-weight-k form with trivial character, Q prime not dividing level."""
    assert len(a) > Q * nmax
    out = np.zeros(nmax + 1, dtype=np.int64)
    c = pow(Q, k - 1, p)
    for n in range(nmax + 1):
        v = int(a[Q * n])
        if n % Q == 0:
            v += c * int(a[n // Q])
        out[n] = v % p
    return out


# ---------------------------------------------------------------- linear algebra over F_p

def rref(M, p):
    """Row-reduce a matrix (list of lists or numpy) over F_p. Returns (R, pivots)."""
    A = np.array(M, dtype=np.int64) % p
    rows, cols = A.shape
    piv = []
    r = 0
    for c in range(cols):
        if r == rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + nz[0]
        A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, p)) % p
        others = np.nonzero(A[:, c])[0]
        for i in others:
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        piv.append(c)
        r += 1
    return A, piv


def rank_p(M, p):
    return len(rref(M, p)[1])


def nullspace_p(M, p):
    """Basis of the right kernel {x : M x = 0} over F_p (columns ordered by free variable)."""
    R, piv = rref(M, p)
    cols = R.shape[1]
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        x = np.zeros(cols, dtype=np.int64)
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-R[i, f]) % p
        basis.append(x)
    return basis


def solve_p(M, b, p):
    """Solve M x = b over F_p (M square or overdetermined consistent); returns x or None."""
    M = np.array(M, dtype=np.int64) % p
    b = np.array(b, dtype=np.int64).reshape(-1, 1) % p
    aug = np.hstack([M, b])
    R, piv = rref(aug, p)
    ncol = M.shape[1]
    if ncol in piv:
        return None
    x = np.zeros(ncol, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, ncol]
    return x


def det_p(M, p):
    A = np.array(M, dtype=np.int64) % p
    n = A.shape[0]
    d = 1
    for c in range(n):
        nz = np.nonzero(A[c:, c])[0]
        if len(nz) == 0:
            return 0
        i = c + nz[0]
        if i != c:
            A[[c, i]] = A[[i, c]]
            d = -d
        d = d * int(A[c, c]) % p
        inv = pow(int(A[c, c]), -1, p)
        for i in range(c + 1, n):
            if A[i, c]:
                A[i] = (A[i] - A[i, c] * inv * A[c]) % p
    return d % p


def matmul_p(A, B, p):
    return (np.array(A, dtype=np.int64) @ np.array(B, dtype=np.int64)) % p


def matrix_order(M, p, limit=10 ** 6):
    n = len(M)
    I = np.eye(n, dtype=np.int64)
    P = np.array(M, dtype=np.int64) % p
    X = P.copy()
    for e in range(1, limit + 1):
        if np.array_equal(X, I):
            return e
        X = matmul_p(X, P, p)
    raise ValueError("order not found")


def mult_order(a, p):
    a %= p
    e, x = 1, a
    while x != 1:
        x = x * a % p
        e += 1
    return e


def lcm(*xs):
    out = 1
    for x in xs:
        out = out * x // gcd(out, x)
    return out


def poly_from_roots(roots, p):
    c = [1]
    for r in roots:
        c = [((c[i] if i < len(c) else 0) - r * (c[i - 1] if i >= 1 else 0)) % p for i in range(len(c) + 1)]
    return c  # coefficients of X^0..X^d in reversed? (c[0] leading)


# ---------------------------------------------------------------- overpartition tables

def load_pbar(p):
    path = os.path.join(DATA, f"pbar_mod{p}.bin")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} missing: run `make data` (src/overpartition_mod)")
    return np.fromfile(path, dtype=np.uint8).astype(np.int64)


class Report:
    """Collects pass/fail lines and prints a summary."""

    def __init__(self, name):
        self.name = name
        self.fail = 0
        self.ok = 0
        print(f"== {name} ==")

    def check(self, cond, msg):
        if cond:
            self.ok += 1
            print(f"  [ok]   {msg}")
        else:
            self.fail += 1
            print(f"  [FAIL] {msg}")
        return cond

    def info(self, msg):
        print(f"  [info] {msg}")

    def done(self):
        print(f"-- {self.name}: {self.ok} passed, {self.fail} failed")
        return self.fail == 0
