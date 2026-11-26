# Polynomial lifts and Hecke arithmetic of overpartitions

Manuscript and verification code proving the four overpartition congruence families conjectured by
X. Wei (arXiv:2603.08510) modulo 7, 17, 19 and 23.

**Main idea.** For every prime p ≥ 5, the quadratic-character filter
Σ (n^{(p+1)/2} + ε_p n) p̄(4n) qⁿ is congruent mod p to Θ³ W_p(Θ⁴, F), where
F = η(4τ)⁸/η(2τ)⁴ and W_p is an explicit polynomial. This makes the filter the reduction of a
holomorphic modular form of weight p(p+2)/2 on Γ₀(4). From this the paper derives:
* Wei's four families, via Radu–Sellers, Cohen–Eisenstein series and the Shimura correspondence;
* an all-prime Hecke eigenform in characteristic 5;
* all-prime Hecke packets in characteristics 13 and 17, with uniform periodicity of p̄(4Q^{2j}n),
  a Hurwitz class-number component, and explicit Shimura images.

## Layout

```
manuscript/
  main.tex, sections/*.tex   rewritten manuscript (build: latexmk -pdf main.tex)
  main.pdf                   compiled manuscript
  original/revision93.pdf    the draft this rewrite is based on
verification/
  src/overpartition_mod.c    overpartition numbers mod l from the sparse theta recurrence
  oplib.py                   q-series, Bernoulli/Cohen/Hurwitz numbers, Hecke operators, F_p linear algebra
  check_*.py                 one script per part of the paper (see Section 15 of the manuscript)
  run_all.py, Makefile       run everything; logs in verification/logs/
AUDIT.md                     audit of the draft and summary of changes
```

## Reproducing the computations

Requirements: a C compiler, Python ≥ 3.9, numpy.

```
cd verification
make check        # builds the generator and the tables (~20 s on 2 cores), then runs all checks (~90 s)
```

Last full run: 294 checks passed, 0 failed (`verification/logs/SUMMARY.txt`).

| script | covers |
|---|---|
| `check_lift.py` | Theorem 1.1 / 4.3 for p = 5,…,23; weight-2 identities; four-dissection |
| `check_mod7.py` | Theorem 1.2: Radu–Sellers data and the 9432 coefficients |
| `check_cohen.py` | Theorems 1.3 and 1.5 (mod 17, mod 23), towers, scalar primes |
| `check_projected_hecke.py` | Theorem 1.4 (mod 19) and Proposition 7.4 (mod 7) through their Sturm bounds |
| `check_mod5.py` | Section 9 (characteristic 5) |
| `check_packets.py` | Sections 10–12: Hecke packets mod 13, 17, eigenvalues for Q ≤ 131, periods, Hurwitz, Shimura |
| `check_misc.py` | Kummer spot checks, multiplier test, obstruction tables, comparison arithmetic |
