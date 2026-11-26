# Audit of "Polynomial lifts and Hecke arithmetic of overpartitions" (unified revision 93)

This report covers the 50-page draft of 10 October 2026 (`manuscript/original/revision93.pdf`) and
explains how the rewritten manuscript (`manuscript/main.tex`, 31 pages) differs from it.

## 1. Summary

* **The mathematics holds up.** Every finite computation in the draft was recomputed from scratch,
  and every one was reproduced exactly: 294 checks, 0 failures (`verification/logs/SUMMARY.txt`).
  This covers the Radu–Sellers data, Sturm-bound certificates, Hecke matrices, ranks, eigenvalues,
  periods, Shimura coefficients and determinants.
* **No mathematical error was found.** One hypothesis was unnecessary, and the corresponding
  theorem is now stated in a stronger form (§3, item S1).
* **The draft's main weakness was presentation.** Notation was heavily overloaded, objects were used
  before they were defined, revision-history and audit-status language appeared throughout the
  text, and results were superseded but not removed. The rewrite fixes this (§4).
* **Some inputs could not be checked here.** A few steps rest on cited theorems whose exact statements
  should be confirmed against the sources (§3, items S3–S4). One comparison result depends on
  eigenvalue claims from Ryan et al. that cannot be reproduced without their forms; the rewrite now
  states that dependence as an explicit hypothesis.
* **Novelty.** A web search on 26 Nov 2026 found no other proof of Wei's four conjectured families
  (arXiv:2603.08510). The extraction congruences modulo 17 and 23 are Wei's and are credited to
  Wei.

## 2. Computational verification

All programs are in `verification/`. They use only q-expansions of Θ, Θ(−q), F = η(4τ)⁸/η(2τ)⁴,
Eisenstein series and eta products, together with exact rational arithmetic and arithmetic in F_p.
Overpartition residues come from the sparse theta recurrence (C program), cross-checked against the
product formula. Cohen numbers H(r,N) are computed from generalized Bernoulli numbers, and Hurwitz
class numbers by counting reduced forms. In particular, nothing is compared against itself.

| Claim in the draft | Independent result |
|---|---|
| Thm 3.2: polynomial lift for p = 5,…,23 | Recursion run inside F_p[Y,F]; V_p(16,1) = 0; division by Y−16F is exact; Θ³W_p matches the overpartition filter far beyond its degree; W₅ is exactly as printed |
| Serre-derivative and E₄/E₆ identities; the four-dissection | exact |
| Mod 7 (Radu–Sellers) | orbit {176, 688, 816}; all six Δ* conditions (values −12644352, −168, 56); all 8 cusp values in Table 1; ν = 3143 + 45/56; all 9432 coefficients vanish |
| Mod 17 | Cohen polynomial identity (exact through q⁸⁰); C ≡ 2H + 2K; Π₈,₃K ≡ 0 through q⁵²⁰; Thm 1.2 for all m ≤ 20000; Hecke recurrence (4) for all odd Q < 60 (8194 cases); tower table |
| Mod 19 | all 800 indices n ≤ 6400, n ≡ 3 (mod 8), for Q = 13, 17 (379 of them nontrivial); closed forms; Wei's progression |
| Mod 7 projected relations | all 9 primes of Table 3, all n ≤ 1024 |
| Mod 23 | plus-space support through q⁵²⁰ (exact integers); Sh₁(S) = ΔE₈; H₂₁/₂ identity (exact); projection through q⁵²⁰; Hecke formula (8) for all odd Q < 40; scalar-prime list ≤ 500; every tower class |
| Mod 5 | 5-integral Cohen expansion with reductions (2,0,0,4,1,3,0,3,1); E₄⁶B₅ ≡ 4P₅(C) for n ≤ 50000; B₅ \| T(Q²) = (1+Q)B₅ for all odd Q < 100 |
| Packets mod 13/17 | T(9), T(25) minimal polynomials; all seven components; ranks 48/49, 80/81, 47/49, 79/81; U₄/W₄ non-commutation; **eigenvalues at every odd Q ≤ 131 (all 60 cases)**; the full Table 2 of periods; α(131) values; Euler-factor and mixed-prime recurrences |
| Hurwitz identification | e₁₃,₄ and e₁₇,₄ match N_p(aH + bH\|U₄) through q⁶⁰⁰ (Sturm bounds 133 and 225) |
| Shimura images | Sh₂(e₁₃,λ) = D¹²G_λ through q⁶⁵; Sh₅(e₁₇,₅) = G₃₄ through q⁹¹; first coefficients 8,6,2 and 15,15,6,10; eigenvalue formulas checked against the direct computation for every Q ≤ 131; filtration-34 argument; T(3) eigenline dimensions |
| Separation determinants | 6, 11 (mod 13) and 12, 13 (mod 17), including the T(431) and T(1999) coefficients (via the weight-322 level-2 basis) |
| Prop 20.3, 20.13, 20.9; Remark 11.3 (Kummer spot checks); Lemma 2.3 multiplier test | all reproduced |

Additional observations from the computations:
* The mod-19 and mod-7 Hecke relations **fail on every residue class mod 8 other than 3**, so the
  projection Π₈,₃ is genuinely needed. The rewrite says so (remark after Prop 7.1).
* Shimura–Hecke compatibility at Q = 5, which divides the Shimura index t = 5, agrees numerically
  with the direct computation, consistent with the Purkait normalization cited in the draft.

## 3. Mathematical review

**S1. A hypothesis that can be dropped.** Theorem 1.5 of the draft (mod 5) assumes n ≡ 0, 3 (mod 4).
This is unnecessary: B₅ is an eigenform at every index, and on the classes 1, 2 (mod 4) the relation
holds trivially (the Dou–Lin progressions). The rewrite (Theorem 1.6) states it for all n with
(n/5) = −1. This is checked numerically for all n in range.

**S2. Superseded results.** The finite-prime packet theorem (draft Thm 10.1), the two eigenlines
(Thm 14.2), and Cor 9.2 are all special cases of the all-prime theorem (draft Thm 15.2). In the
rewrite, Thm 10.4 proves stability at every prime directly. Table 2 is kept as a table of sharper
periods. Draft Prop 20.3 (a single twist) is the case P₂ = 0 of Prop 20.13 and was merged into it.
Draft Section 19 became part of the proof of Cor 8.2.

**S3. Cited inputs whose exact statements the author should confirm.** All are standard, but the
draft's citations are imprecise:
1. U(4) and the Fricke involution W₄ preserve M_{k+1/2}(Γ₀(4)) and commute with T(Q²) for odd Q.
   The draft cites Choie–Kohnen 2018, a paper about L-functions. Kohnen 1980 (Math. Ann. 248) is the
   natural source. Please add proposition numbers.
2. Shimura–Niwa: the full-space lift of S_{k+1/2}(Γ₀(4)) lands in S_{2k}(Γ₀(2)). Equivariance at
   primes dividing t is cited to Purkait 2014, Prop. 3.2.
3. Guerzhoy's integral measure (Props. 1–2), used for the Kummer congruence in Lemma 11.1.
4. The exact form of the Radu–Sellers criterion: the six Δ* conditions and the definition of p*_{r′}.
   The rewrite restates the criterion explicitly so that a referee can check it against the source.
5. Filtration congruence (Katz 1973) and Sturm's theorem (Sturm 1987). These references were
   missing from the draft and have been added.

**S4. Results that depend on other authors' claims.** The separation of the packets from Ryan et
al.'s modules (draft Thms 12.6, 13.5 and Prop 20.7) uses their Table 5 eigenrelations at Q = 431
and 1999. These cannot be reproduced without their forms g₁₃, g₁₇. The rewrite (Prop 14.6(ii))
states the eigenrelations as an explicit hypothesis. Part (i), that R_p ∉ V_p, needs only
overpartition values and was verified.

**S5. Proofs that were tightened.**
* The four-dissection (Lemma 2.1) now has a complete proof.
* The holomorphic-lift proof (Thm 4.3) now explains why the evaluation point detects divisibility
  (a binary form vanishing at (16:1)). Remark 4.4 now states exactly why the sign ε_p is forced.
* Lemma 10.3 makes explicit why the finitely truncated support conditions describe the space with
  full support. This was the key subtle point in the double-centralizer argument.
* The cusp-order formula (Lemma 12.1) is now written out in full.

**S6. Nothing found that invalidates a theorem.** Each Sturm bound in the draft was recomputed and is
correct (Table 3.1 of the rewrite). So are the weight and normalization bookkeeping (k_p odd,
Q^{k_p−1} ≡ 1, Q^{2k_p−1} ≡ Q), the matrix-order claims, the densities 1/16 and 1/8, and the
exponent bound for GL_s(F_p).

## 4. Presentation problems and how the rewrite handles them

* **Overloaded symbols.** The draft used:
  p for both the prime and the overpartition function;
  T for Y−16F and for Hecke operators;
  U for a form, the U-operator and polynomial iterates;
  S for a cusp form and for an operator;
  G for basis forms, Ryan's forms, a Cohen combination and level-2 forms;
  V_p for a polynomial, a packet and a space;
  L_p for two different periods;
  R_p for an operator, Ryan's raised forms and a dimension bound;
  E_p for an idempotent and for Eisenstein series;
  N_p for a projector and an integer;
  H for Hurwitz series, Shimura images and a polynomial;
  k_p defined twice;
  "Table 4" for both the draft's table and Ryan's.
  The rewrite uses p̄(n) for overpartitions, Z = Y−16F, Φ_r for the iterates, 𝒰 and 𝒮 for the
  mod-23 forms, f_{13,λ} and f_{17,5} for level-2 models, Ψ_{p,λ} for Shimura images, 𝐕_p for
  packets, π_p for the idempotent, and ℋ_r and 𝔥 for the Cohen and Hurwitz series. A symbol index
  is in §2.9.
* **Undefined or late-defined objects.** The Hecke normalization (draft eq. 25) was used in §2 but
  defined in §5; Cohen numbers were defined only in §11; Hurwitz numbers, the plus space, the theta
  operator, filtration, W₄ and Sturm's theorem were never formally defined. All of these are now in
  §2, before first use.
* **Forward references.** Draft Remark 2.2, Lemma 2.1(iii) and Remark 2.9 referred to objects from
  §§10–13. They were removed.
* **Revision artifacts.** The rewrite removes all text of the following kinds: "unified revision 93",
  "corrected index-five lift", "previous calculation", "Correction to the previous audit", "fresh
  exact replay", "Revision 77", script names with version numbers (`_v89`, `_v91`, `_v92`), the
  "Present audit status / conditional specialization" ledger, "Outstanding priority tasks",
  repeated disclaimers that computations "supplement but do not replace" proofs, and the phrase
  "Ramsey-membership argument", which has no meaning in context.
* **Author-contributions statement.** The draft said "provenance and correctness of computational
  assistance require independent review before submission". This was an internal note and has
  been removed. **Add whatever AI-assistance disclosure your target journal requires.**
* **Structure.** The intro now states seven theorems (the lift, Wei's four families, mod 5, and the
  mod-13/17 packets). The 21 sections became 15, ordered by logical dependence.

## 5. Map from draft to rewrite

| Draft | Rewrite |
|---|---|
| Thm 3.2 (lift), Lemma 3.1, 3.3 | Thm 1.1 = Thm 4.3, Lemma 4.2, Lemma 4.6 |
| Thm 1.1 (mod 7), §4 | Thm 1.2, §5 |
| Thm 1.2 (mod 17), §5, Cor 5.1–5.2 | Thm 1.3, §6, Cor 6.2–6.3 |
| Thm 1.3 (mod 19), §6, Cor 6.1 | Thm 1.4, §7 (Prop 7.1 criterion), Cor 7.3 |
| §18 (mod 7 relations) | Prop 7.4, Cor 7.5 |
| Thm 1.4 (mod 23), §7, Cor 7.1, §19 | Thm 1.5, §8, Prop 8.1, Cor 8.2 |
| Thm 1.5, §8 (mod 5) | Thm 1.6 (strengthened), §9 |
| §§9, 10, 14, 15 (packets) | Thm 1.7, §10 (Thm 10.4 all-prime, Thm 10.6 periods, Tables 10.1–10.2) |
| §11 (Hurwitz) | §11 |
| §§12, 13, 16 (Shimura) | §12 |
| §17 (uniform period) | §13 |
| §20 (comparisons), Thms 12.6/13.5 | §14 (Lemma 14.1, Props 14.2–14.6) |
| §21 (reproducibility) | §15 and `verification/` |

## 6. Suggested next steps for the author

1. Confirm the citations in S3 against the sources and add proposition numbers.
2. Read the rewritten proofs of Thm 4.3, Lemma 10.3 / Thm 10.4 and Lemma 11.1 closely; these
   carry the main new arguments.
3. Decide how much of §14 (comparison with Ryan et al.) to keep. It is correct, but a journal
   referee may prefer a shorter version.
4. Consider splitting the paper. §§4–9 (the lift and Wei's conjectures) form a complete paper on
   their own; §§10–13 (packets, Hurwitz, Shimura) could be a second one.
