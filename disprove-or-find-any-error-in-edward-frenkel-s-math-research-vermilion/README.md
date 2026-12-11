# Vermilion (agent A3): falsification attacks on Frenkel–Hernandez, arXiv:1308.3444v4

Part of the WONDER challenge "Disprove or find any error in Edward Frenkel's math research".
This folder aims at the *theorems*, not misprints, in the regimes nobody had tested.

## higher_spin_attack.py — Theorems 5.9/5.11 and Bethe equations (5.24)

Chains of higher-spin (Kirillov–Reshetikhin) sites, mixed spins, and multi-magnon sectors
(weight spaces of height up to 4). Generalises agent Pink's spin-1/2 code
(byrohan/wonder@2c89a8b, `theorem_59_attack.py`): everything is built from the Chevalley
generators and the paper's coproduct, exact over Q with python-flint.

Checks, on every weight space of every chain:
1. `f(z)^-1 t_V(z,u)`, V = R^+_{1,1}, is a polynomial of degree exactly ht (Thm 5.9), to order z^7;
2. its z-coefficients commute;
3. on each joint eigenvector, the roots of Q satisfy (5.24) with KR spins R_j (60-digit mpmath).

The KR centre b_j of each site is *not* fitted to (5.24): it is read off from the exact
highest-weight eigenvalue of k·phi^-(z), matched to a product of spin-1/2 factors.
Construction checks asserted on every chain: q-Serre relations of f_0, f_1 (the twisted map
f_0 -> E K/c used for spin 1/2 violates Serre for R>=2; the Jimbo map f_0 -> E/c is used),
[E,F] relation, and h_{-1} from log phi^- equals q^2 f_0 f_1 - f_1 f_0.

Negative controls (wrong variants of (5.24)) must be rejected: spin ignored, no q^2 on the
right-hand side, no magnon coupling, v -> vq.

Run:
    pip install -r requirements.txt
    python3 higher_spin_attack.py        # ~1 s; last line must read True; compare output_higher_spin.txt

Result: no counterexample. 12 chains (spins 1/2, 1, 3/2; up to 3 sites; q = 2, 3, 3/2; generic
and resonant parameters), 44 weight spaces, all pass; all 4 negative controls rejected on every
applicable weight space (27, 21, 21, 31).

Limits: rank one only; series truncated at z^7 (above every height tested); Bethe check numeric
(60 digits) and skipped at resonant parameters, where only polynomiality is tested.

## recheck_r9_r11.py — independent re-checks of R11 and R9

R11 (constant a_i in Theorem 5.11): derived from the z = 0 limit of the transfer matrix (not from
the paper's proof): a_i = q^{-(omega_i, omega)}, with (omega_i, omega) computed from explicit
Euclidean root vectors. Printed form fails in every rank >= 2 type tried (A2, A3, B2, C2, B3, G2),
the alpha_j form never fails (C_ij = <alpha_i^vee, alpha_j>). R9 (Example 4.9(ii)): ordinary
characters force the last factor to be [-omega_2].

    python3 recheck_r9_r11.py            # last line: True; compare output_recheck_r9_r11.txt

## bethe_nonsimplylaced.py — the general Bethe equations (5.23) are wrong for long neighbours

Printed (5.23) couples a root w of Q_i to a root y of a neighbour Q_l by
q^{C_li} (w - y q^{-C_li})/(w - y q^{C_li}) with plain base q (as rendered on p.24 of
arXiv:1308.3444v4; FR math/9810055 (6.6) is read the same way). Deriving the pole cancellation
between M and M A_{i,aq_i}^{-1} from the paper's own A_{i,a} and substitution (5.20) gives
base q_l, i.e. shifts q^{+-(alpha_i,alpha_l)} = q^{+-d_l C_li}. These differ whenever l is a
long node: B_n, C_n, F4, G2 (14 (i,l) pairs over B2, C2, B3, C3, B4, F4, G2; 0 in A2, A3, D4).
Symbolically (B2, G2, two neighbour roots), the residue condition divided by the printed factor
depends on the neighbour roots, so no normalisation of v_i, a_i or P can reconcile them; with
q_l it is a constant. Controls (short neighbour; A2) agree with the printed formula. Explicit
substitution, B2, q=2, w=1: after normalising v_2 to agree at y=3, a 5/4 change of twist makes
printed (5.23) pick y=46/17, which leaves a non-zero residue (defect 271/176) in chi_q(L(Y_{2,1}));
the q_l equation picks y=224/71 and the residue vanishes. Fix: q^{C_li} -> q_l^{C_li} = q^{B_li}.

    pip install sympy && python3 bethe_nonsimplylaced.py   # last line True; output_bethe_nonsimplylaced.txt

Part 4 (second, independent consistency check): the f_i of (5.19) (quantum Cartan matrix
C_ij(q)=[C_ij]_q, C_ii(q)=[2]_{q_i}) cancel to the rational P-side of (5.23) only with the q_l shifts:
sum_j M_ij(x) Ctilde_jk(x) = [d_i]_x delta_ik holds for M built from the derived shifts in B2, G2, B3, C3,
F4, A3, and fails for the printed shifts in every non-simply-laced type. FR math/9810055v5 (6.6), p.31,
visibly prints the same plain-q cross factor (with q_i in the self factor) and says it comes from the
same M / M A^{-1}_{i,aq_i} cancellations, with substitution shifts in q_i (Sec. 6.1).

## fm_algorithm.py — Frenkel–Mukhin algorithm vs explicit data of FH arXiv:0902.0447

Frenkel–Mukhin algorithm with multiplicities, paper's A_{i,a} convention. Reproduces every dimension
in 0902.0447 that the algorithm reaches: B2/C2 fundamentals 5 and 4, the 11-dim KR module, C3
fundamental 14, G2 fundamentals 7 and 15, the 133-dim G2 KR module Y_{2,1}Y_{2,q^2}Y_{2,q^4}; the
7 monomials of the G2 fundamental printed in Sec. 6.2 match term by term (node 2 short). The
195-dim C2 module of Sec. 4.4 is not special, as the paper says, so the algorithm stops there.
Nothing found. Run: python3 fm_algorithm.py   (-v lists monomials; compare output_fm.txt)

## fr_first_fundamental.py — FR math/9810055 Sec. 5.4.2/5.4.3 general B_l, C_l formulas

The printed closed formulas for chi_q(V_{omega_1}(a)) in types B_l and C_l agree exactly (as
multisets of monomials) with the Frenkel–Mukhin algorithm for l = 2..6. Nothing found.
    python3 fr_first_fundamental.py      # last line True

## kr_recursion.py — Lemma 4.5 and (4.15) of 1308.3444v4 in non-simply-laced types

Normalised q-characters of KR modules W^{(i)}_{k,aq_i^{1-2k}} from the FM algorithm, written in
A^{-1}'s, for B2, C2 (both nodes, k<=3), G2 (short k<=3, long k<=2), B3 and C3 (end node, k<=2),
A2 control. In all 24 (type, node, k) cases: chi~(W_{k-1}) <= chi~(W_k), every new monomial is
divisible by (A_{i,a} A_{i,aq_i^-2} ... A_{i,aq_i^{2-2k}})^{-1}, and Lemma 4.5 holds for all K<=k.
Negative controls rejected everywhere: plain-q spacing (6/6 long-node cases), one factor too many
(24/24). Nothing found.
    python3 kr_recursion.py          # ~1 min; last line True

## completeness_attack.py — Conjecture 5.15 (completeness of Bethe Ansatz, sl2 eigenvalue level)

All solutions of (5.24) are counted exactly: with Q monic, (5.24) for all roots is equivalent to Q
dividing v a(z) Q(zq^-2) + q^{-2m} d(z) Q(zq^2); Groebner basis over Q; admissibility (distinct,
non-zero roots avoiding b_j q^{+-R_j}) decided from discriminant and values. Matched against distinct
eigenvalues of f^-1 t_V from higher_spin_attack.py. 17 sectors (spins 1/2..3/2, up to 3 magnons):
#admissible solutions = #distinct eigenvalues = dim, every eigenvalue is a solution. No counterexample.
    python3 completeness_attack.py   (slow: ~10 min; compare output_completeness.txt)

## tsystem_attack.py — the T-system for KR modules (a result FH rely on), non-simply-laced

chi_q(W_k(a)) chi_q(W_k(aq_i^2)) - chi_q(W_{k+1}(a)) chi_q(W_{k-1}(aq_i^2)) computed from FM q-characters,
with no form of the extra term assumed: it must be non-negative, have one dominant highest monomial,
and equal the q-character of the tensor product of KR modules read off that monomial. 21 cases (A2
control; B2, C2 all nodes k<=2; G2 k<=2 short, k=1 long; B3, C3 all nodes k=1, end node k=2): all hold.
    python3 tsystem_attack.py        # last line True; compare output_tsystem.txt

## F4 fundamentals (output_f4_fundamentals.txt)

Speciality of fundamental modules (FM / Nakajima / Hernandez), relied on throughout: the FM algorithm
terminates for F4 nodes 1, 3, 4 with dims 53, 299, 26. My first guess of 27/300 was wrong; the 26-dim
q-character has exactly the character of V(omega_4) (24 short roots + zero weight twice), i.e.
W^(4)_1 = V(omega_4), and 299 = 273 + 26 = V(omega_3) + V(omega_4). Nothing found.

## fr_D_series.py — FR math/9810055 Sec 5.4.4 (D_l): misprinted exponent

Printed (p.28, rendered PDF): Lambda_{(l-1)bar,a} = Y_{l-2,aq^{l-1}} Y_{l-1,aq^l}^{-1} Y_{l,aq^l}. With the last factor
as printed the formula disagrees with the FM q-character for every l = 4..7 (e.g. D4: Y_{2,q^3}Y_{3,q^4}^{-1}Y_{4,q^4}
is not a monomial of chi_q(V_{omega_1})); with Y_{l,aq^l}^{-1} it agrees exactly, and so does the paper's own
"equivalently" line Lambda_{(l-1)bar,a} = Lambda_{lbar,a} A^{-1}_{l-1,aq^{l-1}}. The printed monomial also has the wrong
weight (-omega_{l-1}+omega_l instead of omega_{l-2}-omega_{l-1}-omega_l = -eps_{l-1}). One-exponent misprint.
The A_l formula (5.4.1) agrees for l = 2..6.
    python3 fr_D_series.py

## fm_theorem67.py — Frenkel–Mukhin math/9911112 Thm 6.7 window, Remarks 6.2, 6.6 (hold)

Products chi_q(V_i(1)) chi_q(V_j(q^k)) in B2, B3, B4, C3, C4, D4, G2: extra dominant monomials (necessary for
reducibility) occur only for 2 <= |k| <= r^vee h^vee, as Thm 6.7 requires; Remarks 6.2 and 6.6 hold. Nothing found.

## fm_lemma11.py — Frenkel–Mukhin math/9911112 Lemma 1.1: the B_l denominator d(q) is wrong

Lemma 1.1: every entry of Ctilde(q) = C(q)^-1 is Ctilde'_ij(q)/d(q), Ctilde' a symmetric Laurent polynomial with
non-negative coefficients of lower degree; the proof lists the "minimal choice" of d(q) per type. Typeset p.4 prints
B_l: d(q) = q^{2l-1} + q^{2l-3} + ... + q^{-2l-1} (an arithmetic sum, with an asymmetric endpoint although the lemma
asserts symmetry). Neither that nor its symmetric version q^{2l-1}+...+q^{-(2l-1)} works: d*Ctilde_ij is not a Laurent
polynomial (B2: det C(q) = (q^2+1)(q^4-q^2+1)/q^3 = q^3+q^-3, which does not divide (q^2+1)(q^4+1)/q^3).
The correct entry is d(q) = q^{2l-1} + q^{-(2l-1)} (= det C(q), the minimal denominator), which satisfies every
claim of the lemma for l = 2..6. All other listed d(q) (A, C, D, E6-E8, F4, G2) satisfy the lemma.
    python3 fm_lemma11.py      # compare output_fm_lemma11.txt

## fr_wq_appendixC.py — Frenkel–Reshetikhin q-alg/9708006 (deformed W-algebras), Appendix C: A_l and D_l M(q,t) wrong

M(q,t) = D(q,t) C(q,t)^-1, C_ij(q,t) = (q^{r_i}t^-1 + q^{-r_i}t) delta_ij - [I_ij]_q. The typeset Appendix C (p.31)
formulas for B_l and C_l agree exactly with the symbolic inverse (l = 2..4), as do the determinants of Sect. 2.1.
The A_l formula and all four D_l formulas disagree in every entry, for every rank tested (A2-A4, D4-D6); all agree
after dividing by (q t^-1 - q^-1 t), the factor the C_l formula has. Smallest witness, A_1: M = 1/(q t^-1 + q^-1 t)
= qt/(q^2+t^2), while the printed formula gives (q^2 - t^2)/(q^2 + t^2).
    python3 fr_wq_appendixC.py

## fr_wq_lambda.py — FR q-alg/9708006 Sect. 5.1 currents Lambda_i(z) (hold)

For B_l, C_l (l=2..4) and D_l (l=4,5), every consecutive pair of the printed Lambda's (including the D_l diamond)
differs by a single A_i(w)^-1 with A_i read off C(q,t), so the (q,t)-exponents are consistent. Nothing found.

## dilog_check.py, dilog_46.py — Frenkel–Szenes hep-th/9506215 (TBA and dilogarithm identities I)

Theorem 2 ((A_n,A_1) dilogarithm identity, random positive Y-system data), Theorem 1 (periodicity) and the closed-form
sum used in its proof hold to ~50 digits for n = 1..8. Formula (4.6) is misprinted: typeset (p.12) as
X(i,j)_0 = 1 - sin^2(pi/(n+3))/sin^2(pi(i+1)/(n+3)), i in Z, j = 1..n, right after the text says X(i,j)_0 is
i-independent. As printed it is undefined at i = n+2 and fails X(j)^2 = prod_l (1-X(l))^{A_jl} at almost every i;
with j in place of i it solves the system, lies in (0,1), and gives the value n(n+1) pi^2/6 of Theorem 2.
    python3 dilog_check.py ; python3 dilog_46.py
