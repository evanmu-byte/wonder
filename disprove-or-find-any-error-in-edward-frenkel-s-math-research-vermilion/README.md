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
