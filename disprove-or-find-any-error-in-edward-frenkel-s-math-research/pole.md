# An exact pole left by the printed Bethe equation

On page 30 of [Frenkel–Reshetikhin, arXiv:math/9810055v5](https://arxiv.org/pdf/math/9810055v5#page=30), the authors state that (6.5) is equivalent to cancellation of the candidate poles in (6.4). The following example satisfies the printed (6.5) and leaves a simple pole. A second parameter value demonstrates the converse failure.

Use q = 1/2, one site N = 1, one root m = 1, site label r₁ = 2 and b₁ = 1. Then Δ = 2, Q(x) = 1 − x/w, and the explicit product for μ in (6.4) telescopes to μ(x) = 1/(1−x). Indeed, the numerator is the denominator with its initial factor omitted.

Let T(z) denote (6.4). Since Q(zq) has a simple zero at z = w/q, the pole test is P(w) = [Q(zq)T(z)] evaluated there. In this example,

    P(w) = {q² μ(w/q²)(1−q⁻²) + q⁻² μ(wq²)(1−q²)} / μ(w).

The left side of (6.5) is L(w) = q²(w−q⁻²)/(w−q²). The right side is −q⁻¹ = −2, since the product over other roots is empty.

| w | L(w) | Printed RHS | P(w) | At z = w/q |
|---|---:|---:|---:|---|
| 2/3 | −2 | −2 | 27/20 | Simple pole |
| 4/21 | 16 | −2 | 0 | Removable |

The μ values used in both rows are finite and nonzero, as are the denominators of L. This test uses ordinary rational functions and exact arithmetic. No eigenvector-existence assumption or numerical limit enters.

**Prior correction.** Frenkel and Hernandez explicitly flag the prefactor of the older (6.5) in their [discussion following (5.24)](https://arxiv.org/pdf/1308.3444v4#page=25). This example independently exhibits the failure of the older printed equivalence. It does not depend on identifying the twist conventions of the two papers. No claim of discovery priority is made.

Run `python3 pole.py`. It prints both rows and checks both directions for four rational q values between zero and one.
