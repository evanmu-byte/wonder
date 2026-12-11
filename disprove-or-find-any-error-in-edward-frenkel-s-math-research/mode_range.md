# Range of the commutator identity (6.28)

Equation (6.28) of the [arXiv manuscript](https://arxiv.org/pdf/1308.3444v4#page=30) quantifies over every integer m. Its formula fails for m = −1. The same quantifier appears in the [coauthor-hosted manuscript](https://webusers.imj-prg.fr/~david.hernandez/transfer-arxiv-replaced-v8.pdf#page=30), numbered (6.29) there.

Take the two-dimensional rank-one module in [Example 3.12, p. 12](https://arxiv.org/pdf/1308.3444v4#page=12), with k = a = 1 and q = 2. In its basis (w₀,w₁) one has x⁻₁,₀w₀ = w₁, x⁺₁,₁w₁ = w₀ and x⁺₁,₁w₀ = 0. Hence the coefficient of w₀ in [x⁺₁,₁,x⁻₁,₀]w₀ is 1.

At m = −1 the right side of (6.28) is zero. Its Kronecker delta vanishes and §2.1 (p. 8) explicitly sets the positive-index modes of the negative Cartan current to zero. Thus the printed range includes a counterexample. The displayed simplification is valid for m ≥ 0. To use all integers, replace the delta-times-k term with the positive current mode at index −m, which includes k at index zero.

## Exact finite-dimensional check

Run `python3 mode_range.py` with Python 3. The script computes the shift commutator from Example 3.12 and independently extracts the coefficients of its rational Cartan current by power-series division at zero and infinity. It checks 720 parameter/basis/mode combinations, including both endpoints of each module. All satisfy the full current relation and the printed formula for nonnegative m. All 320 tested negative-index cases disagree with the printed simplification. The single two-dimensional witness proves the range issue without relying on the parameter grid.

This concerns the stated range of a preliminary identity in §6.5. The example does not establish a failure of the theorem proved in that section.
