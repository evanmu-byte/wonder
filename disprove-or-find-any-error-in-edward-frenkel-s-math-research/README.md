# A sign check for two rank-one prefundamental actions

The explicit operators in Examples 3.15 and 3.16 of Edward Frenkel and David Hernandez, *Baxter’s Relations and Spectra of Quantum Integrable Models*, give the opposite sign from the displayed Cartan current in the first nonconstant mode. This calculation concerns the examples. It leaves the main Baxter relations open to separate verification.

**Reproduce** with Python 3 and no dependencies.

```sh
python3 check.py
```

## A one-vector witness

Work in Example 3.16 with q = 2, a = 1 and the vector v₀*. These parameters are allowed by §2.1. Write X for x⁺₁,₋₁ and Y for x⁻₁,₀. The example gives Yv₀* = −v₁*, Xv₁* = (2/3)v₀*, and Xv₀* = 0. Thus (XY − YX)v₀* = −(2/3)v₀*.

On the other hand, (6.28) with i = j = m = 1 gives [X,Y] = −φ⁻₁,₋₁/(q − q⁻¹). The displayed current on v₀* is 1 − z⁻¹. Its z⁻¹ coefficient is −1, so the right side acts as **+2/3**. The two scalars differ.

In Example 3.15 the corresponding positive-mode check uses [x⁺₁,₀, x⁻₁,₁] = φ⁺₁,₁/(q − q⁻¹). This relation also follows by applying the paper's involution in §2.1 to (6.28) at m = 1. On v₀* the printed shifts give **+2/3** while the coefficient of z in the displayed current gives **−2/3**. Example 3.5 supplies a sign-convention control and gives −2/3 on both sides.

## General coefficient

Put D = q − q⁻¹. In Example 3.15 the commutator coefficient at vⱼ* simplifies to a qʲ ([j+1]q − q⁻¹[j]q)/D = a q²ʲ/D, since the expression in parentheses is qʲ. The current requires its negative. For Example 3.16 the respective coefficients are −q²ʲ/(aD) and +q²ʲ/(aD). Flipping one shift sign in each example restores this commutator. This local calculation alone does not determine a unique correction or its implications elsewhere in the paper.

The checker composes the shifts in both orders using exact rational numbers, including the lower boundary v₋₁* = 0. It tests 144 choices of (q,a,j), with no upper truncation. The one-vector calculation is sufficient for the contradiction.

## Source versions

- [arXiv:1308.3444v4](https://arxiv.org/pdf/1308.3444v4), pp. 8, 10, 13 and 30, Examples 3.5, 3.15, 3.16 and (6.28).
- [Coauthor-hosted manuscript](https://webusers.imj-prg.fr/~david.hernandez/transfer-arxiv-replaced-v8.pdf), Examples 3.15–3.16 on p. 13 and the same relation numbered (6.29) on p. 30. The signs were checked on both rendered pages.
- [Journal record](https://doi.org/10.1215/00127094-3146282). The version-of-record typesetting has not been verified here.

The initially suspected endpoint error in arXiv (4.15) came from searchable text. The typeset endpoint is 2−2k, matching the final factor in Example 3.12 for rank one.
