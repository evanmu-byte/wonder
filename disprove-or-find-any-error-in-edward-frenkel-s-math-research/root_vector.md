# Rank-one root-vector normalization in Example 6.8

Example 6.8 on [p. 31 of arXiv:1308.3444v4](https://arxiv.org/pdf/1308.3444v4#page=31) gives two simultaneous formulas. Keeping the example's own normalization of the root vector, the Cartan-current term in the second formula needs the coefficient $-1/(q-q^{-1})$. The same pair of formulas occurs in the [coauthor-hosted copy](https://webusers.imj-prg.fr/~david.hernandez/transfer-arxiv-replaced-v8.pdf#page=31).

For $r>0$ put $X=x^+_{1,-r}$, $Y=x^-_{1,0}$, $K=k_1$ and $F=-XK$ as in the example. Since $KY=q^{-2}YK$, multiplication gives

$$
YF-q^2FY=(XY-YX)K=-\frac{\phi^-_{1,-r}K}{q-q^{-1}}.
$$

The last equality uses (6.28) only for strictly positive $m=r$, within its correct range. Example 6.8 gives $+\phi^-_{1,-r}K$. Rescaling a root vector is possible in principle, but here its normalization is part of the same displayed example.

For an independent witness that avoids using (6.28), take $q=2$, $a=k=r=1$ in the two-dimensional module of Example 3.12, and evaluate on $w_0$. We have $Yw_0=w_1$, $Fw_0=0$ and $Fw_1=-w_0/2$. The left side is therefore $2w_0$. The Cartan fraction on $w_0$ simplifies to $2(1-z/4)/(1-z)$. Its $z^{-1}$ coefficient at infinity is $-3/2$. Thus the displayed right side after moving $q^2FY$ to the left is $-3w_0$.

Run **python3 root_vector.py**. It reads no data and uses the rational-series routine in **mode_range.py**. All 756 tested cases agree with the repaired coefficient. All 756 disagree with the printed coefficient.

## Where the preceding commutator is used

The v4 TeX source labels (6.28) 'drinfeldun'. Its sole explicit label reference is in the proof of Lemma 6.7, where the modes in the preceding sentence are $x^+_{j,-m}$ for $0\le m\le r$. Restricting (6.28) to $m\ge0$ preserves that use. Example 6.8 exhibits a separate scalar discrepancy even at $r=1$. Lemma 6.7 itself allows unspecified coefficients, so this scalar mismatch does not refute that structural statement. The scope of the source search is explicit label references. [Versioned TeX source](https://arxiv.org/src/1308.3444v4)

