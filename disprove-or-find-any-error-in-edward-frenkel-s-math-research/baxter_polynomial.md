# Pole cancellation for the single-site polynomial in §5.7

We checked the explicit rank-one Kirillov–Reshetikhin example on pp. 25–26 of [Frenkel–Hernandez, arXiv:1308.3444v4](https://arxiv.org/pdf/1308.3444v4#page=26). Here the quantum space is one module of highest weight $N$, the weight index is $0\le j\le N$, and $v=u^2$. The polynomial satisfies the pole-cancellation test for all such $N,j$ over $\mathbb Q(q,v)$. The following argument derives this directly from the coefficients. It also explains why the sign discrepancy in the earlier displayed actions cannot by itself establish a failure of this later polynomial formula.

## The identity to test

Write $t=q^2$, $A=vq^N$, $B=t^{-N}$ and $C=t^j$. Example 5.13(i) gives the ratio of Drinfeld polynomials $P(q/z)/P(q^{-1}/z)=(z-1)/(z-B)$ for this module, by cancelling consecutive factors in the string in (3.12). A sufficient divisibility identity for cancellation of the factor $Q(z)$ in that example is

$$
AC(z-B)Q(z/t)+(z-1)Q(tz)
=\big[(A+C)z-(1+ABC)\big]Q(z).
$$

The fixed possible pole at $z=B$ is separate. Working with polynomial divisibility also avoids assumptions about distinct numerical roots.

For a second implementation, writing $Q(z)=\sum_i c_i z^i$ and equating coefficients gives

$$
c_0=(1-vq^{2j-N})^{-1},\qquad
\frac{c_i}{c_{i-1}}=
\frac{(vq^N-t^{i-1})(1-t^{j-i+1})}
{(1-t^i)(1-vq^{2j-N}t^{-i})}\quad(1\le i\le j).
$$

## Proof from the displayed sum

Put $H(x)=x^j Q(1/x)$ and $P_s(x)=\prod_{h=0}^{s-1}(x-t^h)$, with $P_0=1$. Write $H=\sum_{s=0}^j b_s P_s$. The term indexed by $r$ on p. 26 has $s=j-r$, because its $z$ dependence is $z^r\prod_{h=0}^{j-r-1}(1-zt^h)$.

In that term, the inner sum over $m$ is
$\sum_{m\ge r}{m\brack r}_q y^m=y^r/\prod_{h=0}^r(1-yq^{r-2h})$, where $y=vq^{-r-N+2j}$ and the Gaussian coefficients use symmetric $q$-integers as in the paper. This generating function follows by expanding the denominator as geometric series, or by the Gaussian binomial recurrence. Thus, with $s=j-r$,

$$
b_s=(q-q^{-1})^r\frac{[N-j+r]_q!}{[N-j]_q!}{j\brack r}_q
q^{rN-r(r+1)/2}
\frac{(vq^{-r-N+2j})^r}{\prod_{h=0}^r(1-vq^{-N+2j-2h})}.
$$

Set $U_s=(1-Ct^{-s})(1-ABt^s)$ and $D_s=A(1-Bt^{s-1})(1-t^s)$. Dividing consecutive coefficients in this expression gives $U_{s-1}b_{s-1}=D_s b_s$ for $1\le s\le j$. Notice that $D_0=0$ and $U_j=0$.

In reciprocal coordinates the desired identity reads $\mathcal L H=0$, where
$$
\mathcal L H=A(1-Bx)H(tx)+C(1-x)H(x/t)
-\big[A+C-(1+ABC)x\big]H(x).
$$

Using $xP_s=P_{s+1}+t^sP_s$, $(1-x)P_s(x/t)=-t^{-s}P_{s+1}$ and $P_s(tx)=t^sP_s+t^{s-1}(t^s-1)P_{s-1}$, we obtain
$$
\mathcal L P_s=U_sP_{s+1}+(t^sU_s-D_s)P_s-t^{s-1}D_sP_{s-1}.
$$
At $s=0$ the last term is zero. The coefficient of $P_s$ in $\mathcal L H$ vanishes by the two consecutive coefficient relations. At the upper boundary $U_j=0$ removes the $P_{j+1}$ term. This proves the identity, including $j=0$, as a rational-function identity wherever the coefficients are defined.

## Reproduce

Run **python3 baxter_polynomial.py**. It computes the p. 26 sum, builds the polynomial independently from the monomial recurrence, and takes the remainder in the divisibility test. All 396 rational test cases agree exactly, with $1\le N\le8$, all $0\le j\le N$, three values of $q$ and three of $v$. The argument above covers all $N,j$ for generic parameters; the test count is a check on its implementation.
