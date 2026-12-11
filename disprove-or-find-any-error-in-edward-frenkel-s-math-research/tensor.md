# Two fundamental factors and the off-diagonal entry on p. 27

In [Frenkel–Hernandez, arXiv:1308.3444v4, §5.8](https://arxiv.org/pdf/1308.3444v4#page=27), the first negative Cartan mode on the zero-weight space has an incorrect off-diagonal entry. At $q=2$ the entry is $15/8$ and the manuscript gives $31/16$. This changes the linear coefficient of the normalized transfer matrix on that page from $31/40$ to $3/4$. The degree-one conclusion survives. The [coauthor-hosted manuscript](https://webusers.imj-prg.fr/~david.hernandez/transfer-arxiv-replaced-v8.pdf#page=27) gives the same entries.

## Direct computation in the paper's basis

On the two-dimensional fundamental $L(Y_{1,1})$ take $w^-=f_1w^+$. Write the tensor states as $++,+-,-+,--$. On one factor $k_1$ acts with eigenvalues $q,q^{-1}$, and $f_0w^-=q^{-2}w^+$ with $f_0w^+=0$. To obtain this normalization, set $k=1,a=q$ in Example 3.12 (highest monomial $Y_{1,aq^{-1}}$) and use $f_0=x^+_{1,-1}k_1$ from Example 2.1.

Apply the coproduct on p. 8, $F_i=f_i\otimes k_i^{-1}+1\otimes f_i$, using $k_0=k_1^{-1}$. Set $e_1=-+$, $e_2=+-$, and $H=q^2F_0F_1-F_1F_0$ as on p. 27. The products can be checked from these four transitions:

| State | $F_1$ | $F_0$ |
|---|---|---|
| $++$ | $q^{-1}e_1+e_2$ | $0$ |
| $e_1$ | $--$ | $q^{-1}(++)$ |
| $e_2$ | $q(--)$ | $q^{-2}(++)$ |
| $--$ | $0$ | $q^{-2}e_1+q^{-3}e_2$ |

Thus $He_1=(1-q^{-2})e_1$ and $He_2=(q-q^{-3})e_1+(1-q^{-2})e_2$. The paper uses the basis $(e_1,q^{-2}e_1+e_2)$. Adding a multiple of the first basis vector to the second preserves the off-diagonal entry here because the diagonal entries coincide. The result is $a_1=q-q^{-3}$, whereas the manuscript has $q-q^{-4}$. In the same basis $F_1(++)$ has coordinates $(q^{-1}-q^{-2},1)$, so the printed $\lambda_0=0$ also fails.

Example 5.6 shows that the linear coefficient of the normalized $T_1(z)$ has off-diagonal entry $a_1/(q+q^{-1})=1-q^{-2}$. Dividing by the scalar eigenvalue on the highest vector does not affect this off-diagonal coefficient. This argument for the error needs only four applications of the coproduct.

## Recovering the full normalized matrix

An independent way to resolve the degenerate eigenvalue is to separate the two spectral parameters. Let $x,y$ be their reciprocals, so the single-factor $f_0$ coefficients become $q^{-2}x,q^{-2}y$. In the unsheared basis $(e_1,e_2)$ the calculation above gives
$$
H=\begin{pmatrix}y-q^{-2}x&(q-q^{-3})y\\0&x-q^{-2}y\end{pmatrix}.
$$
For generic $x\ne y$ the eigenvalues are distinct. The normalized $T_1(z)$ commutes with $H$. Proposition 5.8 gives its two eigenvalues $1-zx/q$ and $1-zy/q$ (lower one of the two fundamental factors). Their assignment is fixed by the first-order term from Example 5.6. Commuting with $H$ then fixes the off-diagonal entry as the difference of these eigenvalues times $H_{12}/(H_{11}-H_{22})$, which simplifies to $zy(1-q^{-2})$.

Each series coefficient is regular in $x,y$ at $x=y=1$. For example, the construction in the checker obtains the modes using tensor-generator matrices and divisions only by scalars in $q$ and the mode index. Evaluating at $x=y=1$ gives $(1-z/q)I+z(1-q^{-2})E_{12}$. The shear to the paper's basis again leaves this matrix unchanged. This argument uses the eigenvalue statement of Proposition 5.8, independently of the example's off-diagonal computation.

## Reproduce

Run **python3 tensor.py**. The checker constructs four-dimensional coproduct matrices, derives higher negative modes via the Drinfeld commutator, takes the formal logarithm of the Cartan current, then exponentiates its normalized series using Example 5.6. It checks through order 10 for 12 rational parameter triples including both distinct and coincident spectral parameters. The first-order contradiction itself requires no truncation assumption.
