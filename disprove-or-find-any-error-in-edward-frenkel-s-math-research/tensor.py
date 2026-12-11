"""Two-site verification of arXiv:1308.3444v4 section 5.8 (Python 3)."""
from fractions import Fraction as F


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def scale(x, a):
    return [[x*entry for entry in row] for row in a]


def add(a, b):
    return [[x+y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def mul(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in columns] for row in a]


def kron(a, b):
    return [[x*y for x in row_a for y in row_b] for row_a in a for row_b in b]


def bracket(a, b):
    return add(mul(a,b), scale(-1, mul(b,a)))


def weight_zero(a, q):
    # Tensor order ++,+-,-+,--. Columns are the printed basis in that order.
    basis = [[0,1], [1,q**-2]]
    inverse = [[-q**-2,1], [1,0]]
    block = [[a[i][j] for j in (1,2)] for i in (1,2)]
    return mul(inverse,mul(block,basis))


def compute(q, order, x=F(1), y=F(1)):
    """x and y are the reciprocals of the two Y spectral parameters."""
    d = q-1/q
    ident = eye(2)
    k = [[q,0],[0,1/q]]
    kinv = [[1/q,0],[0,q]]
    f1 = [[0,0],[1,0]]
    f0 = [[0,q**-2],[0,0]]
    F1 = add(kron(f1,kinv),kron(ident,f1))
    F0 = add(kron(scale(x,f0),k),kron(ident,scale(y,f0)))
    K = kron(k,k)
    X = mul(F0,kron(kinv,kinv))   # x+_{-1}
    h1 = mul(K,bracket(X,F1))     # h_{-1}
    minus = F1                     # x-_{0}
    S = [eye(4)]                   # coefficients of K phi^-
    log_derivative = [scale(0,eye(4))]
    T = [ident]                    # T divided by its highest-weight eigenvalue
    for m in range(1,order+1):
        S.append(scale(-d,mul(K,bracket(X,minus))))
        term = scale(m,S[m])
        for i in range(1,m):
            term = add(term,scale(-1,mul(log_derivative[i],S[m-i])))
        log_derivative.append(term)  # -m D h_{-m}
        minus = scale(-1/(q+1/q),bracket(h1,minus))
    normalized_log = [scale(0,ident)]
    for m in range(1, order+1):
        h = scale(-1/(m*d),log_derivative[m])
        relative = add(weight_zero(h,q),scale(-h[0][0],ident))
        qm = (q**m-q**-m)/d
        normalized_log.append(scale(1/(qm*(q**m+q**-m)),relative))
        coeff = scale(0,ident)
        for i in range(1,m+1):
            coeff = add(coeff,scale(i,mul(normalized_log[i],T[m-i])))
        T.append(scale(F(1,m),coeff))
    lambda0 = F1[2][0]-q**-2*F1[1][0]
    return lambda0, weight_zero(h1,q), T


def main():
    for q in map(F,[2,3,'2/3']):
        lam, h, T = compute(q,10)
        assert lam == 1/q-q**-2
        assert h == [[1-q**-2,q-q**-3],[0,1-q**-2]]
        assert T[1] == [[-1/q,1-q**-2],[0,-1/q]]
        assert all(x == scale(0,eye(2)) for x in T[2:])
        if q == 2:
            print(f"lambda_0 = {lam} (printed 0)")
            print(f"h_(-1) upper-right = {h[0][1]} (printed {q-q**-4})")
            print(f"normalized T: z upper-right = {T[1][0][1]} "
                  f"(printed {(q-q**-4)/(q+1/q)})")
        for x, y in [(F(3),F(5)), (F(5),F(3)), (F(-1),F(2))]:
            _, _, T = compute(q,10,x,y)
            off_diagonal = y*(1-q**-2) + q**-3*(y-x)
            assert T[1] == [[-x/q,off_diagonal],[0,-y/q]]
            assert all(x == scale(0,eye(2)) for x in T[2:])
    print("Orders 2 through 10 vanish in all 12 parameter tests, including collisions.")


if __name__ == "__main__":
    main()
