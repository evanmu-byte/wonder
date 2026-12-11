"""Test Example 6.8 in finite-dimensional KR modules without using (6.28)."""
from fractions import Fraction as F
from itertools import product

from mode_range import current_modes, q_number


def sides(q, a, k, j, r):
    def f(index):
        # F=-x+_{-r} k_1 (rightmost factor acts first).
        cartan = q**(k-2*index)
        return -cartan * a**(-r) * q**(-2*r*(1-index))

    def y(index):
        return q_number(q, index+1)*q_number(q, k-index)

    yf = f(j)*y(j-1) if j > 0 else 0
    fy = y(j)*f(j+1) if j < k else 0
    actual = yf - q**2*fy
    _, phi = current_modes(q,a,k,j,-r)
    printed = q**(k-2*j)*phi
    return actual, printed, -printed/(q-1/q)


def main():
    actual, printed, repaired = sides(F(2),F(1),1,0,1)
    print(f"2D example: actual={actual}, printed={printed}, repaired={repaired}")
    assert (actual, printed, repaired) == (2,-3,2)
    checked = differing = 0
    for q,a,k,r in product(map(F,[2,'3/2']), map(F,[1,'-2/3']), range(1,7), range(1,8)):
        for j in range(k+1):
            actual, printed, repaired = sides(q,a,k,j,r)
            assert actual == repaired
            differing += actual != printed
            checked += 1
    print(f"All {checked} exact cases agree with the corrected coefficient; "
          f"{differing} disagree with the displayed one.")


if __name__ == "__main__":
    main()
