"""Exact checks of three rank-one actions in arXiv:1308.3444v4."""
from fractions import Fraction as F
from itertools import product


def q_integer(q, n):
    return (q**n - q**(-n)) / (q - 1/q)


def commutator(up, down, j):
    """Coefficient of [up, down] v_j for shifts by +1 and -1."""
    down_then_up = down(j) * up(j-1) if j else 0
    up_then_down = up(j) * down(j+1)
    return down_then_up - up_then_down


def sides(q, a, j):
    d = q - 1/q
    # Example 3.5 has x+ lowering the basis index, x- raising it.
    def up35(n):
        return -a * q**(-n) * q_integer(q, n+1) / d

    def down35(n):
        return F(1) if n else F(0)

    # Example 3.15 reverses those shifts.
    def up315(n):
        return q**(2*n)

    def down315(n):
        return -a * q**(1-n) * q_integer(q, n) / d

    # Example 3.16 has x- raising, x+ lowering the index.
    def up316(n):
        return -q**(2*n)

    def down316(n):
        return q**(1-n) * q_integer(q, n) / (a*d)

    return {
        "3.5": (-commutator(up35, down35, j), -a*q**(-2*j)/d),
        "3.15": (commutator(up315, down315, j), -a*q**(2*j)/d),
        "3.16": (-commutator(up316, down316, j), q**(2*j)/(a*d)),
    }


def main():
    for example, (lhs, rhs) in sides(F(2), F(1), 0).items():
        print(f"Example {example}: commutator = {lhs}, current predicts {rhs}")
    count = 0
    for q, a, j in product(map(F, [2, 3, '2/3', '-3/2']),
                            map(F, [1, -2, '3/5']), range(12)):
        values = sides(q, a, j)
        lhs, rhs = values["3.5"]
        assert lhs == rhs
        for example in ("3.15", "3.16"):
            lhs, rhs = values[example]
            assert lhs == -rhs and lhs != rhs
        count += 1
    print(f"{count} exact parameter/index triples: 3.5 agrees; 3.15 and 3.16 have opposite signs.")


if __name__ == "__main__":
    main()
