"""Exact test of pole cancellation in Frenkel–Reshetikhin (6.4) and (6.5)."""
from fractions import Fraction as F


def mu(z):
    # r=2, b=1: (z*q^4;q^4)_infty / (z;q^4)_infty telescopes.
    return 1/(1-z)


def numerator_at_pole(q, w):
    # m=N=1, r=2 gives Delta=2, Q(x)=1-x/w and pole z=w/q.
    # Multiply (6.4) by Q(z*q), leaving its common mu(z*q) denominator.
    def Q(x):
        return 1-x/w
    return (q**2 * mu(w*q**-2) * Q(w*q**-2)
            + q**-2 * mu(w*q**2) * Q(w*q**2)) / mu(w)


def bethe_left(q, w):
    return q**2 * (w-q**-2) / (w-q**2)


def solve_left(q, target):
    # Cross-multiply L(w)=target, so w*(q^2-target)=1-target*q^2.
    return (1-target*q**2) / (q**2-target)


def main():
    q = F(1, 2)
    printed_rhs = -q**-1
    for description, w in [
        ("Root of printed (6.5)", solve_left(q, printed_rhs)),
        ("Root of (6.4) cancellation", solve_left(q, q**-4)),
    ]:
        pole_test = numerator_at_pole(q, w)
        lhs = bethe_left(q, w)
        print(f"{description}: w={w}, (6.5) LHS={lhs}, RHS={printed_rhs}, "
              f"Q(z*q) times (6.4) at z=w/q gives {pole_test}")
    for q in (F(1, 2), F(2, 3), F(3, 5), F(3, 4)):
        printed = solve_left(q, -q**-1)
        cancelling = solve_left(q, q**-4)
        assert bethe_left(q, printed) == -q**-1
        assert numerator_at_pole(q, printed) != 0
        assert numerator_at_pole(q, cancelling) == 0
        assert bethe_left(q, cancelling) != -q**-1
    print("Both implications of the printed equivalence fail for four rational q values.")


if __name__ == "__main__":
    main()
