"""Check the graded projective resolution in near_opers.md."""
from fractions import Fraction


def paths(vertex, length):
    if length == 0:
        return [""]
    arrows = (("x", 0), ("a", 1)) if vertex == 0 else (("b", 0),)
    return [
        arrow + rest
        for arrow, target in arrows
        for rest in paths(target, length - 1)
        if not (arrow == "a" and rest.startswith("b"))
    ]


def rank(columns, row_count):
    matrix = [[Fraction(col[i]) for col in columns] for i in range(row_count)]
    pivot = 0
    for j in range(len(columns)):
        candidate = next((i for i in range(pivot, row_count) if matrix[i][j]), None)
        if candidate is None:
            continue
        matrix[pivot], matrix[candidate] = matrix[candidate], matrix[pivot]
        for i in range(pivot + 1, row_count):
            factor = matrix[i][j] / matrix[pivot][j]
            matrix[i] = [a - factor*b for a, b in zip(matrix[i], matrix[pivot])]
        pivot += 1
    return pivot


def verify_resolution(max_degree):
    for degree in range(1, max_degree + 1):
        target = paths(0, degree)
        first = paths(0, degree - 1)
        second = paths(1, degree - 1)
        source = paths(0, degree - 2) if degree >= 2 else []
        images = ["x" + p for p in first] + [
            ("xx" + p[1:]) if p.startswith("b") else ("a" + p) for p in second
        ]
        d1 = [[int(word == image) for word in target] for image in images]
        d2 = []
        for word in source:
            before = first.index("x" + word)
            after = len(first) + second.index("b" + word)
            assert d1[before] == d1[after]
            d2.append([int(i == after) - int(i == before) for i in range(len(images))])
        assert rank(d2, len(images)) == len(source)
        assert rank(d1, len(target)) == len(target) == len(images) - len(source)


if __name__ == "__main__":
    verify_resolution(12)
    print("The ambient projective resolution is exact in graded path lengths 1–12.")
    print("See near_opers.md for the all-length proof and the Ext multiplication.")
