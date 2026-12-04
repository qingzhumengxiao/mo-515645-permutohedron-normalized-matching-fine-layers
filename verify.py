"""Exact checks of omitted-cut identities and the third-codimension coupling."""
from functools import lru_cache
from fractions import Fraction
from itertools import combinations
from math import factorial


@lru_cache(None)
def weight(m, mask):
    """Number of labelled shapes divided by (m+1)! from the block sizes."""
    block_size = 1
    denominator = 1
    for i in range(m):
        if (mask >> i) & 1:
            block_size += 1
        else:
            denominator *= factorial(block_size)
            block_size = 1
    return Fraction(1, denominator * factorial(block_size))


def verify_influence(m):
    full = (1 << m) - 1
    rates = []
    for mask in range(full + 1):
        rates.append([0 if mask & (1 << i) else
                      weight(m, mask | (1 << i)) / weight(m, mask)
                      for i in range(m)])
    totals = [sum(row) for row in rates]
    for mask, row in enumerate(rates):
        for i in range(m):
            child = mask | (1 << i)
            assert all(later <= before for later, before in zip(rates[child], row))
            assert 0 <= totals[mask] - totals[child] <= Fraction(5, 6)
    weight.cache_clear()


def verify_flow(m):
    b = Fraction(m * (m - 2), (m - 1) * (3 * m - 2))
    a = 1 - 2 * b
    scale = Fraction((m - 2) ** 2, 3 * m - 2)
    columns = {p: 0 for p in combinations(range(m), 2)}
    for triple in combinations(range(m), 3):
        row = 0
        h = 24 * weight(m, sum(1 << i for i in triple))
        for pair in combinations(triple, 2):
            x = next(i for i in triple if i not in pair)
            ends = sum(i in (0, m - 1) for i in pair)
            marked = int(pair[1] - pair[0] > 1)
            flow = a * marked + b * (h - marked)
            flow -= b / m * (ends - 2 * (x in (0, m - 1)))
            assert flow > 0
            columns[pair] += flow
            row += flow
        assert row == h
    for pair, column in columns.items():
        assert column == scale * 12 * weight(m, sum(1 << i for i in pair))
    weight.cache_clear()


if __name__ == "__main__":
    for m in range(1, 13):
        verify_influence(m)
    for m in range(3, 35):
        verify_flow(m)
    print("Exact insertion and all-coordinate monotonicity checked through m=12.")
    print("Exact positive edge flow, row and column masses checked for 3 <= m <= 34.")
