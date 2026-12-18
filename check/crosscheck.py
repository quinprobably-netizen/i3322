"""Independent check of a curve using exact joint outcome probabilities."""
import csv
from fractions import Fraction as Q
import json
import sys


def verify(data, curve=None):
    state = data["state"]
    d = len(state)
    order = sorted(range(d), key=lambda i: -abs(state[i]))
    standalone = curve is None
    if standalone:
        curve = [dict(dimension=i+1) for i in range(d)]
    assert d > 0 and len(curve) == d
    assert len(data["A"]) == len(data["B"]) == 3
    assert all(type(x) is int for x in state)

    def projector(rows):
        assert len(rows) == d and all(len(row) == d for row in rows)
        m = {(i, j): Q(v) for i, row in enumerate(rows)
             for j, v in enumerate(row) if v and Q(v)}
        for (i, j), val in m.items():
            assert m[j, i] == val
        square = {}
        for (i, k), x in m.items():
            for (l, j), y in m.items():
                if k == l:
                    square[i, j] = square.get((i, j), 0) + x*y
        assert m == {k: v for k, v in square.items() if v}
        return m

    a, b = [[projector(rows) for rows in data[key]] for key in ("A", "B")]
    for size, row in enumerate(curve, 1):
        kept = set(order[:size])
        norm = sum(state[i]**2 for i in kept)
        assert norm > 0

        def marginal(m):
            return sum(Q(state[i]**2, norm)*m.get((i, i), 0) for i in kept)

        def joint(x, y):
            return sum(Q(state[i]*state[j], norm)*v*y.get((i, j), 0)
                       for (i, j), v in x.items() if i in kept and j in kept)

        u, v, w = map(marginal, a)
        r, s, t = map(marginal, b)
        p, q, h, j, k, l, m, n, _ = (joint(x, y) for x in a for y in b)
        # The two independent probability decompositions in truncation.md.
        top = [r-p, u-q, v-j, u-h, l, s-k, w-m, 1-w-s+n]
        bottom = [1-u-r+p, 1-v-s+k, 1-u-t+h, t-l, s-n, q, j, m]
        assert min(top + bottom) >= 0 and sum(top + bottom) == 4
        score = 1 - sum(top)
        assert int(row['dimension']) == size
        if standalone:
            units = score * 10**14 // 1
            sign = "-" if units < 0 else ""
            whole, frac = divmod(abs(units), 10**14)
            row['score_floor'] = f"{sign}{whole}.{frac:014d}"
        else:
            assert 0 <= score - Q(row['score_floor']) < Q(1, 10**14)
        if size == d:
            full = score
            full_norm = norm
        row['mass'] = norm
        row['score'] = score
    for row in curve:
        tail = 1 - Q(row['mass'], full_norm)
        assert (full - row['score'])**2 <= 16*tail
    if standalone:
        print("dimension,score_floor")
        for row in curve:
            print(row['dimension'], row['score_floor'], sep=",")
    else:
        print(f'Agreement on all {d} dimensions, probability bounds and truncation checks.')


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without Python optimization to enable assertions.")
    with open(sys.argv[1]) as witness:
        data = json.load(witness)
    if len(sys.argv) == 2:
        verify(data)
    else:
        with open(sys.argv[2]) as curve:
            verify(data, list(csv.DictReader(curve)))
