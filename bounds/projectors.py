"""Recheck the symmetry-reduced certificate directly in the yes projectors.

No solver or code from check.py. Use integers for the polynomial identity
and exact Schur complements, starting at the bottom right, for positivity.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import groupby
import json
from math import lcm
from pathlib import Path


def matrix(rows):
    n = len(rows)
    for i, row in enumerate(rows):
        if len(row) != n-i or any(type(v) is not int for v in row):
            raise ValueError("invalid integer triangle")
    return [[rows[min(i,j)][abs(i-j)] for j in range(n)] for i in range(n)]


def check_positive(m):
    # Completing the last square leaves the Schur complement.
    a = [list(map(Fraction, row)) for row in m]
    while a:
        row = a.pop()
        pivot = row.pop()
        if pivot <= 0:
            raise ValueError("nonpositive Schur pivot")
        for r in a:
            factor = r.pop()/pivot
            for j, x in enumerate(row):
                r[j] -= factor*x


def projector_poly(element):
    # 1,2,3 are Alice's yes projectors. -1,-2,-3 are Bob's.
    out = defaultdict(int)
    for coeff, a, b in element['poly']:
        if type(coeff) is not int or any(type(i) is not int or not 1 <= i <= 3 for i in a+b):
            raise ValueError("bad term")
        terms = {(): coeff}
        for x in a + [-j for j in b]:
            # Multiply by the reflection 2P - I, without simplifying P² yet.
            new = defaultdict(int)
            for w, k in terms.items():
                new[w+(x,)] += 2*k
                new[w] -= k
            terms = new
        for w,k in terms.items():
            out[w] += k
    return [(w,k) for w,k in out.items() if k]


@cache
def product(word):
    # Stable partition by party. Within a party only collapse P P to P.
    return tuple(i for i,_ in groupby(sorted(word, key=lambda v: v < 0)))


def verify(data):
    beta = Fraction(data['beta'])
    scale = lcm(beta.denominator, *(block['den'] for block in data['blocks']))
    coeffs = defaultdict(int)
    for block in data['blocks']:
        den = block['den']
        if type(den) is not int or den <= 0:
            raise ValueError("invalid denominator")
        gram = matrix(block['gram'])
        check_positive(gram)
        bases = [block['basis']] if 'basis' in block else block['bases']
        for basis in bases:
            polys = list(map(projector_poly, basis))
            for p, row in zip(polys, gram, strict=True):
                # Form row times the polynomial vector, then left multiply by p*.
                right = defaultdict(int)
                for weight, q in zip(row, polys, strict=True):
                    for v, k in q:
                        right[v] += weight*k
                for u, c in p:
                    adj = u[::-1]
                    factor = c*(scale//den)
                    for v, k in right.items():
                        if k:
                            coeffs[product(adj+v)] += factor*k
    # Add 4(S - beta) directly in the original yes/no convention.
    coeffs[()] -= 4*beta*scale
    for word, c in { (1,):-2, (2,):-1, (-1,):-1,
                     (1,-1):1, (1,-2):1, (1,-3):1,
                     (2,-1):1, (2,-2):1, (2,-3):-1,
                     (3,-1):1, (3,-2):-1 }.items():
        coeffs[word] += 4*c*scale
    if any(coeffs.values()):
        raise ValueError("projector identity failed")
    return beta


if __name__ == '__main__':
    path = Path(__file__).parent / 'certs/level4_sym.json'
    print("Projector identity and exact positivity verified. Upper bound", verify(json.loads(path.read_text())))
