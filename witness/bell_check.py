#!/usr/bin/env python3
"""Float cross-check of a witness against the FULL d^2-dimensional Bell operator.

    python3 bell_check.py [witness.json] [--steps N] [--seed K]

This is not needed for validity (verify_witness.py is the exact check).  It answers a
different question: for the six projectors in the file, could some other state in
C^d (x) C^d score higher than the Schmidt-diagonal one that was written?

With Psi the d x d coefficient matrix of a state, the Bell operator acts as

    Bell(Psi) = -2 A1 Psi - A2 Psi - Psi B1 + sum_ij C_ij A_i Psi B_j        (B_j symmetric)

and its largest eigenvalue is the best score reachable with these measurements.  The
script reports
  * the Rayleigh quotient of Psi = diag(state)  (must reproduce the exact score),
  * the eigen-residual |Bell(Psi) - I Psi| / |Psi|,
  * a Lanczos estimate of the largest eigenvalue from a random start vector.
Lanczos Ritz values approach the top eigenvalue from below, so agreement with the
witness score is strong evidence, not a proof.  Standard library only, double precision.
"""
import argparse
import json
import math
import random
import sys
from fractions import Fraction

C = ((1, 1, 1), (1, 1, -1), (1, -1, 0))


def load(path):
    with open(path) as fh:
        raw = json.load(fh)
    state = [float(x) for x in raw["state"]]
    d = len(state)

    def sparse(M):
        rows = []
        for r in M:
            rows.append([(j, float(Fraction(x))) for j, x in enumerate(r) if x != 0])
        return rows

    return d, state, [sparse(M) for M in raw["A"]], [sparse(M) for M in raw["B"]]


def left_mul(A, P, d):  # A P
    out = []
    for i in range(d):
        acc = [0.0] * d
        for k, a in A[i]:
            pk = P[k]
            acc = [x + a * y for x, y in zip(acc, pk)]
        out.append(acc)
    return out


def right_mul(P, B, d):  # P B
    out = []
    for i in range(d):
        acc = [0.0] * d
        pi = P[i]
        for l in range(d):
            x = pi[l]
            if x != 0.0:
                for j, b in B[l]:
                    acc[j] += x * b
        out.append(acc)
    return out


def bell(A, B, P, d):
    M = [right_mul(P, B[j], d) for j in range(3)]
    out = [[-x for x in row] for row in M[0]]  # - Psi B1
    lin = (2.0, 1.0, 0.0)                       # -2 A1 Psi - A2 Psi
    for i in range(3):
        N = []
        for r in range(d):
            row = [-lin[i] * x for x in P[r]]
            for j in range(3):
                if C[i][j]:
                    cij = float(C[i][j])
                    row = [x + cij * y for x, y in zip(row, M[j][r])]
            N.append(row)
        AN = left_mul(A[i], N, d)
        out = [[x + y for x, y in zip(ro, ra)] for ro, ra in zip(out, AN)]
    return out


def dot(P, Q):
    return sum(sum(x * y for x, y in zip(a, b)) for a, b in zip(P, Q))


def axpy(P, Q, f):  # P + f Q
    return [[x + f * y for x, y in zip(a, b)] for a, b in zip(P, Q)]


def sturm_count(diag, off, x):
    cnt = 0
    q = 1.0
    for i in range(len(diag)):
        if i == 0:
            q = diag[0] - x
        else:
            if q == 0.0:
                q = 1e-300
            q = (diag[i] - x) - off[i - 1] * off[i - 1] / q
        if q < 0.0:
            cnt += 1
    return cnt


def top_tridiag(diag, off):
    n = len(diag)
    lo = max(diag)
    hi = max(diag[i] + (abs(off[i - 1]) if i else 0.0) + (abs(off[i]) if i < n - 1 else 0.0) for i in range(n)) + 1e-9
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if sturm_count(diag, off, mid) == n:
            hi = mid
        else:
            lo = mid
    return hi


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("witness", nargs="?", default="witness.json")
    ap.add_argument("--steps", type=int, default=600)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args(argv)
    path, steps, seed = args.witness, args.steps, args.seed
    d, state, A, B = load(path)
    Psi = [[state[i] if i == j else 0.0 for j in range(d)] for i in range(d)]
    nrm2 = dot(Psi, Psi)
    BP = bell(A, B, Psi, d)
    score = dot(Psi, BP) / nrm2
    resid = math.sqrt(dot(axpy(BP, Psi, -score), axpy(BP, Psi, -score)) / nrm2)
    print("file                       : %s (d = %d, Bell operator dimension %d)" % (path, d, d * d))
    print("score of diagonal state    : %.15f" % score)
    print("eigen-residual             : %.3e" % resid)
    rnd = random.Random(seed)
    q = [[rnd.gauss(0.0, 1.0) for _ in range(d)] for _ in range(d)]
    n = math.sqrt(dot(q, q))
    q = [[x / n for x in row] for row in q]
    q_prev = None
    beta = 0.0
    al, be = [], []
    last = None
    for k in range(1, steps + 1):
        w = bell(A, B, q, d)
        a = dot(w, q)
        al.append(a)
        w = axpy(w, q, -a)
        if q_prev is not None:
            w = axpy(w, q_prev, -beta)
        beta = math.sqrt(dot(w, w))
        if k % 50 == 0 or k == steps or beta < 1e-13:
            top = top_tridiag(al, be)
            print("  Lanczos step %5d: top Ritz value %.15f   (minus score: %+.3e)" % (k, top, top - score), flush=True)
            if last is not None and abs(top - last) < 1e-14 and k >= 200:
                break
            last = top
        if beta < 1e-13:
            break
        be.append(beta)
        q_prev, q = q, [[x / beta for x in row] for row in w]
    top = top_tridiag(al, be[: len(al) - 1])
    print("largest eigenvalue (Lanczos): %.15f" % top)
    print("largest eigenvalue - score  : %+.3e" % (top - score))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
