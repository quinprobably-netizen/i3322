#!/usr/bin/env python3
"""Tests for the certificates and for check.py itself.  Standard library only.

  1. every certificate in certs/ is accepted by check.py;
  2. mutated certificates are rejected (the checker can say no):
       - one Gram entry changed by 1                  -> identity must fail
       - beta lowered, nothing else changed           -> identity must fail
       - beta lowered to 1/4 with the identity kept
         intact by lowering the diagonal              -> PSD must fail, in each of the
                                                         three PSD tests separately
         (1/4 is reachable with qubits, see 5, so no valid certificate can exist there)
  3. the three PSD tests on small matrices with known answers;
  4. floating-point sanity (NOT proof): on random finite-dimensional projectors the
     matrix 4(beta - S), built from the projector form of S in the task statement,
     equals the certificate's sum of squares, and S's largest Rayleigh quotients
     never exceed beta;
  5. the Bell expression as coded has classical maximum 0 (exact, 64 strategies)
     and reaches exactly 1/4 with a two-qubit strategy.

usage: test_all.py [--fast]
   --fast: for matrices larger than 100x100, skip the minute-long Bareiss runs in 1
           and 2 and the representation check in 4
"""
import copy
import glob
import json
import math
import os
import random
import sys
from fractions import Fraction

import check

HERE = os.path.dirname(os.path.abspath(__file__))
QUIET = lambda *a: None
results = []


def record(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}{('  ' + detail) if detail else ''}", flush=True)


def load_all():
    out = {}
    for path in sorted(glob.glob(os.path.join(HERE, "certs", "*.json"))):
        with open(path) as f:
            out[os.path.basename(path)] = json.load(f)
    return out


# ---------- 1. acceptance ----------

def test_accept(certs, fast):
    for name, cert in certs.items():
        big = max(len(b["gram"]) for b in cert["blocks"]) > 100
        method = "gershgorin" if (fast and big) else "all"
        record(f"accept {name} (psd: {method})", check.verify(cert, method, QUIET), f"beta = {cert['beta']}")


# ---------- 2. mutations ----------

def test_mutations(certs, fast):
    for name, cert in certs.items():
        c = copy.deepcopy(cert)
        c["blocks"][0]["gram"][0][-1] += 1
        record(f"reject {name}: one Gram entry + 1", not check.verify(c, "all", QUIET))

        c = copy.deepcopy(cert)
        c["beta"] = str(Fraction(cert["beta"]) - Fraction(1, 10 ** 12))
        record(f"reject {name}: beta lowered by 1e-12, Gram untouched", not check.verify(c, "all", QUIET))

        # keep the identity, lower beta to 1/4 by lowering a diagonal entry whose basis element is "1"
        blk = cert["blocks"][0]
        basis = (blk["bases"][0] if "bases" in blk else blk["basis"])
        first = check.parse_basis_element(basis[0])
        if first != {check.ONE: 1} or "bases" in blk:
            continue
        drop = (Fraction(cert["beta"]) - Fraction(1, 4)) * 4 * blk["den"]
        if drop.denominator != 1:
            continue
        for method in ("bareiss", "gershgorin", "ldl"):
            if method == "ldl" and len(blk["gram"]) > 40:
                continue
            if method == "bareiss" and fast and len(blk["gram"]) > 100:
                continue
            c = copy.deepcopy(cert)
            c["beta"] = "1/4"
            c["blocks"][0]["gram"][0][0] -= int(drop)
            msgs = []
            ok = check.verify(c, method, msgs.append)
            identity_ok = any("identity" in m and "holds" in m for m in msgs)
            record(f"reject {name}: beta = 1/4 with identity kept, PSD by {method}",
                   (not ok) and identity_ok)


# ---------- 3. PSD tests on known matrices ----------

def test_psd_units():
    pd = [[2, 1], [1, 2]]
    indef = [[1, 2], [2, 1]]
    neg = [[-1, 0], [0, 1]]
    big = [[4, 1, 0, 0], [1, 4, 1, 0], [0, 1, 4, 1], [0, 0, 1, 4]]
    hidden = [[1, 2, 0], [2, 5, 0], [0, 0, -1]]  # first two minors positive, third negative
    for name, M, want in (("pd 2x2", pd, True), ("indefinite 2x2", indef, False),
                          ("negative diag", neg, False), ("tridiagonal 4x4", big, True),
                          ("negative last pivot", hidden, False)):
        got = (check.psd_bareiss(M)[0], check.psd_gershgorin(M, 1)[0], check.psd_ldl(M)[0])
        record(f"psd unit: {name}", got == (want, want, want), f"bareiss/gershgorin/ldl = {got}")
    # leading minors against a brute-force determinant
    rng = random.Random(7)
    ok = True
    for _ in range(20):
        n = rng.randint(2, 5)
        B = [[rng.randint(-4, 4) for _ in range(n)] for _ in range(n)]
        M = [[sum(B[i][k] * B[j][k] for k in range(n)) + (1 if i == j else 0) for j in range(n)] for i in range(n)]
        M[rng.randrange(n)][rng.randrange(n)] += 0  # keep symmetric
        minors_pos = all(det([row[:k] for row in M[:k]]) > 0 for k in range(1, n + 1))
        ok &= check.psd_bareiss(M)[0] == minors_pos
        C = [row[:] for row in M]
        i = rng.randrange(n)
        C[i][i] -= rng.randint(1, 60)
        minors_pos = all(det([row[:k] for row in C[:k]]) > 0 for k in range(1, n + 1))
        ok &= check.psd_bareiss(C)[0] == minors_pos
        ok &= check.psd_ldl(C)[0] == minors_pos
        if check.psd_gershgorin(C, 1)[0]:
            ok &= minors_pos  # gershgorin may be conservative but must never accept a non-PD matrix
    record("psd unit: random integer matrices vs brute-force minors", ok)


def det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    return sum((-1) ** j * M[0][j] * det([row[:j] + row[j + 1:] for row in M[1:]]) for j in range(n))


# ---------- 4. floating-point sanity on random representations ----------

def mat_mul(A, B):
    BT = list(zip(*B))
    return [[math.sumprod(r, c) for c in BT] for r in A]


def mat_add(A, B, s=1.0):
    return [[x + s * y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def eye(n):
    return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]


def kron(A, B):
    return [[a * b for a in ra for b in rb] for ra in A for rb in B]


def random_projector(d, rank, rng):
    vecs = []
    while len(vecs) < rank:
        v = [rng.gauss(0, 1) for _ in range(d)]
        for u in vecs:
            dot = math.sumprod(u, v)
            v = [x - dot * y for x, y in zip(v, u)]
        nrm = math.sqrt(math.sumprod(v, v))
        if nrm > 1e-6:
            vecs.append([x / nrm for x in v])
    return [[sum(u[i] * u[j] for u in vecs) for j in range(d)] for i in range(d)]


def test_representations(certs, fast):
    rng = random.Random(2026)
    for name, cert in certs.items():
        nmax = max(len(b["gram"]) for b in cert["blocks"])
        if fast and nmax > 100:
            continue
        dA, dB = (3, 3) if nmax <= 100 else (2, 3)
        d = dA * dB
        PA = [random_projector(dA, rng.randint(1, dA - 1), rng) for _ in range(3)]
        PB = [random_projector(dB, rng.randint(1, dB - 1), rng) for _ in range(3)]
        A = [kron(P, eye(dB)) for P in PA]
        B = [kron(eye(dA), P) for P in PB]
        # S from the projector form in the task statement
        S = [[0.0] * d for _ in range(d)]
        for i in range(3):
            S = mat_add(S, A[i], check.LIN_A[i])
            S = mat_add(S, B[i], check.LIN_B[i])
            for j in range(3):
                S = mat_add(S, mat_mul(A[i], B[j]), check.C[i][j])
        beta = float(Fraction(cert["beta"]))
        lhs = mat_add([[4 * beta * v for v in row] for row in eye(d)], S, -4.0)
        a = [mat_add([[2 * v for v in row] for row in P], eye(d), -1.0) for P in A]
        b = [mat_add([[2 * v for v in row] for row in P], eye(d), -1.0) for P in B]
        cache = {}

        def word_matrix(w):
            if w not in cache:
                M = eye(d)
                for c in w[0]:
                    M = mat_mul(M, a[c - 1])
                for c in w[1]:
                    M = mat_mul(M, b[c - 1])
                cache[w] = M
            return cache[w]

        rhs = [[0.0] * d for _ in range(d)]
        for blk in cert["blocks"]:
            N = check.full_symmetric(blk["gram"])
            for basis in (blk["bases"] if "bases" in blk else [blk["basis"]]):
                mats = []
                for e in basis:
                    M = [[0.0] * d for _ in range(d)]
                    for w, c in check.parse_basis_element(e).items():
                        M = mat_add(M, word_matrix(w), float(c))
                    mats.append(M)
                n = len(mats)
                # sum_ij N_ij P_i^T P_j = sum_i P_i^T (sum_j N_ij P_j)
                for i in range(n):
                    acc = [[0.0] * d for _ in range(d)]
                    Ni = N[i]
                    for j in range(n):
                        if Ni[j]:
                            acc = mat_add(acc, mats[j], Ni[j] / blk["den"])
                    rhs = mat_add(rhs, mat_mul([list(r) for r in zip(*mats[i])], acc))
        err = max(abs(x - y) for rl, rr in zip(lhs, rhs) for x, y in zip(rl, rr))
        # Rayleigh quotients of S by power iteration on S + 4 (S >= -4 always)
        Sp = mat_add(S, eye(d), 4.0)
        v = [rng.gauss(0, 1) for _ in range(d)]
        for _ in range(300):
            v = [math.sumprod(r, v) for r in Sp]
            nrm = math.sqrt(math.sumprod(v, v))
            v = [x / nrm for x in v]
        top = math.sumprod(v, [math.sumprod(r, v) for r in S])
        record(f"representation {name}: identity residual {err:.1e}, top of S {top:+.6f} <= beta",
               err < 1e-9 and top <= beta + 1e-9)


# ---------- 5. the Bell expression itself ----------

def test_bell_expression():
    best = max(
        sum(check.LIN_A[i] * x[i] + check.LIN_B[i] * y[i] for i in range(3))
        + sum(check.C[i][j] * x[i] * y[j] for i in range(3) for j in range(3))
        for x in [(p, q, r) for p in (0, 1) for q in (0, 1) for r in (0, 1)]
        for y in [(p, q, r) for p in (0, 1) for q in (0, 1) for r in (0, 1)])
    record("classical maximum of S is 0 (exact, 64 deterministic strategies)", best == 0, f"max = {best}")

    # two qubits, |phi+>, real projectors at angles 30, -30, 90 degrees for both parties
    ang = [math.radians(t) for t in (30.0, -30.0, 90.0)]
    proj = [[[(1 + math.cos(t)) / 2, math.sin(t) / 2], [math.sin(t) / 2, (1 - math.cos(t)) / 2]] for t in ang]
    I2 = eye(2)
    A = [kron(P, I2) for P in proj]
    B = [kron(I2, P) for P in proj]
    S = [[0.0] * 4 for _ in range(4)]
    for i in range(3):
        S = mat_add(S, A[i], check.LIN_A[i])
        S = mat_add(S, B[i], check.LIN_B[i])
        for j in range(3):
            S = mat_add(S, mat_mul(A[i], B[j]), check.C[i][j])
    psi = [1 / math.sqrt(2), 0.0, 0.0, 1 / math.sqrt(2)]
    val = math.sumprod(psi, [math.sumprod(r, psi) for r in S])
    record("two-qubit strategy reaches S = 1/4", abs(val - 0.25) < 1e-12, f"value = {val:.15f}")

    # S in observables: 4S + 4 = T
    Sobs = check.bell_in_observables()
    T = {((1,), ()): -1, ((2,), ()): -1, ((), (1,)): 1, ((), (2,)): 1,
         ((1,), (1,)): 1, ((1,), (2,)): 1, ((1,), (3,)): 1, ((2,), (1,)): 1, ((2,), (2,)): 1,
         ((2,), (3,)): -1, ((3,), (1,)): 1, ((3,), (2,)): -1}
    lhs = {w: 4 * c for w, c in Sobs.items()}
    lhs[check.ONE] = lhs.get(check.ONE, 0) + 4
    lhs = {w: c for w, c in lhs.items() if c != 0}
    record("4S + 4 = T in the +-1 observables (exact)", lhs == {w: Fraction(c) for w, c in T.items()})


def main():
    fast = "--fast" in sys.argv
    certs = load_all()
    test_bell_expression()
    test_psd_units()
    test_accept(certs, fast)
    test_mutations(certs, fast)
    test_representations(certs, fast)
    print(f"\n{sum(results)}/{len(results)} passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
