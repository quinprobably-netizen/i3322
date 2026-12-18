#!/usr/bin/env python3
"""Exact verifier for sum-of-squares certificates of upper bounds on I3322.

Standard library only.  Every step that the proof depends on is done in exact
integer / rational arithmetic.  Floating point appears in exactly one place
(psd_gershgorin) and only as an untrusted guess that is then checked exactly.

Bell expression (projectors A_i, B_j, every A_i commutes with every B_j):

    S = -2 A1 - A2 - B1 + sum_ij C_ij A_i B_j,   C = [[1,1,1],[1,1,-1],[1,-1,0]]

Work with a_i = 2 A_i - 1, b_j = 2 B_j - 1.  The only relations used are

    a_i a_i = 1,  b_j b_j = 1,  a_i b_j = b_j a_i,  a_i* = a_i,  b_j* = b_j,

all of which follow from A_i, B_j being commuting-across-parties projectors.
A word is a pair (alice letters, bob letters); letters are 1, 2, 3.

A certificate claims, for a rational beta,

    4 (beta - S)  =  sum_blocks (1/den) sum_{i,j} N_ij  p_i* p_j          (*)

with every integer matrix N positive semidefinite.  Then for every state rho
on every Hilbert space, 4 (beta - rho(S)) = sum of terms rho(q* q) >= 0, so
rho(S) <= beta.  This program checks (*) word by word and checks N >= 0.

usage: check.py CERT.json [--psd all|bareiss|gershgorin|ldl] [--quiet]
exit status 0 iff the certificate is verified.
"""
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import sqrt, sumprod

# ---- the Bell expression exactly as specified -------------------------------
LIN_A = [-2, -1, 0]
LIN_B = [-1, 0, 0]
C = [[1, 1, 1], [1, 1, -1], [1, -1, 0]]
ONE = ((), ())


def bell_in_observables():
    """S written in the a, b variables: substitute A_i = (1+a_i)/2, B_j = (1+b_j)/2."""
    s = defaultdict(Fraction)
    for i in range(3):
        ai = ((i + 1,), ())
        bi = ((), (i + 1,))
        s[ONE] += Fraction(LIN_A[i], 2)
        s[ai] += Fraction(LIN_A[i], 2)
        s[ONE] += Fraction(LIN_B[i], 2)
        s[bi] += Fraction(LIN_B[i], 2)
        for j in range(3):
            c = Fraction(C[i][j], 4)  # A_i B_j = (1 + a_i + b_j + a_i b_j)/4
            s[ONE] += c
            s[ai] += c
            s[((), (j + 1,))] += c
            s[((i + 1,), (j + 1,))] += c
    return {w: c for w, c in s.items() if c != 0}


# ---- word arithmetic --------------------------------------------------------

def reduce_letters(letters):
    """Cancel adjacent equal letters (x x = 1) until none remain."""
    out = []
    for c in letters:
        if out and out[-1] == c:
            out.pop()
        else:
            out.append(c)
    return tuple(out)


def mul(u, v):
    """Product of two words.  Alice letters commute with Bob letters."""
    return (reduce_letters(u[0] + v[0]), reduce_letters(u[1] + v[1]))


def adj(u):
    """Adjoint of a word: reverse the order (letters are self-adjoint)."""
    return (u[0][::-1], u[1][::-1])


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def parse_word(alice, bob):
    for part in (alice, bob):
        if not isinstance(part, list) or not all(is_int(c) and c in (1, 2, 3) for c in part):
            raise ValueError(f"bad word {alice!r} {bob!r}")
    return (reduce_letters(tuple(alice)), reduce_letters(tuple(bob)))


def parse_basis_element(e):
    """A monomial [[alice],[bob]] or {"poly": [[int coef, [alice], [bob]], ...]}."""
    poly = defaultdict(int)
    if isinstance(e, dict):
        for term in e["poly"]:
            c, alice, bob = term
            if not is_int(c):
                raise ValueError("non-integer coefficient in basis polynomial")
            poly[parse_word(alice, bob)] += c
    else:
        alice, bob = e
        poly[parse_word(alice, bob)] += 1
    return {w: c for w, c in poly.items() if c != 0}


def full_symmetric(upper):
    """Upper-triangular rows (row i lists columns i..n-1) -> full symmetric integer matrix."""
    n = len(upper)
    N = [[0] * n for _ in range(n)]
    for i, row in enumerate(upper):
        if len(row) != n - i:
            raise ValueError("gram: row lengths must be n, n-1, ..., 1")
        for k, v in enumerate(row):
            if not is_int(v):
                raise ValueError("gram: non-integer entry")
            N[i][i + k] = v
            N[i + k][i] = v
    return N


# ---- positive semidefiniteness, three independent exact tests -----------------

def psd_bareiss(N):
    """Fraction-free elimination.  The pivots are the leading principal minors of N
    (Bareiss 1968); all positive => N positive definite (Sylvester).  Exact integers."""
    n = len(N)
    M = [row[:] for row in N]
    prev = 1
    for k in range(n):
        piv = M[k][k]
        if piv <= 0:
            return False, f"leading principal minor {k + 1} is not positive"
        Mk = M[k]
        for i in range(k + 1, n):
            Mi = M[i]
            mik = Mk[i]  # = M[i][k] by symmetry
            for j in range(i, n):
                q, r = divmod(piv * Mi[j] - mik * Mk[j], prev)
                if r:
                    return False, "Bareiss division not exact (matrix not symmetric integer?)"
                Mi[j] = q
        prev = piv
    return True, f"all {n} leading principal minors positive"


def psd_ldl(N):
    """Exact rational N = L D L^T with D > 0, then the product is recomputed and compared."""
    n = len(N)
    A = [[Fraction(v) for v in row] for row in N]
    L = [[Fraction(0)] * n for _ in range(n)]
    d = [Fraction(0)] * n
    for k in range(n):
        d[k] = A[k][k] - sum(L[k][t] * L[k][t] * d[t] for t in range(k))
        if d[k] <= 0:
            return False, f"pivot {k + 1} is not positive"
        L[k][k] = Fraction(1)
        for i in range(k + 1, n):
            L[i][k] = (A[i][k] - sum(L[i][t] * L[k][t] * d[t] for t in range(k))) / d[k]
    for i in range(n):
        for j in range(i + 1):
            if sum(L[i][t] * d[t] * L[j][t] for t in range(j + 1)) != A[i][j]:
                return False, "L D L^T does not reproduce N"
    return True, f"N = L D L^T exactly, all {n} pivots positive"


def _float_chol(A):
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        Li, Ai = L[i], A[i]
        for j in range(i):
            Li[j] = (Ai[j] - sumprod(Li[:j], L[j][:j])) / L[j][j]
        s = Ai[i] - sumprod(Li[:i], Li[:i])
        if not s > 0.0:
            return None
        Li[i] = sqrt(s)
    return L


def psd_gershgorin(N, den):
    """Guess L with N/den ~ L L^T + delta*I in floating point, then prove exactly that
    Delta = N/den - R R^T (R = rounded L, a rational matrix) is diagonally dominant with
    non-negative diagonal.  Then N/den = R R^T + Delta is a sum of two PSD matrices.
    The floats are only a guess; the acceptance test is exact integer arithmetic."""
    n = len(N)
    G = [[v / den for v in row] for row in N]
    scale = max(G[i][i] for i in range(n))
    if not scale > 0:
        return False, "non-positive diagonal"
    K = 1 << 80
    for e in range(6, 60, 3):
        delta = scale * 2.0 ** (-e)
        L = _float_chol([[G[i][j] - (delta if i == j else 0.0) for j in range(n)] for i in range(n)])
        if L is None:
            continue
        R = [[int(Fraction(v) * K + Fraction(1, 2)) if v else 0 for v in row] for row in L]
        ok = True
        for i in range(n):
            Ri = R[i]
            off = 0
            diag = 0
            for j in range(n):
                Rj = R[j]
                lim = min(i, j) + 1
                dij = K * K * N[i][j] - den * sum(Ri[t] * Rj[t] for t in range(lim))
                if i == j:
                    diag = dij
                else:
                    off += abs(dij)
            if diag < off:
                ok = False
                break
        if ok:
            return True, f"N/den = R R^T + (diagonally dominant), shift 2^-{e} of max diagonal"
    return False, "no diagonally dominant remainder found"


# ---- the certificate ----------------------------------------------------------

def expand_blocks(cert):
    """Exact expansion of the right-hand side of (*) as {word: Fraction}."""
    total = defaultdict(Fraction)
    mats = []
    for block in cert["blocks"]:
        den = block["den"]
        if not is_int(den) or den <= 0:
            raise ValueError("den must be a positive integer")
        N = full_symmetric(block["gram"])
        n = len(N)
        bases = block["bases"] if "bases" in block else [block["basis"]]
        acc = defaultdict(int)
        for basis in bases:
            polys = [parse_basis_element(e) for e in basis]
            if len(polys) != n:
                raise ValueError("basis size does not match gram size")
            adjs = [[(adj(w), c) for w, c in p.items()] for p in polys]
            items = [list(p.items()) for p in polys]
            for i in range(n):
                Ni = N[i]
                for j in range(n):
                    g = Ni[j]
                    if g == 0:
                        continue
                    for wi, ci in adjs[i]:
                        for wj, cj in items[j]:
                            acc[mul(wi, wj)] += g * ci * cj
        for w, c in acc.items():
            total[w] += Fraction(c, den)
        mats.append((N, den, len(bases)))
    return total, mats


def verify(cert, psd="all", log=print):
    beta = Fraction(cert["beta"])
    S = bell_in_observables()
    target = defaultdict(Fraction)
    target[ONE] += 4 * beta
    for w, c in S.items():
        target[w] -= 4 * c
    total, mats = expand_blocks(cert)
    bad = [w for w in set(total) | set(target) if total.get(w, 0) != target.get(w, 0)]
    if bad:
        log(f"FAIL identity: {len(bad)} word coefficient(s) differ, e.g. {sorted(bad)[:3]}")
        return False
    nwords = sum(1 for c in total.values() if c != 0)
    log(f"identity 4(beta - S) = sum N_ij p_i* p_j / den holds exactly "
        f"({len(total)} reduced words appear, {nwords} with nonzero total)")
    for k, (N, den, copies) in enumerate(mats):
        n = len(N)
        tests = []
        if psd in ("all", "bareiss"):
            tests.append(("bareiss", psd_bareiss(N)))
        if psd in ("all", "gershgorin"):
            tests.append(("gershgorin", psd_gershgorin(N, den)))
        if psd == "ldl" or (psd == "all" and n <= 40):
            tests.append(("ldl", psd_ldl(N)))
        for name, (ok, msg) in tests:
            log(f"block {k} ({n}x{n}, used {copies}x) {name}: {'ok' if ok else 'FAIL'} - {msg}")
        if not tests or not all(ok for _, (ok, _) in tests):
            log("FAIL positive semidefiniteness")
            return False
    log(f"VERIFIED: S <= {beta} = {float(beta):.12f} for all commuting-operator quantum strategies")
    return True


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    psd = "all"
    if "--psd" in argv:
        psd = argv[argv.index("--psd") + 1]
        args = [a for a in args if a != psd]
    quiet = "--quiet" in argv
    if len(args) != 1 or psd not in ("all", "bareiss", "gershgorin", "ldl"):
        print(__doc__)
        return 2
    with open(args[0]) as f:
        cert = json.load(f)
    ok = verify(cert, psd, (lambda *a: None) if quiet else print)
    if quiet:
        print("VERIFIED" if ok else "FAILED", cert["beta"])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
