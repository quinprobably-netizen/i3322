#!/usr/bin/env python3
"""Pure-stdlib primal-dual interior-point solver for the NPA / sum-of-squares
relaxations of the I3322 Bell expression.

THIS PROGRAM IS NOT PART OF THE PROOF.  It only produces a floating-point Gram
matrix X.  gen_cert.py turns X into an exact rational certificate; check.py
verifies that certificate in exact arithmetic without trusting anything here.

Algebra: +-1 observables a1,a2,a3 (Alice), b1,b2,b3 (Bob), x^2 = 1, [a_i,b_j]=0.
A monomial is a pair (alice word, bob word) of reduced words (letters 0,1,2).

  T = -a1 - a2 + b1 + b2 + a1b1 + a1b2 + a1b3 + a2b1 + a2b2 - a2b3 + a3b1 - a3b2
  S = (T - 4)/4

Gram side :  min tr X  s.t.  sum_{(i,j) in class w} X_ij = coeff_w(-T) (w != 1), X >= 0
Moment side: max b.y   s.t.  Z = I - sum_w y_w E_w >= 0
Both optimal values are tau_k = 4 + 4 beta_k.

usage: ipm.py <level> <out.json> [tol] [maxit]
   level: 1, 2, 3, 1+AB, or an explicit list of (lenA.lenB) like 0.0,1.0,0.1,1.1
"""
import json
import sys
import time
from math import sqrt, sumprod
from operator import itemgetter

T_TERMS = {
    ((0,), ()): -1, ((1,), ()): -1, ((), (0,)): 1, ((), (1,)): 1,
    ((0,), (0,)): 1, ((0,), (1,)): 1, ((0,), (2,)): 1,
    ((1,), (0,)): 1, ((1,), (1,)): 1, ((1,), (2,)): -1,
    ((2,), (0,)): 1, ((2,), (1,)): -1,
}


def mul_words(x, y):
    out = list(x)
    for c in y:
        if out and out[-1] == c:
            out.pop()
        else:
            out.append(c)
    return tuple(out)


def inv_word(x):
    return tuple(reversed(x))


def words_of_len(l):
    res = [()]
    for _ in range(l):
        res = [w + (c,) for w in res for c in (0, 1, 2) if not w or w[-1] != c]
    return res


def parse_level(spec):
    if spec == "1+AB":
        return [(0, 0), (1, 0), (0, 1), (1, 1)]
    if spec.isdigit():
        k = int(spec)
        return [(la, t - la) for t in range(k + 1) for la in range(t, -1, -1)]
    return [tuple(int(v) for v in p.split(".")) for p in spec.split(",")]


def monomials(spec):
    return [(wa, wb) for (la, lb) in parse_level(spec)
            for wa in words_of_len(la) for wb in words_of_len(lb)]


def class_structure(mons):
    """cls[i][j] = id of the class {w, w^-1} of w = m_i^-1 m_j (i != j); diagonal gets id m."""
    n = len(mons)
    ids, keys = {}, []
    cls = [[0] * n for _ in range(n)]
    for i in range(n):
        ai, bi = inv_word(mons[i][0]), inv_word(mons[i][1])
        for j in range(n):
            if i == j:
                continue
            w = (mul_words(ai, mons[j][0]), mul_words(bi, mons[j][1]))
            key = min(w, (inv_word(w[0]), inv_word(w[1])))
            k = ids.get(key)
            if k is None:
                k = ids[key] = len(keys)
                keys.append(key)
            cls[i][j] = k
    m = len(keys)
    for i in range(n):
        cls[i][i] = m
    return cls, keys, ids


# ---------------- dense linear algebra on lists ----------------

def chol(A):
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        Li, Ai = L[i], A[i]
        for j in range(i):
            Lj = L[j]
            Li[j] = (Ai[j] - sumprod(Li[:j], Lj[:j])) / Lj[j]
        s = Ai[i] - sumprod(Li[:i], Li[:i])
        if not s > 0.0:
            return None
        Li[i] = sqrt(s)
    return L


def transpose(A):
    return [list(r) for r in zip(*A)]


def chol_solve(L, LT, b):
    n = len(L)
    x = list(b)
    for i in range(n):
        x[i] = (x[i] - sumprod(L[i][:i], x[:i])) / L[i][i]
    for i in range(n - 1, -1, -1):
        x[i] = (x[i] - sumprod(LT[i][i + 1:], x[i + 1:])) / L[i][i]
    return x


def chol_inverse(L):
    n = len(L)
    LT = transpose(L)
    cols = []
    for k in range(n):
        e = [0.0] * n
        e[k] = 1.0
        cols.append(chol_solve(L, LT, e))
    inv = transpose(cols)
    for i in range(n):
        for j in range(i):
            v = 0.5 * (inv[i][j] + inv[j][i])
            inv[i][j] = inv[j][i] = v
    return inv


def matmul(A, B):
    BT = [tuple(c) for c in zip(*B)]
    return [[sumprod(r, c) for c in BT] for r in A]


def symmetrize(A):
    n = len(A)
    for i in range(n):
        for j in range(i):
            v = 0.5 * (A[i][j] + A[j][i])
            A[i][j] = A[j][i] = v
    return A


def axpy(A, al, D):
    return [[x + al * d for x, d in zip(ra, rd)] for ra, rd in zip(A, D)]


def max_step(A, D, cap):
    if chol(axpy(A, cap, D)) is not None:
        return cap
    lo, hi = 0.0, cap
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if chol(axpy(A, mid, D)) is not None:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-4 * hi:
            break
    return lo


def solve(spec, tol=1e-11, maxit=150, log=sys.stderr):
    mons = monomials(spec)
    n = len(mons)
    assert mons[0] == ((), ())
    cls, keys, ids = class_structure(mons)
    m = len(keys)
    b = [0.0] * m
    for w, c in T_TERMS.items():
        b[ids[w]] = -float(c)
    print(f"level {spec}: n = {n} monomials, m = {m} classes", file=log)

    flat_cls = [c for row in cls for c in row]
    # permutation that groups flattened entries by class (diagonal class m last)
    order = sorted(range(n * n), key=lambda k: flat_cls[k])
    gather = itemgetter(*order)
    starts = [0] * (m + 2)
    for k in flat_cls:
        starts[k + 1] += 1
    for k in range(m + 1):
        starts[k + 1] += starts[k]
    seg = [(starts[k], starts[k + 1]) for k in range(m)]
    # rows of E_j: for class j, dict s -> [r,...] with (s,r) in class j
    rows_by_class = [dict() for _ in range(m)]
    for s in range(n):
        for r in range(n):
            if r != s:
                rows_by_class[cls[s][r]].setdefault(s, []).append(r)

    def a_op(M):
        g = gather([v for row in M for v in row])
        return [sum(g[lo:hi]) for lo, hi in seg]

    def at_op(yv):
        yy = list(yv) + [0.0]
        return [[yy[c] for c in row] for row in cls]

    X = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    y = [0.0] * m
    gamma = 0.95
    t0 = time.time()
    best = None
    for it in range(maxit):
        Z = [[-v for v in row] for row in at_op(y)]
        for i in range(n):
            Z[i][i] = 1.0
        LZ = chol(Z)
        if LZ is None:
            print("Z lost positive definiteness; stopping", file=log)
            break
        Zinv = chol_inverse(LZ)
        ax = a_op(X)
        rp = [p - q for p, q in zip(b, ax)]
        pinf = max(abs(v) for v in rp)
        pobj = sum(X[i][i] for i in range(n))
        dobj = sumprod(b, y)
        mu = sum(sumprod(rx, rz) for rx, rz in zip(X, Z)) / n
        gap = pobj - dobj
        print(f"it {it:3d}  pobj {pobj:.13f}  dobj {dobj:.13f}  gap {gap:9.2e}  "
              f"pinf {pinf:8.1e}  mu {mu:8.1e}  t {time.time() - t0:.1f}s", file=log, flush=True)
        score = max(abs(gap), pinf)
        if best is None or score < best[4]:
            best = ([row[:] for row in X], y[:], pobj, dobj, score)
        if abs(gap) < tol and pinf < tol:
            break

        # Schur complement O[j][i] = tr(E_j Zinv E_i X) = sum_{(p,q) in E_i} (X E_j Zinv)[p][q]
        O = []
        for j in range(m):
            rows = rows_by_class[j]
            srows = list(rows.keys())
            ys = []
            for s in srows:
                rs = rows[s]
                if len(rs) == 1:
                    ys.append(Zinv[rs[0]])
                else:
                    ys.append([sum(col) for col in zip(*(Zinv[r] for r in rs))])
            ysT = list(zip(*ys))
            if len(srows) == 1:
                s0 = srows[0]
                y0 = ys[0]
                wflat = [xr[s0] * v for xr in X for v in y0]
            else:
                sel = itemgetter(*srows)
                xsel = [sel(xr) for xr in X]
                wflat = [sumprod(xp, yq) for xp in xsel for yq in ysT]
            g = gather(wflat)
            O.append([sum(g[lo:hi]) for lo, hi in seg])
        for i in range(m):
            for j in range(i):
                v = 0.5 * (O[i][j] + O[j][i])
                O[i][j] = O[j][i] = v
        LO = chol(O)
        reg = 1e-16
        while LO is None and reg < 1e-9:
            # numerically singular near the optimum: tiny relative diagonal regularisation
            for i in range(m):
                O[i][i] *= 1.0 + reg
            LO = chol(O)
            reg *= 10.0
        if LO is None:
            print("Schur complement not PD; stopping", file=log)
            break
        LOT = transpose(LO)

        # predictor
        dy_a = chol_solve(LO, LOT, b)
        dZ_a = [[-v for v in row] for row in at_op(dy_a)]
        t1 = matmul(Zinv, dZ_a)
        t2 = matmul(t1, X)
        dX_a = symmetrize([[-x - c for x, c in zip(rx, rc)] for rx, rc in zip(X, t2)])
        ap_a = max_step(X, dX_a, 1.0)
        ad_a = max_step(Z, dZ_a, 1.0)
        mu_aff = sum(sumprod([x + ap_a * d for x, d in zip(rx, rdx)],
                             [z + ad_a * d for z, d in zip(rz, rdz)])
                     for rx, rdx, rz, rdz in zip(X, dX_a, Z, dZ_a)) / n
        sigma = (mu_aff / mu) ** 3 if mu > 0 else 0.5
        sigma = min(max(sigma, 1e-6), 0.9)
        # corrector
        t3 = matmul(t1, dX_a)
        azinv = a_op(Zinv)
        at3 = a_op(t3)
        rhs = [b[k] - sigma * mu * azinv[k] + at3[k] for k in range(m)]
        dy = chol_solve(LO, LOT, rhs)
        dZ = [[-v for v in row] for row in at_op(dy)]
        u2 = matmul(matmul(Zinv, dZ), X)
        dX = symmetrize([[sigma * mu * zi - x - u - t for zi, x, u, t in zip(rzi, rx, ru, rt)]
                         for rzi, rx, ru, rt in zip(Zinv, X, u2, t3)])
        ap = min(1.0, gamma * max_step(X, dX, 1.0 / gamma))
        ad = min(1.0, gamma * max_step(Z, dZ, 1.0 / gamma))
        if ap < 1e-9 and ad < 1e-9:
            print("steps collapsed; stopping", file=log)
            break
        X = axpy(X, ap, dX)
        y = [v + ad * d for v, d in zip(y, dy)]

    X, y, pobj, dobj, _ = best
    print(f"final: tau_primal = {pobj:.15f}  tau_dual = {dobj:.15f}\n"
          f"       beta_primal = {(pobj - 4) / 4:.15f}  beta_dual = {(dobj - 4) / 4:.15f}", file=log)
    return {
        "level": spec, "n": n, "pobj": pobj, "dobj": dobj,
        "monomials": [[list(a), list(bb)] for a, bb in mons],
        "class_words": [[list(a), list(bb)] for a, bb in keys],
        "y": y, "X": X,
    }


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-11
    maxit = int(sys.argv[4]) if len(sys.argv) > 4 else 150
    res = solve(sys.argv[1], tol, maxit)
    with open(sys.argv[2], "w") as f:
        json.dump(res, f)
