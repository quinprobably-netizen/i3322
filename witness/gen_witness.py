#!/usr/bin/env python3
"""Generate an exact rational finite-dimensional witness for the I3322 Bell inequality.

Standard-library Python only (no numpy).  See README.md for the derivation.

Score convention (binary "yes" projectors A_i, B_j, Schmidt-diagonal state s):

    I = -2<A1> - <A2> - <B1> + sum_ij C_ij <A_i (x) B_j>,   C = [[1,1,1],[1,1,-1],[1,-1,0]]
    <A (x) B> = sum_kl s_k s_l A_kl B_kl / sum_k s_k^2,      <A> = sum_k s_k^2 A_kk / sum_k s_k^2

Local bound 0, qubit maximum 1/4, infinite-dimensional value ~0.250875384514.

Construction ("alternating 2x2 blocks", Schmidt basis = chain sites 0..d-1):
  * bond i joins sites (i, i+1) and carries an angle theta_i with a RATIONAL
    half-angle tangent tan(theta_i/2) = p_i/q_i;
  * even bonds are Alice's blocks for (A1, A2), odd bonds are Bob's blocks for (B1, B2);
  * A3 lives on Bob's bonds, B3 on Alice's bonds, as the fixed projectors (1 +- sigma_x)/2;
  * the unpaired end sites carry 1x1 blocks (0 or 1).
Every 2x2 block is the rank-one projector onto an integer vector (+-p, q) or (q, +-p),
hence exactly symmetric and idempotent over Q.  With +-1 observables X = 1 - 2A and
Y = 2B - 1 the value is  4*I + 4 = lam^T T lam / lam^T lam  for the tridiagonal matrix

    T[i][i]   = 2*(c_i - c_{i-1} + 2*c_i*c_{i-1})  (+ boundary bonus),   c_i = cos(theta_i)
    T[i][i+1] = 2*sin(theta_i)

so the best state is the Perron vector of T and the angles can be optimised by an exact
coordinate ascent (a see-saw).  Two layouts:
  one-sided : all cos(theta_i) > 0, bound state at the left end.  The better layout for
              d <= 79, first exceeds 1/4 at d = 12, but saturates at I ~ 0.2508685.
  two-sided : cos(theta_i) changes sign once in the middle (mirror chain).  The better
              layout for d >= 80; converges to 0.250875384514 as d grows (the gap
              shrinks by ~0.9276 per extra dimension).
"""
import argparse
import json
import math
import sys
from fractions import Fraction

C = ((1, 1, 1), (1, 1, -1), (1, -1, 0))
LIMIT = Fraction(250875384514, 10 ** 12)  # numerical reference only, not a certified upper bound

# boundary types for the unpaired end sites: (virtual cosine as seen from the left end,
# bonus on the diagonal).  For the right end the virtual cosine has the opposite sign.
#   'P+': the unpaired party answers (1,2) -> observables (+1,+1)
#   'P-': observables (-1,-1)
#   'Q' : observables (+1,-1) and the other party's third observable is -1 there
BOUNDARY = {"P+": (-1.0, 0.0), "P-": (1.0, 0.0), "Q": (0.0, 2.0)}


# ----------------------------------------------------------------------------
# float tools for symmetric tridiagonal matrices
# ----------------------------------------------------------------------------
def build_T(theta, left, right):
    d = len(theta) + 1
    c = [math.cos(t) for t in theta]
    cl, bl = BOUNDARY[left]
    cr, br = BOUNDARY[right]
    cr = -cr
    diag = [0.0] * d
    for i in range(d):
        cm = c[i - 1] if i > 0 else cl
        cp = c[i] if i < d - 1 else cr
        diag[i] = 2.0 * (cp - cm + 2.0 * cp * cm)
    diag[0] += bl
    diag[d - 1] += br
    off = [2.0 * math.sin(t) for t in theta]
    return diag, off


def sturm_count(diag, off, x):
    """Number of eigenvalues of the tridiagonal matrix that are < x."""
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


def rayleigh(diag, off, v):
    d = len(diag)
    num = sum(diag[i] * v[i] * v[i] for i in range(d))
    num += 2.0 * sum(off[i] * v[i] * v[i + 1] for i in range(d - 1))
    return num / sum(x * x for x in v)


def solve_tridiag(a, b, rhs):
    """Thomas algorithm for a symmetric tridiagonal system (diag a, off-diagonal b)."""
    n = len(a)
    cp = [0.0] * n
    dp = [0.0] * n
    piv = a[0] if a[0] != 0.0 else 1e-300
    cp[0] = b[0] / piv if n > 1 else 0.0
    dp[0] = rhs[0] / piv
    for i in range(1, n):
        piv = a[i] - b[i - 1] * cp[i - 1]
        if piv == 0.0:
            piv = 1e-300
        cp[i] = b[i] / piv if i < n - 1 else 0.0
        dp[i] = (rhs[i] - b[i - 1] * dp[i - 1]) / piv
    x = [0.0] * n
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def top_eigenpair(diag, off, v0=None):
    """Largest eigenvalue and (positive, unit) eigenvector of a tridiagonal matrix with
    positive off-diagonals.  Floating-point Sturm counts estimate the largest eigenvalue;
    the vector comes from inverse iteration with a shift
    above the spectrum (negative definite system, stable without pivoting)."""
    d = len(diag)
    gersh = max(
        diag[i] + (abs(off[i - 1]) if i > 0 else 0.0) + (abs(off[i]) if i < d - 1 else 0.0)
        for i in range(d)
    )
    scale = max(1.0, abs(gersh))
    if v0 is None:
        lo, hi = max(diag), gersh + 1e-9 * scale
        v0 = [1.0] * d
    else:
        lo = rayleigh(diag, off, v0)  # numerical starting point for the lower bracket
        step = 1e-13 * scale
        hi = lo + step
        while sturm_count(diag, off, hi) != d:
            lo = hi
            step *= 4.0
            hi = lo + step
    while hi - lo > 2e-15 * scale:
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if sturm_count(diag, off, mid) == d:
            hi = mid
        else:
            lo = mid
    mu = hi + 1e-14 * scale
    v = list(v0)
    for _ in range(4):
        v = solve_tridiag([x - mu for x in diag], off, v)
        nrm = math.sqrt(sum(x * x for x in v))
        v = [x / nrm for x in v]
    if sum(v) < 0.0:
        v = [-x for x in v]
    return rayleigh(diag, off, v), v


# ----------------------------------------------------------------------------
# see-saw (exact coordinate ascent on the angles, Perron vector for the state)
# ----------------------------------------------------------------------------
def seesaw(theta, left, right, max_iter=200000, tol=2e-15, patience=25):
    theta = list(theta)
    d = len(theta) + 1
    cl = BOUNDARY[left][0]
    cr = -BOUNDARY[right][0]
    diag, off = build_T(theta, left, right)
    S, v = top_eigenpair(diag, off)
    calm = 0
    it = 0
    for it in range(1, max_iter + 1):
        for parity in (0, 1):  # Alice's bonds, then Bob's bonds
            c = [math.cos(t) for t in theta]
            for i in range(parity, d - 1, 2):
                cm = c[i - 1] if i > 0 else cl
                cp = c[i + 1] if i < d - 2 else cr
                k = 2.0 * v[i] * v[i] * (1.0 + 2.0 * cm) + 2.0 * v[i + 1] * v[i + 1] * (2.0 * cp - 1.0)
                theta[i] = math.atan2(4.0 * v[i] * v[i + 1], k)
        diag, off = build_T(theta, left, right)
        S_new, v = top_eigenpair(diag, off, v)
        calm = calm + 1 if abs(S_new - S) <= tol else 0
        S = S_new
        if calm >= patience:
            break
    return S, theta, v, it


LAYOUTS = {
    # name: (left boundary, right boundary, initial angles)
    "one-sided": ("Q", "P+", lambda d: [math.radians(30.0)] * (d - 1)),
    "two-sided": (
        "P+",
        "P+",
        lambda d: [math.radians(150.0)] * ((d - 1) // 2) + [math.radians(30.0)] * ((d - 1) - (d - 1) // 2),
    ),
}


def optimise(d, layout):
    if layout == "auto":
        cands = [optimise(d, name) for name in ("one-sided", "two-sided")]
        return max(cands, key=lambda r: r["S"])
    left, right, init = LAYOUTS[layout]
    S, theta, v, it = seesaw(init(d), left, right)
    return {"layout": layout, "left": left, "right": right, "S": S, "theta": theta, "v": v, "iters": it}


# ----------------------------------------------------------------------------
# exact rational construction
# ----------------------------------------------------------------------------
def rational_half_tangent(theta, max_den):
    """Integers (p, q), q > 0 < p, with p/q ~ tan(theta/2) and max(p, q) <= max_den."""
    t = math.tan(0.5 * theta)
    if t <= 1.0:
        f = Fraction(t).limit_denominator(max_den)
        p, q = f.numerator, f.denominator
    else:
        f = Fraction(1.0 / t).limit_denominator(max_den)
        q, p = f.numerator, f.denominator
    if p <= 0 or q <= 0:
        raise ValueError("degenerate angle; raise --max-den")
    return p, q


def exact_T(pq, left, right):
    """Exact tridiagonal chain matrix for rational half-angle tangents."""
    d = len(pq) + 1
    c = [Fraction(q * q - p * p, q * q + p * p) for p, q in pq]
    s = [Fraction(2 * p * q, q * q + p * p) for p, q in pq]
    cl, bl = (int(x) for x in BOUNDARY[left])    # the table holds small integers
    cr, br = (int(x) for x in BOUNDARY[right])
    cr = -cr
    diag = []
    for i in range(d):
        cm = c[i - 1] if i > 0 else cl
        cp = c[i] if i < d - 1 else cr
        diag.append(2 * (cp - cm + 2 * cp * cm))
    diag[0] += bl
    diag[d - 1] += br
    off = [2 * x for x in s]
    return diag, off


def build_projectors(pq, left, right):
    """Exact projectors A1..A3, B1..B3 (lists of rows of Fractions/ints)."""
    d = len(pq) + 1
    half = Fraction(1, 2)
    A = [[[0] * d for _ in range(d)] for _ in range(3)]
    B = [[[0] * d for _ in range(d)] for _ in range(3)]

    def block(M, i, a, b, c2):
        M[i][i] = a
        M[i][i + 1] = b
        M[i + 1][i] = b
        M[i + 1][i + 1] = c2

    for i, (p, q) in enumerate(pq):
        n = p * p + q * q
        pp, qq, cross = Fraction(p * p, n), Fraction(q * q, n), Fraction(p * q, n)
        if i % 2 == 0:  # Alice's bond: X1 = c sz + s sx, X2 = c sz - s sx, Y3 = -sx
            block(A[0], i, pp, -cross, qq)  # A1 = (1 - X1)/2 = projector onto (p, -q)
            block(A[1], i, pp, cross, qq)   # A2 = (1 - X2)/2 = projector onto (p,  q)
            block(B[2], i, half, -half, half)  # B3 = (1 + Y3)/2 = projector onto (1, -1)
        else:           # Bob's bond: Y1 = c sz + s sx, Y2 = c sz - s sx, X3 = -sx
            block(B[0], i, qq, cross, pp)   # B1 = (1 + Y1)/2 = projector onto (q,  p)
            block(B[1], i, qq, -cross, pp)  # B2 = (1 + Y2)/2 = projector onto (q, -p)
            block(A[2], i, half, half, half)   # A3 = (1 - X3)/2 = projector onto (1,  1)

    def end_site(site, kind, bob_unpaired):
        # 1x1 blocks: observables (o1, o2) of the unpaired party and o3 of the other party
        o1, o2, o3 = {"P+": (1, 1, 1), "P-": (-1, -1, 1), "Q": (1, -1, -1)}[kind]
        if bob_unpaired:   # B = (1 + Y)/2, A3 = (1 - X3)/2
            B[0][site][site] = (1 + o1) // 2
            B[1][site][site] = (1 + o2) // 2
            A[2][site][site] = (1 - o3) // 2
        else:              # A = (1 - X)/2, B3 = (1 + Y3)/2
            A[0][site][site] = (1 - o1) // 2
            A[1][site][site] = (1 - o2) // 2
            B[2][site][site] = (1 + o3) // 2

    end_site(0, left, True)                      # bond 0 is Alice's, so Bob is unpaired at site 0
    end_site(d - 1, right, (d - 2) % 2 == 0)     # whoever does not own the last bond
    return A, B


def score_from_definition(state, A, B):
    """Exact I3322 value straight from the definition (Schmidt-diagonal state)."""
    d = len(state)
    norm = sum(x * x for x in state)

    def e1(M):
        return sum(state[k] * state[k] * M[k][k] for k in range(d))

    def e2(M, N):
        tot = 0
        for k in range(d):
            rk, nk = M[k], N[k]
            for l in range(d):
                if rk[l] != 0 and nk[l] != 0:
                    tot += state[k] * state[l] * rk[l] * nk[l]
        return tot

    val = -2 * e1(A[0]) - e1(A[1]) - e1(B[0])
    for i in range(3):
        for j in range(3):
            if C[i][j]:
                val += C[i][j] * e2(A[i], B[j])
    return Fraction(val) / norm


def score_from_chain(state, diag, off):
    d = len(state)
    num = sum(diag[i] * state[i] * state[i] for i in range(d))
    num += 2 * sum(off[i] * state[i] * state[i + 1] for i in range(d - 1))
    return (Fraction(num) / sum(x * x for x in state) - 4) / 4


def is_projector(M):
    d = len(M)
    for i in range(d):
        for j in range(d):
            if M[i][j] != M[j][i]:
                return False
    nz = [[k for k in range(d) if M[i][k] != 0] for i in range(d)]
    for i in range(d):
        acc = {}
        for k in nz[i]:
            a = M[i][k]
            for j in nz[k]:
                acc[j] = acc.get(j, 0) + a * M[k][j]
        for j in range(d):
            if acc.get(j, 0) != M[i][j]:
                return False
    return True


def entry_to_json(x):
    x = Fraction(x)
    return x.numerator if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)


def decimal(fr, digits=18):
    fr = Fraction(fr)
    sign = "-" if fr < 0 else ""
    fr = abs(fr)
    scaled = (fr.numerator * 10 ** digits) // fr.denominator
    whole, frac = divmod(scaled, 10 ** digits)
    return "%s%d.%0*d" % (sign, whole, digits, frac)


def make_witness(d, layout="auto", max_den=2000, state_scale=10 ** 9, log=print):
    opt = optimise(d, layout)
    left, right = opt["left"], opt["right"]
    pq = [rational_half_tangent(t, max_den) for t in opt["theta"]]
    diag_x, off_x = exact_T(pq, left, right)
    # Perron vector of the *rationalised* chain, then round to integers
    S_rat, v = top_eigenpair([float(x) for x in diag_x], [float(x) for x in off_x], opt["v"])
    vmax = max(v)
    state = [max(1, int(round(x / vmax * state_scale))) for x in v]
    A, B = build_projectors(pq, left, right)
    for name, M in zip(("A1", "A2", "A3", "B1", "B2", "B3"), A + B):
        if not is_projector(M):
            raise AssertionError("%s is not an exact symmetric idempotent" % name)
    score = score_from_definition(state, A, B)
    if score != score_from_chain(state, diag_x, off_x):
        raise AssertionError("definition and chain formula disagree")
    witness = {
        "state": state,
        "A": [[[entry_to_json(x) for x in row] for row in M] for M in A],
        "B": [[[entry_to_json(x) for x in row] for row in M] for M in B],
    }
    info = {
        "d": d,
        "layout": opt["layout"],
        "seesaw_iterations": opt["iters"],
        "float_optimum": (opt["S"] - 4.0) / 4.0,
        "float_rationalised_optimum": (S_rat - 4.0) / 4.0,
        "score": score,
        "max_pq": max(max(p, q) for p, q in pq),
        "max_state": max(state),
        "min_state": min(state),
    }
    if log:
        log("d = %d, layout = %s (%d see-saw sweeps)" % (d, info["layout"], info["seesaw_iterations"]))
        log("float optimum of the chain model     I = %.15f" % info["float_optimum"])
        log("float optimum after rational angles  I = %.15f" % info["float_rationalised_optimum"])
        log("EXACT score of the written witness   I = %s" % decimal(score))
        log("  score - 1/4            = %s  (%s)" % (decimal(score - Fraction(1, 4)), "> 0" if score > Fraction(1, 4) else "NOT > 0"))
        log("  0.250875384514 - score = %s" % decimal(LIMIT - score))
        log("  max(p, q) = %d, state integers in [%d, %d]" % (info["max_pq"], info["min_state"], info["max_state"]))
    return witness, info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--d", type=int, default=128, help="local dimension (default 128)")
    ap.add_argument("--layout", choices=["auto", "one-sided", "two-sided"], default="auto",
                    help="chain layout; auto picks the better float optimum (default)")
    ap.add_argument("--max-den", type=int, default=2000,
                    help="bound on the integers p, q with tan(theta/2) = p/q (default 2000)")
    ap.add_argument("--state-scale", type=int, default=10 ** 9,
                    help="largest Schmidt integer (default 10^9)")
    ap.add_argument("--out", default="witness.json", help="output path (default witness.json)")
    args = ap.parse_args(argv)
    if args.d < 2:
        ap.error("--d must be at least 2")
    witness, info = make_witness(args.d, args.layout, args.max_den, args.state_scale)
    with open(args.out, "w") as fh:
        json.dump(witness, fh, separators=(",", ":"))
        fh.write("\n")
    print("wrote %s" % args.out)
    return 0 if info["score"] > Fraction(1, 4) else 1


if __name__ == "__main__":
    sys.exit(main())
