#!/usr/bin/env python3
"""Turn a floating-point Gram matrix from ipm.py / npa into an exact certificate.

Not part of the proof: whatever this writes is judged by check.py alone.

  1. N_ij = round(den * X_ij)                       (integers)
  2. every coefficient identity of
         4(beta - S) = (1/den) sum_ij N_ij m_i* m_j
     is a statement "the entries of one class sum to a known integer", and the
     classes partition the entries, so each class is repaired independently by
     spreading its integer residual over its entries as evenly as possible;
  3. the diagonal class (the word 1) absorbs the slack den*(4 beta + 4) - tr N,
     i.e. a multiple of the identity is added: that is what makes N positive
     definite when beta is slightly above the relaxation value.

usage: gen_cert.py RAW.json OUT.json --den D (--beta P/Q | --digits K) [--name NAME]
   --digits K : search the smallest beta with K decimals that check.py accepts
"""
import json
import sys
from fractions import Fraction

import check


def monomials(raw):
    """The solver's letters 0,1,2 are check.py's 1,2,3."""
    return [(tuple(c + 1 for c in a), tuple(c + 1 for c in b)) for a, b in raw["monomials"]]


def equations(mons, beta):
    """(*) as equations: the coefficients of 4(beta - S), and for each word other
    than 1 (up to adjoint) the off-diagonal entries i < j that produce it."""
    S = check.bell_in_observables()
    tgt = {w: -4 * c for w, c in S.items()}
    tgt[check.ONE] = tgt.get(check.ONE, 0) + 4 * beta
    classes = {}
    for i in range(len(mons)):
        ai = check.adj(mons[i])
        for j in range(i + 1, len(mons)):
            w = check.mul(ai, mons[j])
            classes.setdefault(min(w, check.adj(w)), []).append((i, j))
    return tgt, classes


def build(raw, den, beta):
    mons = monomials(raw)
    n = len(mons)
    X = raw["X"]
    N = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = (Fraction(X[i][j]) + Fraction(X[j][i])) / 2 * den
            N[i][j] = N[j][i] = int(round(v))
    tgt, classes = equations(mons, beta)
    for key, pairs in classes.items():
        selfadj = key == check.adj(key)
        t = Fraction(tgt.get(key, 0)) * den
        if selfadj:
            t /= 2
        if t.denominator != 1:
            raise SystemExit(f"den must make {key} target integral")
        r = int(t) - sum(N[i][j] for i, j in pairs)
        k = len(pairs)
        base, extra = divmod(r, k)
        for idx, (i, j) in enumerate(pairs):
            N[i][j] += base + (1 if idx < extra else 0)
            N[j][i] = N[i][j]
    t = Fraction(tgt[check.ONE]) * den
    if t.denominator != 1:
        raise SystemExit("den * (4 beta + 4) must be an integer")
    r = int(t) - sum(N[i][i] for i in range(n))
    base, extra = divmod(r, n)
    for i in range(n):
        N[i][i] += base + (1 if i < extra else 0)
    return mons, N, r


def to_cert(name, raw, den, beta, mons, N):
    n = len(mons)
    return {
        "name": name,
        "claim": "4*(beta - S) = (1/den) * sum_ij gram_ij * m_i^dagger * m_j with gram positive semidefinite",
        "beta": str(beta),
        "relaxation": raw["level"],
        "blocks": [{
            "den": den,
            "basis": [[list(a), list(b)] for a, b in mons],
            "gram": [[N[i][j] for j in range(i, n)] for i in range(n)],
        }],
    }


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    opt = dict(zip(argv[3::2], argv[4::2]))
    with open(argv[1]) as f:
        raw = json.load(f)
    den = int(opt["--den"])
    name = opt.get("--name", f"level-{raw['level']}")
    quiet = lambda *a: None
    if "--beta" in opt:
        beta = Fraction(opt["--beta"])
        mons, N, slack = build(raw, den, beta)
    else:
        digits = int(opt["--digits"])
        step = Fraction(1, 10 ** digits)
        # start just above the primal value reached by the solver
        beta = Fraction(int((Fraction(raw["pobj"]) - 4) / 4 / step), 10 ** digits)
        for _ in range(100000):
            beta += step
            mons, N, slack = build(raw, den, beta)
            if slack <= 0:
                continue
            # the search itself uses the cheap test; the full check below uses all of them
            if check.psd_gershgorin(N, den)[0] or (len(N) <= 100 and check.psd_bareiss(N)[0]):
                break
        else:
            raise SystemExit("no feasible beta found")
    cert = to_cert(name, raw, den, beta, mons, N)
    ok = check.verify(cert, "all", quiet)
    with open(argv[2], "w") as f:
        json.dump(cert, f, separators=(",", ":"))
    print(f"{name}: n = {len(mons)}, den = {den}, beta = {beta} = {float(beta):.12f}, "
          f"diagonal slack = {slack}/{den}, check.py verdict: {'VERIFIED' if ok else 'FAILED'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
