#!/usr/bin/env python3
"""Exact, self-contained checker for an I3322 witness file (standard library only).

Shares no code with gen_witness.py.  Usage:

    python3 verify_witness.py [witness.json] [--kron]

Format checked:
    {"state": [int, ...], "A": [M, M, M], "B": [M, M, M]}
with each M a dense d x d array of rows whose entries are JSON integers or strings "p/q"
(q > 0).  Checks, all in exact rational arithmetic:
    * the state is a nonzero integer vector (the Schmidt vector of a pure state
      |psi> = sum_k s_k |k>|k> / sqrt(sum_k s_k^2));
    * every matrix is symmetric and idempotent (M*M == M), i.e. an orthogonal projector;
    * the score
          I = -2<A1> - <A2> - <B1> + sum_ij C_ij <A_i (x) B_j>,
          C = [[1,1,1],[1,1,-1],[1,-1,0]],
      is strictly larger than 1/4 (the qubit maximum; the local bound is 0).
--kron additionally evaluates every <A_i (x) B_j> as the literal four-index sum over the
d^2-dimensional state vector (only sensible for small d; refused above d = 40).
Exit status 0 iff every check passes.
"""
import json
import re
import sys
from fractions import Fraction

C = ((1, 1, 1), (1, 1, -1), (1, -1, 0))
QUBIT_MAX = Fraction(1, 4)
LITERATURE_LIMIT = Fraction(250875384514, 10 ** 12)
FRACTION_RE = re.compile(r"^(-?[0-9]+)/([0-9]+)$")


class Invalid(Exception):
    pass


def parse_entry(x, where):
    if isinstance(x, bool):
        raise Invalid("%s: boolean entry" % where)
    if isinstance(x, int):
        return x
    if isinstance(x, str):
        m = FRACTION_RE.match(x)
        if not m:
            raise Invalid("%s: %r is not 'p/q'" % (where, x))
        num, den = int(m.group(1)), int(m.group(2))
        if den <= 0:
            raise Invalid("%s: denominator must be positive" % where)
        fr = Fraction(num, den)
        return fr.numerator if fr.denominator == 1 else fr
    raise Invalid("%s: entry of type %s (need integer or 'p/q' string)" % (where, type(x).__name__))


def parse_matrix(m, d, name):
    if not isinstance(m, list) or len(m) != d:
        raise Invalid("%s: expected %d rows" % (name, d))
    out = []
    for i, row in enumerate(m):
        if not isinstance(row, list) or len(row) != d:
            raise Invalid("%s: row %d does not have %d entries" % (name, i, d))
        out.append([parse_entry(x, "%s[%d][%d]" % (name, i, j)) for j, x in enumerate(row)])
    return out


def load(path):
    with open(path) as fh:
        raw = json.load(fh)
    if not isinstance(raw, dict) or set(raw) != {"state", "A", "B"}:
        raise Invalid("top level must be an object with exactly the keys state, A, B")
    state = raw["state"]
    if not isinstance(state, list) or not state:
        raise Invalid("state must be a non-empty list")
    for k, x in enumerate(state):
        if isinstance(x, bool) or not isinstance(x, int):
            raise Invalid("state[%d] is not an integer" % k)
    if all(x == 0 for x in state):
        raise Invalid("state is the zero vector")
    d = len(state)
    mats = {}
    for party in ("A", "B"):
        if not isinstance(raw[party], list) or len(raw[party]) != 3:
            raise Invalid("%s must be a list of three matrices" % party)
        for i in range(3):
            name = "%s%d" % (party, i + 1)
            mats[name] = parse_matrix(raw[party][i], d, name)
    return state, mats


def check_projector(M, name):
    d = len(M)
    for i in range(d):
        for j in range(i + 1, d):
            if M[i][j] != M[j][i]:
                raise Invalid("%s is not symmetric at (%d,%d)" % (name, i, j))
    # exact M*M == M; zero entries are skipped only because they contribute exactly 0
    nonzero = [[k for k in range(d) if M[i][k] != 0] for i in range(d)]
    for i in range(d):
        acc = [0] * d
        for k in nonzero[i]:
            a = M[i][k]
            rk = M[k]
            for j in nonzero[k]:
                acc[j] += a * rk[j]
        for j in range(d):
            if acc[j] != M[i][j]:
                raise Invalid("%s is not idempotent at (%d,%d)" % (name, i, j))
    return sum(M[i][i] for i in range(d))  # trace = rank


def marginal(state, M):
    return sum(Fraction(state[k] * state[k]) * M[k][k] for k in range(len(state)))


def correlator(state, M, N):
    """sum_kl s_k s_l M_kl N_kl  ( = <psi| M (x) N |psi> * sum_k s_k^2 )."""
    d = len(state)
    tot = Fraction(0)
    for k in range(d):
        mk, nk, sk = M[k], N[k], state[k]
        if sk == 0:
            continue
        for l in range(d):
            if mk[l] != 0 and nk[l] != 0 and state[l] != 0:
                tot += sk * state[l] * mk[l] * nk[l]
    return tot


def correlator_kron(state, M, N):
    """Literal <psi| M (x) N |psi> * norm with psi[(i,j)] = s_i * delta_ij as a d^2 vector."""
    d = len(state)
    psi = [[state[i] if i == j else 0 for j in range(d)] for i in range(d)]
    tot = Fraction(0)
    for i in range(d):
        for j in range(d):
            if psi[i][j] == 0:
                continue
            for k in range(d):
                if M[i][k] == 0:
                    continue
                for l in range(d):
                    if psi[k][l] != 0 and N[j][l] != 0:
                        tot += psi[i][j] * M[i][k] * N[j][l] * psi[k][l]
    return tot


def decimal(fr, digits=18):
    fr = Fraction(fr)
    sign = "-" if fr < 0 else ""
    fr = abs(fr)
    scaled = (fr.numerator * 10 ** digits) // fr.denominator
    whole, frac = divmod(scaled, 10 ** digits)
    return "%s%d.%0*d" % (sign, whole, digits, frac)


def main(argv):
    args = [a for a in argv if not a.startswith("--")]
    flags = [a for a in argv if a.startswith("--")]
    path = args[0] if args else "witness.json"
    try:
        state, mats = load(path)
        d = len(state)
        print("file            : %s" % path)
        print("local dimension : %d" % d)
        ranks = {name: check_projector(M, name) for name, M in mats.items()}
        print("projectors      : all six symmetric and idempotent (exact); ranks %s"
              % ", ".join("%s=%s" % (n, ranks[n]) for n in sorted(ranks)))
        norm = sum(x * x for x in state)
        A = [mats["A1"], mats["A2"], mats["A3"]]
        B = [mats["B1"], mats["B2"], mats["B3"]]
        total = -2 * marginal(state, A[0]) - marginal(state, A[1]) - marginal(state, B[0])
        for i in range(3):
            for j in range(3):
                if C[i][j]:
                    total += C[i][j] * correlator(state, A[i], B[j])
        score = Fraction(total) / norm
        if "--kron" in flags:
            if d > 40:
                raise Invalid("--kron refused for d > 40 (d^4 terms)")
            t2 = -2 * marginal(state, A[0]) - marginal(state, A[1]) - marginal(state, B[0])
            for i in range(3):
                for j in range(3):
                    if C[i][j]:
                        t2 += C[i][j] * correlator_kron(state, A[i], B[j])
            if Fraction(t2) / norm != score:
                raise Invalid("literal tensor-product evaluation disagrees")
            print("kron check      : literal d^2-dimensional evaluation agrees exactly")
    except Invalid as exc:
        print("INVALID: %s" % exc)
        return 2
    print("state           : %d integers, min |s| = %d, max |s| = %d"
          % (d, min(abs(x) for x in state), max(abs(x) for x in state)))
    print("score (exact)   : %s" % decimal(score, 24))
    print("score - 1/4     : %s" % decimal(score - QUBIT_MAX, 24))
    print("0.250875384514 - score : %s" % decimal(LITERATURE_LIMIT - score, 24))
    print("exact fraction  : numerator has %d digits, denominator has %d digits"
          % (len(str(abs(score.numerator))), len(str(score.denominator))))
    if score > QUBIT_MAX:
        print("RESULT: VALID, score is strictly greater than 1/4")
        return 0
    print("RESULT: projectors are valid but the score does NOT exceed 1/4")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
