# I3322: exact finite-dimensional witnesses

An explicit quantum strategy in local dimension 128, with exactly rational projectors
and an integer Schmidt vector, whose I3322 value is

    I = 0.250875208974753830414245...

That is strictly above the qubit maximum 1/4 and 1.755e-7 below the
numerical reference 0.250875384514. The witness score is checked in exact arithmetic.
The reference is an estimate, so this difference is not a certified gap to the maximum.

## Files

| file | what it is |
| --- | --- |
| `witness.json` | main witness, d = 128, exact score 0.2508752089747538... |
| `gen_witness.py` | generator (optimise, rationalise, self-check, write) |
| `verify_witness.py` | exact checker, shares no code with the generator |
| `bell_check.py` | float cross-check against the full d^2-dimensional Bell operator |
| `reproduce.sh` | verifies the shipped files, regenerates them, compares bytes |
| `extra/witness_d12_small.json` | d = 12 with two-digit integers, score 0.2500205778... |
| `extra/witness_d256.json` | d = 256, score 0.2508753845023530..., 1.165e-11 below the numerical reference |
| `SHA256SUMS` | checksums of the three witness files |

Everything is standard-library Python 3 (tested with 3.14.10). There is no numpy,
no build step and nothing to install.

## Reproduce

    ./reproduce.sh                           # about 5 s; exit 0 means all checks passed
    python3 verify_witness.py witness.json   # exact check of one file, 0.05 s
    python3 gen_witness.py                   # rewrites witness.json (d = 128), about 1 s
    python3 bell_check.py witness.json       # optional float cross-check, about 17 s

Other dimensions:

    python3 gen_witness.py --d 12 --layout one-sided --max-den 20 --state-scale 50 \
        --out extra/witness_d12_small.json
    python3 gen_witness.py --d 256 --max-den 20000 --state-scale 1000000000000 \
        --out extra/witness_d256.json
    python3 gen_witness.py --d 64 --out w64.json

`verify_witness.py` exits 0 only if the file has the expected shape, all six matrices
are exactly symmetric and idempotent, and the exact score is strictly above 1/4. With
`--kron` (d <= 40) it also evaluates every correlator as the literal four-index sum
over the d^2-dimensional state vector.

## Format and convention

    {"state": [integer, ...], "A": [A1, A2, A3], "B": [B1, B2, B3]}

`state` is the unnormalised Schmidt vector s of the pure state
|psi> = sum_k s_k |k>|k> / sqrt(sum_k s_k^2). Each matrix is a dense d x d array of
rows. An entry is a JSON integer or a string `"p/q"` in lowest terms with q > 0. The
matrices are the "yes" projectors of binary measurements.

    I = -2<A1> - <A2> - <B1> + sum_ij C_ij <A_i (x) B_j>,   C = [[1,1,1],[1,1,-1],[1,-1,0]]
    <A (x) B> = sum_kl s_k s_l A_kl B_kl / sum_k s_k^2
    <A>       = sum_k s_k^2 A_kk / sum_k s_k^2

The local bound is 0 and the qubit maximum is 1/4. The Schmidt integers stay below
2^53, so the file survives JSON parsers that read numbers as doubles.

## Construction

Write X_i = 1 - 2 A_i and Y_j = 2 B_j - 1 for the +-1 observables. Then

    4I + 4 = <X1> + <X2> + <Y1> + <Y2>
             - <(X1+X2) (x) (Y1+Y2)> - <(X1-X2) (x) Y3> - <X3 (x) (Y1-Y2)>

Take the Schmidt basis as the sites 0..d-1 of a chain. Bond i joins sites i and i+1
and carries an angle theta_i, with c_i = cos(theta_i) and s_i = sin(theta_i).

* Even bonds are Alice's 2x2 blocks: X1 = c sz + s sx, X2 = c sz - s sx. Bob's Y3 is
  -sx on the same block.
* Odd bonds are Bob's 2x2 blocks: Y1 = c sz + s sx, Y2 = c sz - s sx. Alice's X3 is
  -sx on the same block.
* Each end site is unpaired for one party, who gets a 1x1 block there.

So the two parties' blocks are shifted against each other by one site, which is what
stops the strategy from splitting into a direct sum of qubit strategies. Because the
state is Schmidt-diagonal, <M (x) N> only sees the entrywise product of M and N, and
the whole expression collapses onto the chain:

    4I + 4 = lam^T T lam / lam^T lam
    T[k][k]   = 2 (c_k - c_{k-1} + 2 c_k c_{k-1})
    T[k][k+1] = 2 s_k

T is tridiagonal with positive off-diagonals, so the best state for given angles is
its Perron vector. For a fixed state the dependence on one angle is
K_i cos(theta_i) + 4 lam_i lam_{i+1} sin(theta_i) with
K_i = 2 lam_i^2 (1 + 2 c_{i-1}) + 2 lam_{i+1}^2 (2 c_{i+1} - 1), so
theta_i = atan2(4 lam_i lam_{i+1}, K_i) is the exact optimum, and all even bonds (or
all odd bonds) can be updated at once. That is the usual see-saw, restricted to this
family, at O(d) cost per sweep.

End sites enter T through a virtual neighbouring cosine:

| type | unpaired party's observables | virtual cosine (left end / right end) | extra diagonal |
| --- | --- | --- | --- |
| `P+` | (+1, +1) | -1 / +1 | 0 |
| `P-` | (-1, -1) | +1 / -1 | 0 |
| `Q` | (+1, -1), other party's third observable -1 | 0 / 0 | +2 |

Exactness comes from rational points on the unit circle. With tan(theta_i / 2) = p/q,

    cos(theta_i) = (q^2 - p^2) / (q^2 + p^2),    sin(theta_i) = 2pq / (q^2 + p^2)

and every 2x2 block is the projector onto an integer vector:

    A1 -> (p, -q)    A2 -> (p, q)     B3 -> (1, -1)      on Alice's bonds
    B1 -> (q, p)     B2 -> (q, -p)    A3 -> (1, 1)       on Bob's bonds

A projector v v^T / (v.v) onto an integer vector is symmetric and idempotent over the
rationals, so nothing has to be rounded afterwards. The generator takes the float
optimum, replaces each tan(theta_i / 2) by its best rational approximation with
max(p, q) <= 2000, recomputes the Perron vector of the now rational T, scales it to a
largest entry of 10^9 and rounds to integers. Both roundings cost only at second
order: the d = 128 score drops by 1.3e-12.

## Two layouts, observed behavior

| layout | ends | angles | behaviour |
| --- | --- | --- | --- |
| one-sided | `Q` left, `P+` right | all cosines positive | state bound to the left end |
| two-sided | `P+` both | cosine changes sign once, in the middle | state bound to the centre, two tails |

Measured with this code (double precision):

* The one-sided layout first exceeds 1/4 at d = 12 (d = 11 gives 0.249854747, d = 12
  gives 0.250064365). It is the better layout up to d = 79, but it saturates at
  0.250868517665, which is 6.87e-6 below the numerical reference.
* The two-sided layout first exceeds 1/4 at d = 24, overtakes at d = 80, comes within
  1e-6 of 0.250875384514 from d = 105, and keeps converging. Its own large-d limit is
  0.25087538451394 (d = 384, 448, 512 agree to 1e-14).
* Both layouts have the same tail: the Schmidt coefficients fall off by about 0.9276
  per site. The two-sided gap therefore shrinks by about 0.9276 per added dimension,
  one decimal digit for every 31 dimensions.

The branch that looks better at small d appears to plateau below the reference.
The second branch approaches it in this numerical search. These observations do
not prove asymptotic rates or optimality.

Decimal displays of exact scores of generated witnesses (`--max-den 2000 --state-scale 10^9` up to d = 128,
`--max-den 20000 --state-scale 10^12` above):

| d | layout | exact score | 0.250875384514 - score |
| ---: | --- | --- | --- |
| 12 | one-sided | 0.250064365186494 | 8.110e-04 |
| 16 | one-sided | 0.250519601666471 | 3.558e-04 |
| 24 | one-sided | 0.250784910603789 | 9.047e-05 |
| 32 | one-sided | 0.250845462905718 | 2.992e-05 |
| 48 | one-sided | 0.250866518419596 | 8.866e-06 |
| 64 | one-sided | 0.250868336859974 | 7.048e-06 |
| 80 | two-sided | 0.250868770109050 | 6.614e-06 |
| 96 | two-sided | 0.250873424588792 | 1.960e-06 |
| 105 | two-sided | 0.250874394459485 | 9.901e-07 |
| 112 | two-sided | 0.250874798880597 | 5.856e-07 |
| 128 | two-sided | 0.250875208974753 | 1.755e-07 |
| 192 | two-sided | 0.250875383088335 | 1.426e-09 |
| 256 | two-sided | 0.250875384502353 | 1.165e-11 |

## Checks that were run

1. `verify_witness.py` on all three shipped files: valid, score > 1/4 exactly.
2. The generator asserts, in exact arithmetic, that the score computed from the
   definition equals the tridiagonal chain formula. This tests the derivation above.
3. A separate dense re-check of `witness.json` with no zero skipping (full d^3 products
   for all six matrices, 13 s): symmetric, idempotent, same score, and the identity
   4I + 4 = S for the +-1 observable form holds exactly.
4. `--kron` literal tensor-product evaluation agrees exactly for d = 12, 13, 30, 31,
   covering both layouts and both parities of d.
5. `bell_check.py` on `witness.json`: the largest eigenvalue of the full
   16384-dimensional Bell operator found by Lanczos equals the witness score to 1e-16,
   with eigen-residual 4.7e-10. For these six projectors no other state does better,
   as far as Lanczos can tell. The same holds at d = 12 and d = 31.
6. `reproduce.sh`: regenerated files are byte-identical to the shipped ones on the
   machine that produced them.
7. At d = 128, all nine end-type combinations, five centre positions, mixed layouts
   with an extra bound state parked at an end, and six random starts were tried. None
   beat the centred two-sided layout; mixed and random starts all relax to a single
   sign change.

## What is not established

* Optimality at fixed d. The witnesses are see-saw fixed points of one structured
  family. Nothing here proves that d = 128 cannot do better than 0.2508752090.
* The reference decimal is used only to interpret the search. See the
  [verified enclosure](../README.md) for the rigorous comparison and the
  [original construction](https://arxiv.org/abs/1006.3032) for context.
* Byte-identical regeneration on another platform. The optimiser calls libm, so a
  different libm could round an angle to a neighbouring rational. The result would
  still be a valid witness; `reproduce.sh` reports this case with exit status 3.
* Two variations were examined and dropped. First, rotating a block away from the
  symmetric orientation (X1, X2 placed symmetrically about sz, the partner's third
  observable equal to -sx). The chain matrix does not change at first order, and the
  2x2 Hessian of the score is negative definite when
  sin(theta_i) < 2 lam_i lam_{i+1} / (lam_i^2 + lam_{i+1}^2). That inequality holds on
  all 127 bonds of the d = 128 optimum (smallest margin 0.07), and the predicted loss
  was confirmed numerically on every bond at d = 12 and d = 31. Large rotations were
  not searched. Second, giving both parties the same block pairing, with the state on
  |n, n+1>, |0,0>, |n+1, n>. This halves the local dimension per chain site but ties
  the angles in pairs, and it scored far worse (0.2470 at local dimension 21).
