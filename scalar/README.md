# Bounding the I₃₃₂₂ score for all dimensions

**Result.** In the convention of the [project README](../README.md), every quantum strategy scores at most **q = 0.250875385**. This covers binary effects and arbitrary Hilbert spaces with commuting parties. The [105-dimensional witness](../results/d105.json) scores more than 0.25087439445948. The gap to the supremum is therefore less than 0.000000991.

The scalar inequality and change of variables come from [Seth Douglas, arXiv:2609.05555v2, pp. 4–6](https://arxiv.org/pdf/2609.05555v2#page=4). We generated our own rational function values and use only the sufficient direction of the reduction. The argument below needs neither the paper's numerical enclosure nor its results about attainment or asymptotic dimension. The operator argument is a written mathematical proof. The finite scalar inequalities have two executable checks. There is no Lean formalization here.

## Reproduce

From the project root run

```sh
python3 scalar/check.py
python3 scalar/crosscheck.py
python3 results/verify.py
```

The first two commands use only the Python standard library. The last also needs the Rust checker built as described in the project README. To reproduce the search, run `python3 scalar/search.py 50000 candidate.txt` and `cmp candidate.txt scalar/knots.txt` in a directory with no existing candidate.txt. Floating-point search only finds a candidate. Neither exact checker calls it.

## 1. From numbers to operators

Use the paper's labels. If the project settings are (a,b,c) and (d,e,f), take (A₁,A₂,A₃) = (e,d,f) and (B₁,B₂,B₃) = (b,a,c). There is no scale or constant adjustment.

First assume projectors. Let

    X = A₁ + A₂ − I       Y = A₂ − A₁
    U = B₁ + B₂ − I       V = B₂ − B₁
    T = Y (2B₃ − I)       W = (2A₃ − I) V
    δ(x,u) = xu + (x−u)/2 − 1
    b²(t) = (1−t²)/4.

Direct expansion gives the score operator D = δ(X,U) + (T+W)/2. This is a multilinear identity in sums of products of one observable per party. The cross-check verifies its coefficients by testing the Boolean cube. No two different settings on one side need commute.

The projection identities give XY = −YX and X²+Y² = I, and likewise for U,V. Thus X and U are commuting self-adjoint contractions. T is self-adjoint, anticommutes with X and squares to I−X². The same holds for W relative to U.

Suppose a continuous, strictly positive function g on [−1,1] satisfies

    δ(x,u) + h(x) + g(u) ≤ q      for every x,u in [−1,1],
    h(t) = b²(t)/g(t).

Applying the same inequality at (−u,−x) preserves δ. Average the two inequalities. With H(t) = (g(t)+h(−t))/2 this gives

    δ(x,u) + H(−x) + H(u) ≤ q.

For a self-adjoint pair Z,R with ZR = −RZ and R² = I−Z², put F = g(Z). Functional calculus gives R g(Z) = g(−Z) R, first for polynomials and then by uniform approximation. Since g has a positive minimum, F is invertible. Completing a square gives

    0 ≤ (F^(1/2) − F^(−1/2) R/2)* (F^(1/2) − F^(−1/2) R/2)
      = F − R + R F^(−1) R/4
      = 2 H(Z) − R.

Use (Z,R) = (−X,T) and (U,W). By joint functional calculus for the commuting pair X,U,

    D ≤ δ(X,U) + H(−X) + H(U) ≤ q I.

For binary effects, adjoin one ancillary two-dimensional factor per party. Dilate each yes effect E on its own party's factor to the projection

    [ E             √(E(I−E)) ]
    [ √(E(I−E))    I−E        ].

All cross-party entries still commute, since they are continuous functions of commuting effects and the ancillas are separate. Compression to the first coordinate of each ancilla preserves each marginal and joint term. This extends the bound to effects, and taking expectations covers mixed as well as pure states.

## 2. From finitely many integers to every x and u

The file [knots.txt](knots.txt) gives integers Gᵢ at grid indices i = −n,…,n with n = 50,000. Set xᵢ = i/n, g(xᵢ) = Gᵢ/M, M = 10¹⁵, and interpolate linearly. All Gᵢ are positive.

For each grid point compute

    kᵢ = q + 1 − xᵢ/2 − maxⱼ [g(xⱼ) + (xᵢ−1/2)xⱼ].

The inner expression is affine in u between adjacent grid points, so the maximum covers all u. Interpolate the kᵢ linearly to obtain k(x). For any fixed u, q−δ(x,u)−g(u) is affine in x and dominates k at each knot. It therefore dominates k throughout the interval. It suffices to prove

    4 g(x) k(x) + x² − 1 ≥ 0.

This is a quadratic on each interval. The [integer checker](check.py) scales kᵢ by 2n²M and the quadratic by n²M². It checks both endpoints and any interior minimum. Maximizing indices in the definition of kᵢ cannot decrease with i because the larger index has the larger slope. This permits divide-and-conquer without assumptions about g's concavity.

The [second checker](crosscheck.py) instead takes the upper hull of the knot points and uses exact fractions. On each interval it expresses the quadratic as A(1−t)² + 2Bt(1−t) + Ct². With A,C nonnegative, this is nonnegative for 0 ≤ t ≤ 1 exactly when B ≥ 0 or B² ≤ AC. This checks the whole continuum with no rounding tolerance.

As a negative control, substituting q = 0.250875384914 while leaving the knot file fixed passes every endpoint but fails the quadratic test on 399 intervals. Both checkers first reject the interval [−44683/50000, −44682/50000]. This rejects that particular interpolation certificate at the tighter level. It does not rule out that level as an upper bound.

## 3. Limits of the result

The exact score at d = 256 and this upper bound enclose the supremum in an interval of width below 5 × 10⁻¹⁰. This neither locates the supremum exactly nor proves that any particular finite dimension is necessary. The paper reports tighter enclosures elsewhere. The purpose here is a self-contained check of the target accuracy.
