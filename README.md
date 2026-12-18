# I₃₃₂₂ | How close can a finite quantum system get?

Alice and Bob each receive one of three questions and answer yes or no. The I₃₃₂₂ Bell inequality assigns a score to the probabilities of their answers. How close can a finite quantum system get to the best possible quantum score, even when the competing systems can have infinitely many dimensions?

**The quantum supremum rounds to 0.250875385 at nine decimal places.** We verified this enclosure using exact rational arithmetic.

    0.25087538450235 < supremum ≤ 0.25087538470000

The [finite strategy](witness/extra/witness_d256.json) supplies the lower bound with 256 local dimensions per party. The [sum-of-squares certificate](bounds/upper.md) supplies the upper bound for every dimension, including infinite ones. Its key property is that the difference between the bound and the score is a sum of nonnegative terms. The [scalar proof](scalar/README.md) gives a separate upper bound of 0.250875385 and explains how both bounds extend from projections to binary effects.

With 105 dimensions per party the shortfall is below 0.000000991. With 256 it is below 0.000000000198. These are guaranteed errors for particular strategies. They leave open how few dimensions suffice for each tolerance.

See [the finite comparison](results/README.md) for checked scores and reproducible truncation results.

## Score convention

Write aᵢ and bⱼ for each party’s yes probability, and pᵢⱼ for both answering yes. Use the unscaled score

    S = −2a₁ − a₂ − b₁ + p₁₁ + p₁₂ + p₁₃
                        + p₂₁ + p₂₂ − p₂₃
                        + p₃₁ − p₃₂.

All 64 deterministic local assignments score at most zero. Taking mixtures preserves that bound. A two-dimensional reference strategy in [qubits.json](check/qubits.json) scores exactly 6/25. Its first two measurements have Bloch vectors (±3/5, 0, 4/5) and the third points along x. More generally, with vectors (±x, 0, z) and x²+z²=1, the maximally entangled two-qubit state gives z²+x−1 = 1/4−(x−1/2)². This explains the 1/4 benchmark without assuming any dimension theorem.

## Verification

Run from the repository root on Linux with recent stable Rust and Python 3.12 or later. The Python programs use only the standard library. Cargo downloads the locked Rust dependencies on the first build.

```sh
cargo build --manifest-path check/Cargo.toml --locked
python3 results/verify.py
```

The last line should report global gaps below 9.91e-7 and 1.98e-10. This runs from the saved certificates and witnesses. It requires no optimizer, GPU or quantum hardware.

To check just the tighter upper bound with Python, run both independent verifiers.

```sh
python3 bounds/check.py bounds/certs/level4_sym.json
python3 bounds/projectors.py
```

Additional checks include the Rust tests, a second scalar certificate verification and the full sum-of-squares test suite.

```sh
cargo test --manifest-path check/Cargo.toml --locked
python3 scalar/crosscheck.py
python3 bounds/test_all.py
```

## Reading the witnesses

The witness contains an integer vector `state` and three rational matrices per side in `A` and `B`. Entry i in the vector multiplies |i,i⟩. The checker divides by the squared norm when computing probabilities. Each matrix specifies the yes outcome. The checker verifies symmetry and idempotence exactly and uses the tensor product for distinct parties. Inputs are local research artifacts, with no limit on memory or integer size.

The CLI option `--above P/Q` requires a strict inequality for the full strategy, using exact arithmetic. The option `--curve` reports scores rounded down to 14 decimal places. Each row keeps the largest amplitudes by magnitude, breaking ties by original order. These are achievable scores for one particular truncation, with no guarantee of monotonicity or optimality. Each dimension is per party.

[The truncation argument](truncation.md) gives an error bound in terms of discarded state weight. The independent Python script checks every reported score via joint probabilities and tests the general truncation bound. An exact finite score is a lower bound on the optimum. To claim a particular gap to the optimum we also need a proven upper bound in the same convention.

[The rational approximation argument](rational.md) explains why real rational projectors suffice for approaching the best tensor product score, with an explicit overhead in dimension.

## Context and scope

This is a reproducibility project. It makes no claim to a new precision record or a proof of non-attainment. The calculations concern scores in a mathematical model. They do not determine whether physical infinities exist.

* [Pál and Vértesi](https://arxiv.org/abs/1006.3032) describe the finite strategies that motivate the [alternating block construction](witness/README.md).
* [Douglas, pp. 4–6](https://arxiv.org/pdf/2609.05555v2#page=4) gives the change of variables and scalar inequality used in the second upper bound.
* [Coladangelo](https://arxiv.org/abs/2609.06038) addresses the separate question of exact attainment.
* The [sum-of-squares calculation](bounds/upper.md) uses the Navascués–Pironio–Acín hierarchy. The repository contains the solver output and exact certificates so readers can verify the result independently of the numerical search.

Codex and Claude Fable agents contributed to the code, calculations and documentation. The proof includes written mathematical arguments and executable exact arithmetic checks. It has no formal proof assistant dependency.

## License

[MIT](LICENSE)
