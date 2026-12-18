# A finite reference for testing compression

The reference is the exact score of [one finite strategy](../witness/extra/witness_d256.json) with 256 local dimensions. We measure the absolute score difference. No claim about the true optimum enters this comparison.

* Retuning the two-sided construction at 105 dimensions per party scores 0.250874394459485… and loses about 9.90043 × 10⁻⁷ against that reference. The generated 104-dimensional candidate misses the tolerance. This does not exclude better 104-dimensional strategies.
* Keeping the largest Schmidt coefficients of the reference and compressing the measurements as in [truncation.md](../truncation.md) first reaches the same tolerance at 141 dimensions. The certificate uses both sides of the rounding interval for each earlier row of [d256.csv](d256.csv).
* These are mathematical scores for specified measurements. No physical device was run. The [sum-of-squares bound](../bounds/upper.md) certifies a shortfall below 0.000000991 at d = 105 and below 0.000000000198 at d = 256. The [scalar certificate](../scalar/README.md) independently puts the latter shortfall below 0.0000000005.

## Check the comparison

From the project root after building the checker, run `python3 results/verify.py`. It checks all five saved scores against the exact fractions in the text files and cross-checks the truncations in Python. It also checks both global bounds, verifies the tighter certificate in two bases, and checks the gap inequalities exactly. The CSV files are rounded down to 14 decimal places.

To regenerate the first three original strategies run `witness/reproduce.sh`. The two additional strategies use the same Python generator. Run the following commands from the root to compare against the saved extra inputs without overwriting them.

```sh
scratch=$(mktemp -d)
for d in 104 105; do
    python3 witness/gen_witness.py --layout two-sided --d "$d" --out "$scratch/d$d.json"
    cmp "$scratch/d$d.json" "results/d$d.json"
done
```
