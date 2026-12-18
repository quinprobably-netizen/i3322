"""Verify the finite scores, compression comparison and both global bounds."""
import csv
import json
import runpy
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
results = root / "results"
binary = root / "check/target/debug/i3322-check"
paths = {12: root/"witness/extra/witness_d12_small.json",
         104: results/"d104.json", 105: results/"d105.json",
         128: root/"witness/witness.json", 256: root/"witness/extra/witness_d256.json"}
scores = {}
for d, path in paths.items():
    output = subprocess.check_output([binary, path, '--above', '1/4'], text=True)
    if output != (results/f'd{d}.txt').read_text():
        sys.exit(f"score record differs at d={d}")
    scores[d] = Q(output.split()[-1])
    curve = subprocess.check_output([binary, path, '--curve'], text=True)
    saved = results/f'd{d}.csv'
    if saved.exists() and curve != saved.read_text():
        sys.exit(f"curve record differs at d={d}")
    subprocess.run([sys.executable, root/'check/crosscheck.py', path, '/dev/stdin'],
                   input=curve, text=True, check=True)

target = scores[256] - Q(1, 10**6)
if not scores[104] < target < scores[105] < scores[128] < scores[256]:
    sys.exit("finite comparison failed")
with (results/'d256.csv').open() as f:
    rows = list(csv.DictReader(f))
# The reported values are rounded down, so bound each earlier row from above.
if not all(Q(r['score_floor']) + Q(1,10**14) < target for r in rows[:140]):
    sys.exit("could not exclude an earlier crossing")
if Q(rows[140]['score_floor']) < target:
    sys.exit("d=141 failed")
print('Within 1e-6 of the d=256 witness: retuned d=105, first direct truncation d=141.')
print('Exact differences from d=256, displayed rounded:')
for d in (104,105,128):
    print(d, float(scores[256] - scores[d]))

# Recheck the global upper certificate before using its rational value.
certificate = runpy.run_path(str(root/'scalar/check.py'), run_name='__main__')
upper = Q(certificate['UPPER'], certificate['SCALE'])
if not scores[256] <= upper < min(scores[105]+Q(991,10**9), scores[256]+Q(5,10**10)):
    sys.exit("global gap test failed")
if not scores[256]-scores[104] > Q(1,10**6):
    sys.exit("104-dimensional example was expected to miss the target")
print('Scalar certificate passed.')

# The second bound comes from an exact sum of squares in the original
# measurement algebra. Require both word reductions to accept the same file.
bounds = root / 'bounds'
path = bounds / 'certs/level4_sym.json'
subprocess.run([sys.executable, bounds/'check.py', path, '--quiet'], check=True)
projectors = runpy.run_path(str(bounds/'projectors.py'))
beta = projectors['verify'](json.loads(path.read_text()))
if not scores[256] <= beta <= Q('0.2508753847'):
    sys.exit('inconsistent or insufficient sum-of-squares bound')
if beta-scores[256] >= Q('0.000000000198') or beta-scores[105] >= Q('0.000000991'):
    sys.exit('sum-of-squares gap test failed')
if not Q('0.2508753845') < scores[256] <= beta < Q('0.2508753855'):
    sys.exit('interval does not establish rounding to nine decimals')
print('Sum-of-squares certificate passed in both bases.')
print('Supremum rounded to nine places: 0.250875385')
print('Global gaps strictly below 9.91e-7 at d=105 and 1.98e-10 at d=256.')
