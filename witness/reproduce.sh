#!/bin/sh
# Verify the shipped witnesses exactly, regenerate them from scratch, verify the
# regenerated copies and compare.  Standard-library Python 3 only; takes a few seconds.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d "$here/regen.XXXXXXXX")

echo "== 1. exact verification of the shipped files"
python3 "$here/verify_witness.py" "$here/witness.json"
python3 "$here/verify_witness.py" "$here/extra/witness_d12_small.json" --kron
python3 "$here/verify_witness.py" "$here/extra/witness_d256.json"

echo
echo "== 2. regenerate into $tmp"
python3 "$here/gen_witness.py" --out "$tmp/witness.json"
python3 "$here/gen_witness.py" --d 12 --layout one-sided --max-den 20 --state-scale 50 \
    --out "$tmp/witness_d12_small.json"
python3 "$here/gen_witness.py" --d 256 --max-den 20000 --state-scale 1000000000000 \
    --out "$tmp/witness_d256.json"

echo
echo "== 3. exact verification of the regenerated files"
python3 "$here/verify_witness.py" "$tmp/witness.json"
python3 "$here/verify_witness.py" "$tmp/witness_d12_small.json" --kron
python3 "$here/verify_witness.py" "$tmp/witness_d256.json"

echo
echo "== 4. byte comparison with the shipped files"
status=0
for pair in "witness.json:witness.json" \
            "extra/witness_d12_small.json:witness_d12_small.json" \
            "extra/witness_d256.json:witness_d256.json"; do
    shipped=${pair%%:*}
    fresh=${pair##*:}
    if cmp -s "$here/$shipped" "$tmp/$fresh"; then
        echo "identical : $shipped"
    else
        # The optimiser uses libm (sin, cos, atan2, tan); another platform may round an
        # angle to a neighbouring rational.  Such a file is still a valid witness (step 3).
        echo "DIFFERENT : $shipped  (regenerated copy kept in $tmp)"
        status=3
    fi
done
if [ "$status" -eq 0 ]; then
    rm -f "$tmp/witness.json" "$tmp/witness_d12_small.json" "$tmp/witness_d256.json"
    rmdir "$tmp"
fi
exit $status
