"""bell_check.py must open the file it is given, wherever the options sit."""
import contextlib
import io
from pathlib import Path

import bell_check

path = str(Path(__file__).resolve().parent / "extra/witness_d12_small.json")
for argv in ([path, "--steps", "1"], ["--steps", "1", path], ["--seed", "3", "--steps", "1", path]):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        bell_check.main(argv)
    if path not in out.getvalue():
        raise SystemExit(f"wrong witness checked for {argv}:\n{out.getvalue()}")
print("bell_check argument test passed")
