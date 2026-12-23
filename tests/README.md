# Regression verification

After installing the package in editable mode, execute:

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

The tests exercise the packaged solver, not just imports. V45/V46 inherited
numerical tests are adapted to absolute package imports and do not write
verification reports into the historical directories. A separate parity test
runs the original V47–V51 physiology and V47 voice implementations in a child
process using the same baseline data as the packaged implementations and
compares their complete returned results.

The V54 test executes the root compatibility runner from a foreign working
directory, loads the NPZ with pickles disabled and checks the known numerical
checkpoint. Remaining root overlap is expected at this stage, and explicitly
tested as a retained diagnostic instead of being silently dropped.

Use the original `python run50.py all` for the whole-body historical atlas,
renderer and route audits. Node/JavaScript viewer tests are optional with
`--node`. These legacy stages still write their original files in the selected
V50 directory; the package tests do not alter them.

For wheel installs without the checkout, pass the V50 asset directory explicitly
for model calls that read historical inputs. Checkout-based tests intentionally
require the original V50 source and data for comparison.
