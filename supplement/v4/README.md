# Version 4 verification notes
The active journal verifier is the repository root `verify.py`, selected by `certxiv.json`. From the repository root:
```sh
python -B verify.py
python -O -B verify.py
```
These are the same exhaustive finite-partition computation and expected 44-entry table as v3. v4 adds explicit integer mask bounds, pairwise disjointness, exact union with the intended 16-point universe, and exact cell counts to the two supplied explicit chains and all three parity-derived chains. One valid fixture and six invalid fixtures test the boundaries; the included optimized-mode negative control demonstrates an invalid partition accepted by the former bit-count/disjointness predicate and rejected by the new predicate. Both full runs retain all exact results.

The 18 assertions replaced in v3 were in the *root verifier only*. The archived C++ and Python auxiliary implementations in `supplement/` and `supplement/independent/`, and the v2/v3 output files, are historical corroboration. They are deliberately preserved byte-for-byte; the archived auxiliary Python script still uses assertions and is not the journal's active verifier. The separate parity span checker in v3 uses explicit checks.

- `historical-replay-records.json`: six publicly returned job records corresponding to v1, v2 and v3, with the commit and finish time. They are not certification of v4.
- `source-verification.txt`: direct primary-source location and SHA-256 for the version of Nilsson's public paper actually re-fetched; no source PDF or third-party code redistributed.
- `verify-normal.out`, `verify-optimized.out`: local full runs of the current root verifier.
- `boundary-negative-control.out`: deliberately malformed high-bit witness check, with expectation met.

TCB-2 is executable replay evidence, not proof of mathematical correctness or human peer review. All contributions and limitations are as described in the manuscript.
