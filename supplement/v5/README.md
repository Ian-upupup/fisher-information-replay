# Version 5 verification guide

The root `verify.py` is the active certXiv verifier. From the repository root:

```sh
python -B verify.py
python -O -B verify.py
```

- `source-correspondence.md`: versioned original PDF URL and digest, exact locations and numerical rows for all six weights and three parity sequences. This is source attribution evidence, not a dependency of the executable proof.
- `verify-normal.out` and `verify-optimized.out`: full local verification logs (concurrently executed on the same host; times are illustrative, not directly comparable with earlier single-run logs). Both reproduce all 44 optima, the full-scale 3/6/9 and cumulative 17, seven invalid capacity cases plus two supported cases, two four-state models (seven first splits each, independent child-value enumeration), and the v4 partition boundary controls and rational witnesses.
- `historical-replay-records.json`: eight previously verified public TCB-2 jobs from v1–v4, including v4 sandbox and GitHub Actions replays. They are not certification of v5.

The first-stage solver enumerates one or two first cells; the supported maximum-capacity tuple explicitly requires first maximum two and nondecreasing later maxima no larger than the universe. The new checks reject malformed and unsupported inputs before enumeration. Actual first-stage children are disjoint; independently chosen XOR-translated representatives need not be so. Optimal subchains can be translated back separately to the actual children. The added small-instance control enumerates nested partitions directly in each child before and after translation, including overlapping canonical representatives. No objective computation or recurrence was changed. Historical auxiliary scripts and prior revision files remain preserved. TCB-2 verifies executable replay, not mathematical validity or human peer review.
