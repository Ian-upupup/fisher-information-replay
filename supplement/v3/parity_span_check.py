"""Independent exact F2 span check for all nine deadline results."""
import json
from pathlib import Path
weights = {1:3, 7:2, 9:2, 10:1, 11:2, 14:2}
rows = []
for masks, expected in [((1,10,9),(3,6,8)),((1,7,9),(3,5,9)),((7,9,1),(2,6,9))]:
    span = {0}
    traces = []
    for t, r in enumerate(masks, 1):
        span |= {r ^ p for p in span}
        if len(span) != 2**t:
            raise RuntimeError("Dependent parity masks")
        hit = sorted(set(weights) & span)
        trace = sum(weights[q] for q in hit)
        traces.append(trace)
        rows.append(dict(masks=list(masks), deadline=t, span=sorted(span), weighted_masks=hit, trace=trace))
    if tuple(traces) != expected:
        raise RuntimeError("Weighted trace mismatch")
if rows != json.loads(Path(__file__).with_name('parity-span-check.json').read_text()):
    raise RuntimeError("Stored span check mismatch")
print("PASS: all nine parity-prefix traces and full span records")
