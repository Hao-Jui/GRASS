#!/bin/bash
set -euo pipefail
PYTHONPATH=build/il-pert-ladder python3 - /tmp <<'PY'
import math
from reduce import channel_metrics, root_match

def make_samples(deltas):
    values = [0j]
    for d in reversed(deltas):
        values.append(values[-1]+d)
    return list(reversed(values))

pure = [complex(2+0.001*(2.0**(-2*k))) for k in range(5)]
_, _, ratios, _, ref_orders, rich, wrong, verdict = channel_metrics(pure, "Re")
assert max(abs(x-4) for x in ratios) < 2e-10 and verdict == 'clean'
assert abs(ref_orders[-1]-math.log2(5)) < 2e-10
assert all(abs(a) < abs(b) for a,b in zip(rich,wrong))
assert channel_metrics(make_samples([56,14,5,1]),'Re')[-1]=='clean'
assert channel_metrics(make_samples([208,104,20,5]),'Re')[-1]=='clean'
assert channel_metrics(make_samples([56,13,5,1]),'Re')[-1]=='irregular'
assert channel_metrics(make_samples([-56,14,5,1]),'Re')[-1]=='irregular'
assert channel_metrics([1+0j,3+0j,4+0j,5+0j,5+0j],'Im')[-1]=='irregular'
assert channel_metrics([1+0j,None,4+0j,5+0j,6+0j],'Re')[-1]=='insufficient'
a=(2,1,2+0j,(0,0)); b=(2,2,3+0j,(0,0))
assert root_match(a,(2+0j,(0,0),0,0),(a,b))=='matched'
assert root_match(a,(2+0j,(0,1),0,0),(a,b))=='node change'
assert root_match(a,(complex(math.nan), (0,0), 0, 0),(a,b))=='polish failed'
assert root_match(a,(2+0j,(0,0),5,0),(a,b))=='polish failed'
assert root_match(a,(3+0j,(0,0),0,0),(a,b))=='wrong root or >1% gap'
print('14 assertions passed: exact h^2, finite-reference bias, wrong factor, tolerance edges, sign change, zero/absent data, class change, nonfinite root, status failure, and wrong-root identity.')
PY
