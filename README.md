# Exact Set Cover Benchmark (Python)

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/lixiong8703/setcover-a-dec25/rank.svg)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/lixiong8703/setcover-a-dec25/reward.svg)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun exact set cover benchmark: given a batch of set
cover instances (universe up to 40 elements, up to 64 subsets each),
output the exact minimum number of subsets covering the universe, or
-1 when impossible. Least CPU time wins.

## Algorithm

`main.py` (Python 3.13, standard library only) reads the single input
file in `/input` and writes answers to `/output`. Per instance:

- Subsets are Python integer bitmasks; empty and duplicate subsets are
  dropped, an uncovered element answers -1, and only maximal subsets
  are kept (a subset contained in another is never needed).
- A greedy cover gives an upper bound. Lower bounds come from set
  sizes, a packing of elements no two of which share a subset, and a
  fractional packing (dual LP) bound computed by water-filling.
- Exactness is proved by iterative-deepening DFS from the lower
  bound: branch on an uncovered element (fewest covering subsets, or
  fewest viable candidates when capacity is tight), prune with a
  dynamic gain bound (the largest gains against the uncovered set
  must reach the remaining need, which also forces a minimum gain
  for the next subset), packing bounds, candidate domination, and a
  memo of proved-infeasible uncovered masks.

## Local verification

All four public examples pass byte-for-byte, output is deterministic
across runs, and the solver matches brute-force enumeration on 2,205
random small instances (including empty, duplicate and full subsets
and impossible instances). Example batches run in well under the
1.7 s per-test cap on a shared local machine (best observed:
practice batch about 0.69 s including interpreter start under load;
the grading machine is expected to be faster).
