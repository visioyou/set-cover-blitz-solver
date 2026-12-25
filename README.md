[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/visioyou/set-cover-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/visioyou/set-cover-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

# Set Cover Blitz: Minimum Subsets in Least CPU

Exact minimum set cover solver in pure Python 3 (standard library only).
For each instance it outputs the exact minimum number of subsets whose
union is the whole universe, or `-1` if some element belongs to no
subset.

## Algorithm

Subsets are represented as bitmasks over the universe. Empty, duplicate
and dominated subsets are dropped, and elements are relabelled by
increasing frequency so the rarest uncovered element is always the
lowest set bit of the uncovered mask.

An upper bound comes from a greedy cover with redundant subsets
stripped, improved by a short min-conflicts local search that tries to
cover the universe with one subset fewer. Exactness comes from a
decision search: for `k` = lower bound, lower bound + 1, ... it either
finds a cover with `k` subsets or proves none exists, stopping at the
upper bound. The search branches on the rarest uncovered element (some
subset covering it must be chosen), tries subsets in order of newly
covered elements, skips options whose newly covered part is contained
in an earlier option's, and prunes with two lower bounds:

- a size bound: the `k` largest subsets together hold too few elements;
- a packing bound: uncovered elements pairwise sharing no subset each
  need a distinct subset.

Failed uncovered masks are memoised with the largest limit for which
they are known to be uncoverable, shared across increasing `k`.

## Run

Grader mode: place a single input file in `/input`; the answer is
written to `/output/<same-id>.out` (the output directory is created if
needed).

```sh
python3 -P -s main.py
```

Local testing: set `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` to use
other directories, or provide no input file and use stdin/stdout:

```sh
python3 main.py < instance.in
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
```

Input format: first line `T` (number of instances); per instance a line
`U M`, then `M` lines `k e1 ... ek` describing the subsets. Output is
`T` lines, one exact minimum (or `-1`) per instance.
