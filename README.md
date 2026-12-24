[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/afox63375-maker/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/afox63375-maker/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

# Set Cover Blitz — exact minimum subsets

`main.py` (Python 3 standard library only) reads the single `/input/*.in`
file and writes `/output/<id>.out` with the exact minimum number of subsets
needed to cover each universe, or `-1` when some element is in no subset.

Subsets are integer bitmasks. Each instance is reduced first: empty,
duplicated and dominated subsets are dropped, elements are relabelled
rarest-first so the lowest set bit of the uncovered mask is always an
element contained in the fewest subsets, disconnected components are
solved separately, and subsets forced by a uniquely-covered element are
taken immediately. A greedy cover with redundant picks removed gives an
upper bound; the largest subset sizes give a counting lower bound. When
the bounds do not meet, an iterative-deepening decision search branches on
the rarest uncovered element, tries its subsets by decreasing new
coverage, and prunes with the counting bound, a packing bound (elements no
two of which share a subset each need their own subset), branch dominance,
and a memo of failed uncovered masks.
