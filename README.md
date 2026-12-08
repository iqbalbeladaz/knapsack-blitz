# 0/1 Knapsack Blitz — fastest exact solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/iqbalbeladaz/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/iqbalbeladaz/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack batch solver in pure Python 3.13 (standard library
only). It reads the batch from `/input/<id>.in` — `T` cases, each `N W`
followed by `N` lines of `weight value` — and writes the maximum total
value fitting in capacity `W` for each case to `/output/<id>.out`.
Every answer is the exact optimum; speed comes from picking the cheapest
exact method per case and from vectorising the DP with big integers.

## How it works

Per case, unusable items (`weight > W`, `value = 0`) are filtered out in
C-speed passes (`map(int, data.split())` parsing, strided slices,
`max`/`sum`). Then:

- **Everything fits** — the answer is the sum of values. This also covers
  `W = 10^18` and the 15,000-item cases after one linear scan.
- **DP over capacities / DP over values, SWAR-packed.** The whole DP
  table is packed into one big integer, one field of `B` bits per
  capacity (or per value). Taking an item is a handful of big-integer
  operations executed in C: shift the table by `w` fields, add `v` to
  every field, take the field-wise maximum (or minimum). The field-wise
  max uses a guard bit at the top of each field — with `H` holding that
  bit in every field and all field values below `2^(B-1)`,
  `m = ((dp | H) - cand) & H` marks exactly the fields where
  `dp >= cand`, and `mask = m - (m >> (B-1))` expands that to a select
  mask. `B` is sized from the case's total value (capacity DP) or
  capacity (value DP) so no field can ever carry or borrow into its
  neighbour — the arithmetic is exact, just vectorised. Measured against
  the hidden-test shapes this is ~3× faster than slice/`map` DP updates
  and ~6× faster than textbook loops. Packed tables are cached per
  (width, field bits), which the 1,500-small-case test reuses heavily.
- **Dominance pruning for tiny capacities.** At most `W // w` items of
  weight `w` can fit, so only that many highest-value ones per weight
  are kept. `N = 20,000, W = 60` collapses to ~260 items before the DP;
  small-width/large-`N` cases bucket values by weight in a single pass.
- **Pareto frontier with meet-in-the-middle fallback** for `n ≤ 30` with
  huge capacity and values. Subset sums are packed as single integers
  (`weight << VB | value`) so each frontier step is one C-level int sort
  plus a dominance scan. Random instances keep a frontier of ~150 states
  at `n = 30` (sub-millisecond); correlated instances
  (`value ≈ weight / 1000`) blow past 20,000 states, so if the frontier
  crosses 2,000 states it is abandoned for meet-in-the-middle
  (enumerate both halves packed, prune one to its frontier,
  binary-search it for the other). The wasted work is under a
  millisecond.

Method choice is by a calibrated cost model (packed-bit operations), so
each case runs the cheapest exact method for its shape: capacity DP when
`W` is small, value DP when total value is small, frontier/MITM when
both are huge but `n ≤ 30`, and the plain sum when everything fits.

## Verification

Checked against independent textbook references (brute force, capacity
DP loops, value DP loops, meet-in-the-middle) on: all 4 public examples,
17 hand-made edge cases (`N = 0`, `W = 0`, all too heavy, exact fit,
zero values, equal items, greedy-fails, `W = 10^18` all-fit, field-width
boundaries at powers of two), 1,200 fuzz cases against brute force, and
seeded replicas of every hidden-test shape (1,500 small cases; 3×15,000
all-fit; `N = 20,000, W = 4,000` with 250 usable; 40 mixed; MITM
`N = 26/28/30` including the correlated case; `N = 150, W = 8,000`,
`value ≈ weight + 800`; `N = 20,000, W = 60`; 20 cases `N = 80–120,
W = 500–800`; 2× `N = 500` with values 1–4). All exact.

## License

MIT — see [LICENSE](LICENSE).
