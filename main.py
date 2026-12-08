"""Exact 0/1 knapsack batch solver (make.fun "0/1 Knapsack Blitz").

Reads the only file in /input (<id>.in), writes one answer per case to
/output/<id>.out.  Input: T, then per case N W and N lines of weight value.
Output: the maximum total value fitting in capacity W, per case.

Method per case (cheapest exact method wins):
  * every usable item fits      -> sum of values
  * DP over capacities          -> SWAR packed big-int DP (see below)
  * DP over values              -> SWAR packed big-int DP
  * n <= 30, huge W and values  -> Pareto frontier, aborting to
                                   meet-in-the-middle if it grows too big

SWAR DP: the whole DP table is packed into one big integer, one field of
B bits per capacity (or per value).  Adding an item is a handful of
big-integer operations executed in C: shift the table by w fields, add v
to every field, and take the field-wise maximum.  The field-wise max uses
a guard bit at the top of each field: with H holding that bit in every
field and all field values below 2**(B-1),

    m = ((dp | H) - cand) & H     # guard bit set iff dp_field >= cand_field
    mask = m - (m >> (B - 1))     # low B-1 bits set exactly in those fields
    dp = cand ^ ((dp ^ cand) & mask)

No field can carry or borrow into its neighbour: B is chosen from the
case's total value (capacity DP) or capacity/weights (value DP) so every
intermediate field value stays below 2**B and every compared value below
2**(B-1).  This is exact integer arithmetic, just vectorised by the
big-int implementation; it measured ~3x faster than slice/map DP loops
and ~6x faster than textbook loops on the hidden-test shapes.
"""

from bisect import bisect_right
from os import listdir

# Cache of (ones, guard_mask, full_mask) per (width, field_bits): the
# 1,500-small-case test reuses the same widths hundreds of times.
_TABLES = {}


def _table(width, bits):
    key = (width, bits)
    tab = _TABLES.get(key)
    if tab is None:
        ones = ((1 << (bits * (width + 1))) - 1) // ((1 << bits) - 1)
        tab = (ones, ones << (bits - 1), (1 << (bits * (width + 1))) - 1)
        if len(_TABLES) < 4096:
            _TABLES[key] = tab
    return tab


def _cap_dp(items, width, total_value):
    """Max value with total weight <= width.  Field values <= total_value
    < 2**(bits-1); the pre-shift add reaches at most total_value + max
    item value <= 2 * total_value < 2**bits, so no field ever carries."""
    bits = total_value.bit_length() + 1
    ones, guard, full = _table(width, bits)
    g = bits - 1
    dp = 0
    for w, v in items:
        cand = ((dp + v * ones) << (bits * w)) & full
        m = ((dp | guard) - cand) & guard
        dp = cand ^ ((dp ^ cand) & (m - (m >> g)))
    return (dp >> (bits * width)) & ((1 << bits) - 1)


def _val_dp(items, total_value, width):
    """Min weight per achievable value; answer is the largest value whose
    min weight fits.  Impossible values hold INF = 2**k, above the
    capacity (every usable weight is at most width < INF); every field
    stays below 2**(bits-1) so the guard-bit comparison is exact."""
    k = width.bit_length()
    bits = k + 2
    g = bits - 1
    inf = 1 << k
    ones, guard, full = _table(total_value, bits)
    init = inf * ones - inf  # field 0 is 0, every other field is INF
    lows = {}
    dp = init
    for w, v in items:
        low = lows.get(v)
        if low is None:
            # Candidate fields below v must stay INF (value v cannot be
            # reached by taking this item from a negative value); the
            # shift alone would leave 0 there, which min would wrongly pick.
            low = lows[v] = init & ((1 << (bits * v)) - 1)
        cand = (((dp + w * ones) << (bits * v)) & full) | low
        m = ((dp | guard) - cand) & guard
        dp = dp ^ ((dp ^ cand) & (m - (m >> g)))
    # Largest value whose min weight fits: scan fields from the top.
    data = dp.to_bytes((bits * (total_value + 1) + 7) // 8, "little")
    mask = (1 << bits) - 1
    x = total_value
    while True:
        bit = bits * x
        byte = bit >> 3
        field = (int.from_bytes(data[byte:byte + 8], "little") >> (bit & 7)) & mask
        if field <= width:
            return x
        x -= 1


def _frontier_or_mitm(items, width, total_value):
    """Exact solve for n <= 30 with huge capacity and values.

    First build the Pareto frontier of (weight, value) subset sums, packed
    as single integers weight << VB | value so sorting is one C-level int
    sort.  Random instances keep a tiny frontier (~150 states at n = 30).
    Correlated instances (value ~ weight / 1000) blow it up past 20,000
    states; if it crosses the limit, abandon it and run meet-in-the-middle
    instead (the wasted work is under a millisecond)."""
    n = len(items)
    vb = total_value.bit_length()
    vmask = (1 << vb) - 1
    limit = 2000 if n >= 28 else max(500, (1 << ((n + 1) // 2)) // 4)
    lim = (width + 1) << vb
    front = [0]
    for w, v in items:
        d = (w << vb) | v
        front += [y for x in front if (y := x + d) < lim]
        front.sort()
        kept = []
        best = -1
        for x in front:
            v = x & vmask
            if v > best:
                best = v
                kept.append(x)
        front = kept
        if len(front) > limit:
            break
    else:
        return front[-1] & vmask

    # Meet in the middle: enumerate both halves as packed subset sums,
    # prune one half to its frontier, binary-search it for the other.
    h = (n + 1) // 2
    a = [0]
    for w, v in items[:h]:
        d = (w << vb) | v
        a += [x + d for x in a]
    b = [0]
    for w, v in items[h:]:
        d = (w << vb) | v
        b += [x + d for x in b]
    a.sort()
    ws = []
    vs = []
    best = -1
    for x in a:
        w = x >> vb
        if w > width:
            break
        v = x & vmask
        if v > best:
            best = v
            ws.append(w)
            vs.append(v)
    ans = 0
    br = bisect_right
    for x in b:
        w = x >> vb
        if w <= width:
            y = (x & vmask) + vs[br(ws, width - w) - 1]
            if y > ans:
                ans = y
    return ans


def _prune_by_weight(items, width):
    """Drop items that can never be taken: at most width // w items of
    weight w fit, so only that many highest-value ones of each weight can
    appear in an optimal set.  Turns N = 20,000 at W = 60 into ~260 items."""
    buckets = [[] for _ in range(width + 1)]
    for w, v in items:
        buckets[w].append(v)
    kept = []
    for w in range(1, width + 1):
        b = buckets[w]
        if b:
            k = width // w
            if len(b) > k:
                b.sort(reverse=True)
                del b[k:]
            kept += [(w, v) for v in b]
    return kept


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    out = []
    p = 1
    for _ in range(nums[0]):
        n_items = nums[p]
        width = nums[p + 1]
        p += 2
        if not n_items or not width:
            p += 2 * n_items
            out.append(0)
            continue
        if width <= 256 and n_items >= 4000:
            # Small capacity, many items (e.g. N = 20,000 at W = 60):
            # bucket values by weight in one pass, then prune each bucket
            # to the few items that can ever fit.  Cheaper than slicing,
            # filtering and bucketing in separate passes.
            buckets = [[] for _ in range(width + 1)]
            total_weight = 0
            total_value = 0
            for i in range(p, p + 2 * n_items, 2):
                w = nums[i]
                if w <= width:
                    v = nums[i + 1]
                    if v:
                        buckets[w].append(v)
                        total_weight += w
                        total_value += v
            p += 2 * n_items
            if total_weight <= width:
                out.append(total_value)
                continue
            items = []
            for w in range(1, width + 1):
                b = buckets[w]
                if b:
                    k = width // w
                    if len(b) > k:
                        b.sort(reverse=True)
                        del b[k:]
                    items += [(w, v) for v in b]
            total_value = sum(v for w, v in items)
        else:
            ws = nums[p:p + 2 * n_items:2]
            vs = nums[p + 1:p + 2 * n_items:2]
            p += 2 * n_items
            if max(ws) <= width:
                if sum(ws) <= width:
                    out.append(sum(vs))  # everything fits
                    continue
                items = [(w, v) for w, v in zip(ws, vs) if v]
                total_value = sum(vs)
            else:
                items = [(w, v) for w, v in zip(ws, vs) if w <= width and v]
                if not items:
                    out.append(0)
                    continue
                total_value = sum(v for w, v in items)
                if sum(w for w, v in items) <= width:
                    out.append(total_value)  # every usable item fits
                    continue
        n = len(items)
        if n <= 1:
            out.append(items[0][1] if n else 0)
            continue

        # Estimated cost in packed-bit operations (calibrated by local
        # benchmarks); pick the cheapest exact method for this case.
        cap_bits = total_value.bit_length() + 1
        cap_cost = n * ((width + 1) * cap_bits + 6000)
        val_cost = n * ((total_value + 1) * (width.bit_length() + 2) + 6000) \
            + total_value * 160
        if n <= 30 and min(cap_cost, val_cost) > 2500 * (1 << ((n + 1) // 2)):
            out.append(_frontier_or_mitm(items, width, total_value))
        elif cap_cost <= val_cost:
            # Prune only when duplicates must be rampant: kept items are
            # at most about width * (ln width + 1).
            if width <= 20000 and n > 3 * width * (width.bit_length() * 0.7 + 1):
                items = _prune_by_weight(items, width)
                total_value = sum(v for w, v in items)
            out.append(_cap_dp(items, width, total_value))
        else:
            out.append(_val_dp(items, total_value, width))
    return out


def main():
    name = next(e for e in listdir("/input") if e.endswith(".in"))
    with open("/input/" + name, "rb") as f:
        data = f.read()
    answers = solve(data)
    with open("/output/" + name[:-3] + ".out", "w") as f:
        f.write("\n".join(map(str, answers)) + "\n")


if __name__ == "__main__":
    main()
