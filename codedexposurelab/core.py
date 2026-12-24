"""Coded exposures and Fisher information: exact small-model laboratory.

Model (self-defined for this lab; only the abstract of arXiv:2612.39460
was read, none of the authors' systems or numbers are reproduced):

* There are N cells (pixel-time slots).  Cell i emits photons as a Poisson
  process with rate r_i(theta); write s_i = r_i'(theta) / r_i(theta) for
  its *response ratio* to the physical parameter theta.
* A read-out is a binary mask: it sums the photon counts of the cells it
  selects, each photon counted at most once and with equal weight.  The
  summed count is Poisson with rate sum(r_i), so one read-out over a set S
  carries Fisher information  (sum_{i in S} r_i s_i)^2 / sum_{i in S} r_i.
* K read-outs form a partition of a subset of the cells (cells may be
  discarded).  Reading every cell separately gives the full information
  sum_i r_i s_i^2.
* Optionally each read-out adds Gaussian read noise of variance sigma2,
  changing a group's information to (sum r_i s_i)^2 / (sum r_i + sigma2).
* A *fractional* code splits a cell's photons among read-outs with weights
  w_{i,k} >= 0, sum_k w_{i,k} <= 1; a binary code restricts w to {0, 1}.

All arithmetic is exact (fractions.Fraction).  Standard library only.
"""

from fractions import Fraction
from itertools import permutations, product

F = Fraction
NEG = F(-10 ** 18)

# A cell is a tuple (r, s) of Fractions: rate and response ratio.


def group_fisher(cells, idx, sigma2=F(0)):
    """Fisher information of one read-out summing the cells in idx."""
    rate = sum(cells[i][0] for i in idx)
    if rate == 0:
        return F(0)
    resp = sum(cells[i][0] * cells[i][1] for i in idx)
    return resp * resp / (rate + sigma2)


def full_fisher(cells):
    """Information when every cell is read separately."""
    return sum(r * s * s for r, s in cells)


def partition_fisher(cells, groups, sigma2=F(0)):
    return sum(group_fisher(cells, g, sigma2) for g in groups)


def subset_fishers(cells, sigma2=F(0)):
    """Fisher of every subset, computed incrementally by lowest set bit."""
    n = len(cells)
    rate = [F(0)] * (1 << n)
    resp = [F(0)] * (1 << n)
    out = [F(0)] * (1 << n)
    for mask in range(1, 1 << n):
        low = mask & -mask
        i = low.bit_length() - 1
        prev = mask ^ low
        rate[mask] = rate[prev] + cells[i][0]
        resp[mask] = resp[prev] + cells[i][0] * cells[i][1]
        if rate[mask] > 0:
            out[mask] = resp[mask] * resp[mask] / (rate[mask] + sigma2)
    return out


def optimal_partition(cells, k, sigma2=F(0), allow_discard=True, exactly=False):
    """Exact optimum over all partitions into <= k (or exactly k) read-outs.

    Subset DP; intended for n <= 12.
    """
    n = len(cells)
    if n > 12:
        raise ValueError("subset DP is limited to n <= 12; use interval_optimal")
    sf = subset_fishers(cells, sigma2)
    dp = [F(0)] + [NEG] * ((1 << n) - 1)
    layers = [dp]
    for _ in range(k):
        ndp = [NEG] * (1 << n)
        for mask in range(1, 1 << n):
            low = mask & -mask
            sub = mask
            best = NEG
            while sub:
                if sub & low and dp[mask ^ sub] > NEG / 2:
                    val = dp[mask ^ sub] + sf[sub]
                    if val > best:
                        best = val
                sub = (sub - 1) & mask
            ndp[mask] = best
        layers.append(ndp)
        dp = ndp
    full_mask = (1 << n) - 1
    if exactly:
        return max(dp) if allow_discard else dp[full_mask]
    if allow_discard:
        return max(max(layer) for layer in layers)
    return max(layer[full_mask] for layer in layers)


def interval_optimal(cells, k, sigma2=F(0), allow_discard=True):
    """Optimum over partitions whose groups are intervals in response order.

    Cells are sorted by s; each group is a contiguous block (discarded
    cells are simply skipped when allow_discard).  The census in the
    benchmark checks this equals the unrestricted subset-DP optimum on
    hundreds of profiles, which is the 1-D quantization structure of the
    objective: group Fisher = sum r s^2 - within-group weighted variance.
    """
    sc = sorted(cells, key=lambda c: c[1])
    n = len(sc)
    # prefix sums for O(1) interval Fisher
    pr = [F(0)]
    pa = [F(0)]
    for r, s in sc:
        pr.append(pr[-1] + r)
        pa.append(pa[-1] + r * s)

    def interval_fisher(j, i):  # cells [j, i)
        rate = pr[i] - pr[j]
        if rate == 0:
            return F(0)
        resp = pa[i] - pa[j]
        return resp * resp / (rate + sigma2)

    dp = [[F(0)] * (k + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for kk in range(k + 1):
            best = dp[i - 1][kk] if allow_discard else NEG
            if kk >= 1:
                for j in range(i):
                    if dp[j][kk - 1] > NEG / 2:
                        val = dp[j][kk - 1] + interval_fisher(j, i)
                        if val > best:
                            best = val
            dp[i][kk] = best
    return dp[n][k]


def best_single_mask_threshold(cells):
    """Best one-read-out Fisher over threshold masks {s >= t} and {s <= t}."""
    best = F(0)
    for t in sorted({s for _, s in cells}):
        best = max(best, group_fisher(cells, [i for i in range(len(cells)) if cells[i][1] >= t]))
        best = max(best, group_fisher(cells, [i for i in range(len(cells)) if cells[i][1] <= t]))
    return best


def fractional_optimal(cells, steps):
    """Exact optimum for K=2 fractional codes on a weight grid.

    Each cell splits its photons between the two read-outs (or discards
    them) with weights in {0, 1/steps, ..., 1} summing to <= 1.
    """
    opts = [(F(a, steps), F(b, steps))
            for a in range(steps + 1) for b in range(steps + 1 - a)]
    best = F(0)
    for assign in product(opts, repeat=len(cells)):
        total = F(0)
        for kk in range(2):
            rate = sum(cells[i][0] * assign[i][kk] for i in range(len(cells)))
            if rate == 0:
                continue
            resp = sum(cells[i][0] * cells[i][1] * assign[i][kk]
                       for i in range(len(cells)))
            total += resp * resp / rate
        if total > best:
            best = total
    return best


def image_optimal_census(s_values, k):
    """Census over all assignments of responses to variance-ranked cells.

    Cells are ranked by scene variance (highest first); an image-optimal
    sensor keeps the top-k variance cells, each read separately.  Over
    all permutations of the response values, return (count below k/N,
    total, mean retained fraction, min, max).
    """
    n = len(s_values)
    total_sq = sum(s * s for s in s_values)
    below = 0
    total = 0
    acc = F(0)
    mn = None
    mx = None
    for perm in permutations(s_values):
        retained = sum(s * s for s in perm[:k]) / total_sq
        total += 1
        acc += retained
        if retained < F(k, n):
            below += 1
        mn = retained if mn is None or retained < mn else mn
        mx = retained if mx is None or retained > mx else mx
    return below, total, acc / total, mn, mx


def greedy_split(cells, k):
    """Greedy top-down splitting: repeatedly split the group whose best
    bipartition gains the most Fisher information (no discarding)."""
    groups = [list(range(len(cells)))]
    while len(groups) < k:
        best = None
        for gi, g in enumerate(groups):
            if len(g) < 2:
                continue
            base = group_fisher(cells, g)
            for sub in range(1, (1 << len(g)) - 1):
                if not sub & 1:
                    continue
                a = [g[i] for i in range(len(g)) if sub >> i & 1]
                b = [g[i] for i in range(len(g)) if not (sub >> i & 1)]
                gain = group_fisher(cells, a) + group_fisher(cells, b) - base
                if best is None or gain > best[0]:
                    best = (gain, gi, a, b)
        if best is None:
            break
        _, gi, a, b = best
        groups = groups[:gi] + [a, b] + groups[gi + 1:]
    return partition_fisher(cells, groups)


def random_mask_stats(cells):
    """Mean Fisher over all nonempty single masks, and how many reach at
    least half of the optimal single mask."""
    sf = subset_fishers(cells)
    vals = sf[1:]
    best = max(vals)
    return sum(vals) / len(vals), sum(1 for v in vals if v >= best / 2), len(vals)


def dipole_cells(pattern, decay):
    """Cells for a zero-sum spatial pattern times a temporal decay.

    pattern: per-pixel responses a_p with sum zero; decay: per-time
    factors b_t.  Cell (t, p) has rate 1 and response a_p * b_t, ordered
    time-major so each block of len(pattern) cells is one video frame.
    """
    return [(F(1), a * b) for b in decay for a in pattern]


def frame_fisher(cells, width):
    """Fisher of video frames: one read-out per frame summing all pixels."""
    return sum(group_fisher(cells, range(t, t + width))
               for t in range(0, len(cells), width))


# --- two-parameter extension -------------------------------------------------
# A cell is (r, s1, s2).  A group's Fisher matrix is v v^T / sum(r) with
# v = (sum r s1, sum r s2); the design criterion is its determinant
# (D-optimality) summed over groups.


def _det_from_assign(cells2, assign):
    a = b = c = F(0)
    for kk in range(2):
        rate = sum(cells2[i][0] * assign[i][kk] for i in range(len(cells2)))
        if rate == 0:
            continue
        v1 = sum(cells2[i][0] * cells2[i][1] * assign[i][kk] for i in range(len(cells2)))
        v2 = sum(cells2[i][0] * cells2[i][2] * assign[i][kk] for i in range(len(cells2)))
        a += v1 * v1 / rate
        b += v1 * v2 / rate
        c += v2 * v2 / rate
    return a * c - b * b


def two_param_binary_optimal(cells2):
    best = F(0)
    for assign in product(range(3), repeat=len(cells2)):
        weights = [(F(1), F(0)) if x == 1 else (F(0), F(1)) if x == 2 else (F(0), F(0))
                   for x in assign]
        best = max(best, _det_from_assign(cells2, weights))
    return best


def two_param_fractional_optimal(cells2, steps=2):
    opts = [(F(x, steps), F(y, steps))
            for x in range(steps + 1) for y in range(steps + 1 - x)]
    return max(_det_from_assign(cells2, assign)
               for assign in product(opts, repeat=len(cells2)))
