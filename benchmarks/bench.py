"""Benchmark tables for codedexposure-lab (exact Fraction arithmetic).

Run: python3 -m benchmarks.bench
"""

import random
from fractions import Fraction as F

from codedexposurelab.core import (
    best_single_mask_threshold,
    dipole_cells,
    frame_fisher,
    fractional_optimal,
    full_fisher,
    greedy_split,
    image_optimal_census,
    interval_optimal,
    optimal_partition,
    random_mask_stats,
    subset_fishers,
    two_param_binary_optimal,
    two_param_fractional_optimal,
)


def pct(x):
    return f"{100 * float(x):.2f}%"


def table1_image_optimal():
    print("== 1. Image-optimal read-outs vs the K/N line (permutation census) ==")
    s_values = [F(i, 2) for i in range(8)]  # responses 0, 1/2, ..., 7/2
    for k in (1, 2, 4):
        below, total, mean, mn, mx = image_optimal_census(s_values, k)
        print(f"K={k}: below K/N={k}/8 in {below}/{total} assignments "
              f"({below / total:.1%}), mean retained {pct(mean)} (= K/N), "
              f"min {pct(mn)}, max {pct(mx)}")
    # deterministic extremes: response anti-aligned / aligned with variance
    anti = [(F(1), F(i, 2)) for i in range(8)]       # top-variance cell has s=0
    aligned = [(F(1), F(7 - i, 2)) for i in range(8)]
    for name, cells in (("anti-aligned", anti), ("aligned", aligned)):
        img = sum(cells[i][1] ** 2 for i in range(2)) / full_fisher(cells)
        coded = optimal_partition(cells, 2) / full_fisher(cells)
        print(f"{name}: image-optimal K=2 retains {pct(img)}, "
              f"optimal coded K=2 retains {pct(coded)}")
    print()


def table2_dipole():
    print("== 2. Zero-sum dipole trace: video frames vs coded masks ==")
    pattern = [F(2), F(1), F(-1), F(-2)]
    decay = [F(4), F(3), F(2), F(1), F(1, 2), F(1, 4)]
    cells = dipole_cells(pattern, decay)  # 24 cells, 6 frames of 4 pixels
    full = full_fisher(cells)
    print(f"full information {float(full):.3f}; 6 video frames retain "
          f"{pct(frame_fisher(cells, 4) / full)}")
    for k in (1, 2, 3, 6, 12):
        print(f"optimal coded K={k}: retains {pct(interval_optimal(cells, k) / full)}")
    variance = [F(1), F(4), F(4), F(1)]  # scene variance per pixel
    cell_var = [variance[p] for _ in decay for p in range(4)]
    top6 = sorted(range(24), key=lambda i: -cell_var[i])[:6]
    img = sum(cells[i][1] ** 2 for i in top6) / full
    print(f"image-optimal top-6 variance cells retain {pct(img)} (K/N = 25%)")
    print()


def table3_structure():
    print("== 3. Structure of optimal codes (seeded census) ==")
    rng = random.Random(7)
    viol = tot = 0
    for _ in range(100):
        n = rng.choice([6, 7, 8])
        cells = [(F(rng.randint(1, 5)), F(rng.randint(-4, 4), 2)) for _ in range(n)]
        for k in (2, 3):
            tot += 1
            if optimal_partition(cells, k, allow_discard=False) != \
                    interval_optimal(cells, k, allow_discard=False):
                viol += 1
    print(f"interval (response-contiguous) optimum != unrestricted optimum: "
          f"{viol}/{tot}")
    viol = 0
    for _ in range(300):
        cells = [(F(rng.randint(1, 5)), F(rng.randint(-6, 6), 2)) for _ in range(9)]
        if optimal_partition(cells, 1) != best_single_mask_threshold(cells):
            viol += 1
    print(f"K=1 optimum not a response threshold mask: {viol}/300")
    nonconcave = 0
    for _ in range(100):
        cells = [(F(rng.randint(1, 5)), F(rng.randint(-4, 4), 2)) for _ in range(9)]
        vals = [interval_optimal(cells, k) for k in range(7)]
        gains = [vals[i + 1] - vals[i] for i in range(6)]
        if any(gains[i + 1] > gains[i] for i in range(5)):
            nonconcave += 1
    print(f"marginal gain of read-outs not diminishing: {nonconcave}/100 profiles")
    print()


def table4_fractional():
    print("== 4. Splitting pixels among codes (fractional vs binary) ==")
    rng = random.Random(42)
    beats = equal = 0
    trials = 40
    for _ in range(trials):
        cells = [(F(rng.randint(1, 4)), F(rng.randint(-3, 3), 2)) for _ in range(5)]
        binary = optimal_partition(cells, 2)
        frac = fractional_optimal(cells, steps=2)
        beats += frac > binary
        equal += frac == binary
    print(f"half-splitting beats best binary K=2: {beats}/{trials} "
          f"(exactly equal in {equal})")
    beats = equal = 0
    trials = 20
    for _ in range(trials):
        cells = [(F(rng.randint(1, 4)), F(rng.randint(-3, 3), 2)) for _ in range(4)]
        binary = optimal_partition(cells, 2)
        frac = fractional_optimal(cells, steps=3)
        beats += frac > binary
        equal += frac == binary
    print(f"third-splitting beats best binary K=2: {beats}/{trials} "
          f"(exactly equal in {equal})")
    print()


def table5_discard():
    print("== 5. Discarding cells is part of the code ==")
    cells = [(F(1), F(2)), (F(1), F(1)), (F(1), F(-1)), (F(1), F(-2)), (F(3), F(0))]
    print(f"mixed-sign example, full={float(full_fisher(cells)):.1f}: "
          f"K=1 discard {float(optimal_partition(cells, 1)):.2f} vs "
          f"no-discard {float(optimal_partition(cells, 1, allow_discard=False)):.2f}; "
          f"K=2 discard {float(optimal_partition(cells, 2)):.2f} vs "
          f"no-discard {float(optimal_partition(cells, 2, allow_discard=False)):.2f}")
    rng = random.Random(7)
    # replay the table-3 stream position is irrelevant; fresh seeded census
    help1 = help2 = 0
    trials = 120
    max_rel = F(0)
    for _ in range(trials):
        cells = [(F(rng.randint(1, 3)), F(rng.randint(-4, 4), 2)) for _ in range(8)]
        d1 = optimal_partition(cells, 1) - optimal_partition(cells, 1, allow_discard=False)
        d2 = optimal_partition(cells, 2) - optimal_partition(cells, 2, allow_discard=False)
        help1 += d1 > 0
        help2 += d2 > 0
        if full_fisher(cells):
            max_rel = max(max_rel, d1 / full_fisher(cells))
    print(f"discarding strictly helps: K=1 in {help1}/{trials}, K=2 in {help2}/{trials}; "
          f"largest K=1 gain {pct(max_rel)} of full information")
    print()


def table6_read_noise():
    print("== 6. Read noise makes the optimal number of read-outs finite ==")
    cells = [(F(1), F(i, 2)) for i in range(8)]
    for sigma2 in (F(0), F(1, 4), F(1), F(4), F(16), F(64)):
        vals = [optimal_partition(cells, k, sigma2=sigma2,
                                   allow_discard=False, exactly=True)
                for k in range(1, 9)]
        best_k = vals.index(max(vals)) + 1
        print(f"sigma2={float(sigma2):>5}: best K={best_k}, "
              f"Fisher by K: {[round(float(v), 2) for v in vals]}")
    for scale in (1, 4, 16, 64):
        scaled = [(F(scale), F(i, 2)) for i in range(8)]
        vals = [optimal_partition(scaled, k, sigma2=F(4),
                                   allow_discard=False, exactly=True)
                for k in range(1, 9)]
        best_k = vals.index(max(vals)) + 1
        print(f"photon scale x{scale} at sigma2=4: best K={best_k}, "
              f"retains {pct(max(vals) / full_fisher(scaled))} of noiseless full")
    print()


def table7_wrong_theta():
    print("== 7. Codes designed at the wrong parameter value ==")
    nominal = [(F(1), F(i, 2)) for i in range(8)]
    # optimal K=2 assignment at nominal (brute force over 3^8)
    from itertools import product
    from codedexposurelab.core import group_fisher

    def best_assign(cells):
        best, ba = F(-1), None
        for assign in product(range(3), repeat=len(cells)):
            val = sum(group_fisher(cells, [i for i in range(len(cells)) if assign[i] == kk])
                      for kk in (1, 2))
            if val > best:
                best, ba = val, assign
        return ba

    assign = best_assign(nominal)
    for delta in (F(0), F(1, 2), F(1), F(2)):
        true = [(F(1), F(i, 2) - delta) for i in range(8)]
        designed = sum(group_fisher(true, [i for i in range(8) if assign[i] == kk])
                       for kk in (1, 2))
        oracle = optimal_partition(true, 2)
        print(f"shift {float(delta):.1f}: nominal design retains "
              f"{pct(designed / full_fisher(true))}, oracle {pct(oracle / full_fisher(true))}")
    print()


def table8_greedy_random():
    print("== 8. Greedy splitting and random masks vs optimal ==")
    rng = random.Random(11)
    gap = 0
    max_rel = F(0)
    trials = 80
    for _ in range(trials):
        cells = [(F(rng.randint(1, 4)), F(rng.randint(-4, 4), 2)) for _ in range(8)]
        opt = interval_optimal(cells, 3, allow_discard=False)
        greedy = greedy_split(cells, 3)
        if greedy < opt:
            gap += 1
            if opt:
                max_rel = max(max_rel, (opt - greedy) / opt)
    print(f"greedy split suboptimal at K=3: {gap}/{trials}, "
          f"largest relative gap {pct(max_rel)}")
    cells = [(F(1), F(i, 2)) for i in range(8)]
    mean, half, total = random_mask_stats(cells)
    print(f"random single mask retains {pct(mean / full_fisher(cells))} on average "
          f"vs optimal {pct(optimal_partition(cells, 1) / full_fisher(cells))}; "
          f"{half}/{total} masks reach half the optimum")
    print()


def table9_two_param_overlap_sign():
    print("== 9. Two parameters, overlapping masks, worst-case signs ==")
    rng = random.Random(11)
    beats = equal = 0
    trials = 40
    for _ in range(trials):
        cells2 = [(F(rng.randint(1, 3)), F(rng.randint(-3, 3), 2),
                   F(rng.randint(-3, 3), 2)) for _ in range(4)]
        binary = two_param_binary_optimal(cells2)
        frac = two_param_fractional_optimal(cells2, steps=2)
        beats += frac > binary
        equal += frac == binary
    print(f"two-parameter D-optimality: half-splitting beats binary "
          f"{beats}/{trials} (equal in {equal})")
    cells = [(F(1), F(i, 2)) for i in range(8)]
    best_single = max(subset_fishers(cells))
    print(f"overlapping K=2 masks (repeat best mask, double-counting photons): "
          f"{float(2 * best_single):.2f} vs legal partition "
          f"{float(optimal_partition(cells, 2)):.2f} vs full {float(full_fisher(cells)):.2f}")
    for k in (1, 2):
        rets = []
        for mask in range(256):
            sign_cells = [(F(1), F(1) if mask >> i & 1 else F(-1)) for i in range(8)]
            rets.append(interval_optimal(sign_cells, k) / full_fisher(sign_cells))
        print(f"sign census s=+-1, N=8, K={k}: worst retained {pct(min(rets))}, "
              f"mean {pct(sum(rets) / len(rets))}")
    print()


def main():
    table1_image_optimal()
    table2_dipole()
    table3_structure()
    table4_fractional()
    table5_discard()
    table6_read_noise()
    table7_wrong_theta()
    table8_greedy_random()
    table9_two_param_overlap_sign()


if __name__ == "__main__":
    main()
