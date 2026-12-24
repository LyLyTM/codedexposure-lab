import random
import unittest
from fractions import Fraction as F

from codedexposurelab.core import (
    best_single_mask_threshold,
    dipole_cells,
    frame_fisher,
    fractional_optimal,
    full_fisher,
    greedy_split,
    group_fisher,
    image_optimal_census,
    interval_optimal,
    optimal_partition,
    partition_fisher,
    random_mask_stats,
    subset_fishers,
    two_param_binary_optimal,
    two_param_fractional_optimal,
)


class TestGroupFisher(unittest.TestCase):
    def test_single_cell_is_full(self):
        cells = [(F(2), F(3, 2))]
        self.assertEqual(group_fisher(cells, [0]), full_fisher(cells))
        self.assertEqual(full_fisher(cells), F(9, 2))

    def test_equal_response_no_loss(self):
        cells = [(F(1), F(2)), (F(3), F(2)), (F(5), F(2))]
        self.assertEqual(group_fisher(cells, [0, 1, 2]), full_fisher(cells))

    def test_opposite_response_cancels(self):
        cells = [(F(1), F(2)), (F(1), F(-2))]
        self.assertEqual(group_fisher(cells, [0, 1]), F(0))
        self.assertEqual(full_fisher(cells), F(8))

    def test_subset_fishers_match_direct(self):
        rng = random.Random(3)
        cells = [(F(rng.randint(1, 4)), F(rng.randint(-4, 4), 2)) for _ in range(7)]
        sf = subset_fishers(cells)
        for mask in range(1 << 7):
            idx = [i for i in range(7) if mask >> i & 1]
            self.assertEqual(sf[mask], group_fisher(cells, idx))

    def test_read_noise_reduces(self):
        cells = [(F(4), F(1))]
        self.assertEqual(group_fisher(cells, [0], sigma2=F(4)), F(2))


class TestOptimalPartition(unittest.TestCase):
    def test_anti_aligned_exact(self):
        cells = [(F(1), F(i, 2)) for i in range(8)]
        self.assertEqual(optimal_partition(cells, 1) / full_fisher(cells), F(25, 28))
        self.assertEqual(optimal_partition(cells, 2) / full_fisher(cells), F(27, 28))

    def test_k_equals_n_is_full(self):
        rng = random.Random(5)
        cells = [(F(rng.randint(1, 3)), F(rng.randint(-3, 3), 2)) for _ in range(6)]
        self.assertEqual(optimal_partition(cells, 6), full_fisher(cells))

    def test_monotone_in_k(self):
        rng = random.Random(5)
        cells = [(F(rng.randint(1, 3)), F(rng.randint(-3, 3), 2)) for _ in range(8)]
        vals = [optimal_partition(cells, k) for k in range(6)]
        self.assertEqual(vals, sorted(vals))

    def test_discard_mixed_sign(self):
        cells = [(F(1), F(2)), (F(1), F(1)), (F(1), F(-1)), (F(1), F(-2)), (F(3), F(0))]
        self.assertEqual(optimal_partition(cells, 1), F(9, 2))
        self.assertEqual(optimal_partition(cells, 1, allow_discard=False), F(0))
        self.assertEqual(optimal_partition(cells, 2), F(9))
        self.assertEqual(optimal_partition(cells, 2, allow_discard=False), F(63, 10))

    def test_interval_matches_subset_dp(self):
        rng = random.Random(7)
        for _ in range(40):
            n = rng.choice([6, 7, 8])
            cells = [(F(rng.randint(1, 5)), F(rng.randint(-4, 4), 2)) for _ in range(n)]
            for k in (1, 2, 3):
                self.assertEqual(optimal_partition(cells, k, allow_discard=False),
                                 interval_optimal(cells, k, allow_discard=False))
                self.assertEqual(optimal_partition(cells, k),
                                 interval_optimal(cells, k))

    def test_threshold_k1(self):
        rng = random.Random(9)
        for _ in range(60):
            cells = [(F(rng.randint(1, 5)), F(rng.randint(-6, 6), 2)) for _ in range(9)]
            self.assertEqual(optimal_partition(cells, 1),
                             best_single_mask_threshold(cells))

    def test_exactly_k_read_noise_peak(self):
        cells = [(F(1), F(i, 2)) for i in range(8)]
        vals = [optimal_partition(cells, k, sigma2=F(1),
                                   allow_discard=False, exactly=True)
                for k in range(1, 9)]
        self.assertEqual(vals.index(max(vals)) + 1, 3)
        self.assertLess(vals[-1], vals[0])


class TestFractional(unittest.TestCase):
    def test_splitting_never_beats_binary(self):
        rng = random.Random(42)
        for _ in range(15):
            cells = [(F(rng.randint(1, 4)), F(rng.randint(-3, 3), 2)) for _ in range(5)]
            self.assertEqual(fractional_optimal(cells, steps=2),
                             optimal_partition(cells, 2))

    def test_two_param_splitting_never_beats_binary(self):
        rng = random.Random(11)
        for _ in range(15):
            cells2 = [(F(rng.randint(1, 3)), F(rng.randint(-3, 3), 2),
                       F(rng.randint(-3, 3), 2)) for _ in range(4)]
            self.assertEqual(two_param_fractional_optimal(cells2, steps=2),
                             two_param_binary_optimal(cells2))


class TestImageOptimal(unittest.TestCase):
    def test_census_mean_is_k_over_n(self):
        s_values = [F(i, 2) for i in range(8)]
        below, total, mean, mn, mx = image_optimal_census(s_values, 2)
        self.assertEqual((below, total), (20160, 40320))
        self.assertEqual(mean, F(1, 4))
        self.assertEqual(mn, F(1, 140))
        self.assertEqual(mx, F(17, 28))


class TestDipole(unittest.TestCase):
    def setUp(self):
        self.cells = dipole_cells([F(2), F(1), F(-1), F(-2)],
                                  [F(4), F(3), F(2), F(1), F(1, 2), F(1, 4)])

    def test_frames_retain_nothing(self):
        self.assertEqual(frame_fisher(self.cells, 4), F(0))
        self.assertEqual(full_fisher(self.cells), F(2425, 8))

    def test_coded_exact_fractions(self):
        full = full_fisher(self.cells)
        self.assertEqual(interval_optimal(self.cells, 1) / full, F(40, 97))
        self.assertEqual(interval_optimal(self.cells, 2) / full, F(80, 97))
        self.assertEqual(interval_optimal(self.cells, 6) / full, F(7072, 7275))
        self.assertEqual(interval_optimal(self.cells, 12) / full, F(484, 485))


class TestBaselines(unittest.TestCase):
    def test_greedy_never_beats_optimal(self):
        rng = random.Random(11)
        for _ in range(30):
            cells = [(F(rng.randint(1, 4)), F(rng.randint(-4, 4), 2)) for _ in range(8)]
            self.assertLessEqual(greedy_split(cells, 3),
                                 interval_optimal(cells, 3, allow_discard=False))

    def test_random_mask_stats(self):
        cells = [(F(1), F(i, 2)) for i in range(8)]
        mean, half, total = random_mask_stats(cells)
        self.assertEqual((half, total), (93, 255))
        self.assertLess(mean, optimal_partition(cells, 1))

    def test_overlap_double_counts(self):
        cells = [(F(1), F(i, 2)) for i in range(8)]
        best_single = max(subset_fishers(cells))
        self.assertEqual(2 * best_single, F(125, 2))
        self.assertGreater(2 * best_single, full_fisher(cells))

    def test_sign_census_worst_case(self):
        for k, worst in ((1, F(1, 2)), (2, F(1))):
            rets = []
            for mask in range(256):
                cells = [(F(1), F(1) if mask >> i & 1 else F(-1)) for i in range(8)]
                rets.append(interval_optimal(cells, k) / full_fisher(cells))
            self.assertEqual(min(rets), worst)

    def test_partition_fisher_sums_groups(self):
        cells = [(F(1), F(1)), (F(1), F(-1)), (F(2), F(1, 2))]
        self.assertEqual(partition_fisher(cells, [[0], [1, 2]]),
                         group_fisher(cells, [0]) + group_fisher(cells, [1, 2]))


if __name__ == "__main__":
    unittest.main()
