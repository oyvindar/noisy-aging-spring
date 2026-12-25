"""Quick regression checks. The full Monte Carlo experiments live in checks.py."""
import unittest

import numpy as np

import aging_spring as spring


class SpringTests(unittest.TestCase):
    def test_last_zero_on_two_grids(self):
        def zeros(dt):
            return spring.swing(0.5, 1.0, 0.0, np.array([500.]), dt=dt)[2]
        coarse = zeros(0.01)
        fine = zeros(0.001)
        self.assertEqual(len(fine), 3)
        np.testing.assert_allclose(coarse, fine, atol=0.02, rtol=0)
        self.assertAlmostEqual(fine[-1], 90.427, delta=0.002)

    def test_backward_threshold_matches_bessel_zero(self):
        t = spring.point_of_no_return(1, 1.0, 32.0, 0.0, 28.0)[0]
        self.assertAlmostEqual(t, np.log(4 / 2.404825557695773**2), delta=3e-6)

    def test_fair_game_nonuniform_output_grid(self):
        t, chance, going, turn = spring.fair_game_paths(
            160, 12., 299, seed=4, return_turn_indices=True)
        self.assertEqual(chance.shape, (160, 300))
        self.assertEqual((t[0], t[-1]), (0., 12.))
        self.assertTrue(np.all(np.diff(t) > 0))
        self.assertTrue(np.all((0 <= chance) & (chance <= 1)))
        np.testing.assert_allclose(chance[:, 0], 1 / np.e)
        active = np.arange(len(t)) < turn[:, None]
        np.testing.assert_array_equal(going, active.mean(axis=0))
        self.assertTrue(np.all(chance[~active] == 0))
        self.assertTrue(np.all(np.diff(going) <= 0))
        self.assertEqual(going[-1], spring.share_still_going(0., n=160, seed=4, horizon=12.))

    def test_extend_the_same_paths(self):
        t, chance, going = spring.fair_game_paths(400, 16., 16, seed=1)
        t2, chance2, going2 = spring.fair_game_paths(400, 32., 32, seed=1)
        np.testing.assert_array_equal(t, t2[:17])
        np.testing.assert_array_equal(chance, chance2[:, :17])
        np.testing.assert_array_equal(going, going2[:17])
        self.assertEqual(going[-1], spring.share_never_turning(0., n=400, seed=1))

    def test_invalid_time_grids(self):
        with self.assertRaises(ValueError):
            spring.fair_game_paths(5, 1., 11, dt=0.1)
        with self.assertRaises(ValueError):
            spring.share_still_going(0., n=10, dt=0.3, horizon=1.)

    def test_late_kick_example(self):
        t, log_v, log_y = spring.late_kick(seed=6)
        self.assertEqual((t[0], t[-1]), (20., 1020.))
        self.assertTrue(np.isfinite(log_v).all())
        self.assertTrue((np.diff(log_y) <= 0).all())
        self.assertLess(log_v.min(), 0)
        self.assertGreater(log_v.max(), 0)
        self.assertEqual(log_y[0], 0.)


if __name__ == "__main__":
    unittest.main()
