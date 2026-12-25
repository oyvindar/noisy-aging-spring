"""Compare simulations with the theorems of the paper. Takes about five minutes."""
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import aging_spring as spring


def gumbel(u):
    return np.exp(-np.exp(-u))


def distance(sample):
    """Largest gap between the distribution of the sample and exp(-exp(-u))."""
    law, n = gumbel(np.sort(sample)), len(sample)
    return max(np.max(np.arange(1, n + 1) / n - law), np.max(law - np.arange(n) / n))


def exact_law(n=20000):
    print("Theorem 2: no turn observed by max(u, 0) + 32 vs. infinite-time law")
    u = np.arange(-2, 4.01, 0.5)
    share = np.array([spring.share_still_going(x, n=n, seed=i) for i, x in enumerate(u)])
    z = (share - gumbel(u)) / np.sqrt(gumbel(u) * (1 - gumbel(u)) / n)
    for row in zip(u, gumbel(u), share, z):
        print("  u = %4.1f   theory %.4f   simulated %.4f   z = %5.2f" % row)
    print("  descriptive chi-square %.1f for %d kick times" % (np.sum(z**2), len(u)))


def horizon_check(n=20000):
    print("Sensitivity to the observation horizon at u = 0, seed = 4")
    times, chance, going = spring.fair_game_paths(n, 32.0, 32, seed=4)
    for i in (12, 16, 24, 32):
        print(f"  s = {times[i]:.0f}   still going {round(n * going[i])}/{n} = {going[i]:.5f}"
              f"   sample mean N = {chance[:, i].mean():.5f}")


def matrix_sample(n=20000, size=40):
    rng = np.random.default_rng(1)
    s = []
    for start in range(0, n, 1000):
        g = rng.normal(size=(2, min(1000, n - start), size, size)) / np.sqrt(2)
        s.append(np.linalg.svd(g[0] + 1j * g[1], compute_uv=False)[:, -1])
    return -np.log(size * np.concatenate(s) ** 2)


def random_matrices(n=20000, size=40):
    print("Random matrices: distance to the law %.4f (95%% limit %.4f)"
          % (distance(matrix_sample(n, size)), 1.36 / np.sqrt(n)))


def number_of_zeros(n=200):
    print("Theorem 1: zero crossings of springs with eps = 1, sigma = 2")
    times = np.array([1e5])
    for p in (0.4, 0.5, 0.75):
        with ThreadPoolExecutor() as pool:
            zeros = list(pool.map(lambda i: spring.swing(p, 1.0, 2.0, times, seed=i)[2], range(n)))
        quiet = len(spring.swing(p, 1.0, 0.0, times, dt=0.01)[2])
        count = np.array([[np.sum(z <= t) for t in (1e3, 1e4, 1e5)] for z in zeros])
        print("  p = %.2f   mean number by t = 1e5: %.1f (no noise: %d)   springs with a zero in (1e4, 1e5]: %.0f %%"
              % (p, count[:, 2].mean(), quiet, 100 * np.mean(count[:, 2] > count[:, 1])))
        if p <= 0.5:
            guess = 2 * np.log(100) if p == 0.5 else 2 * (1e5 ** (1 - 2 * p) - 1e3 ** (1 - 2 * p)) / (1 - 2 * p)
            print("             new zeros from t = 1e3 to 1e5: %.1f (heuristic %.1f)"
                  % ((count[:, 2] - count[:, 0]).mean(), guess))


def universality(n=40000):
    print("Theorem 3: distance to the law of p = 1, for g = 1/2 (95%% limit %.4f)" % (1.36 / np.sqrt(n)))
    for p, s_max in ((2.0, 16.0), (0.75, 40.0)):
        gaps = [distance(spring.point_of_no_return(n, p, L, 0.5, s_max, seed=3)) for L in (4.0, 16.0, 64.0, 256.0)]
        print("  p = %.2f   L = 4, 16, 64, 256:  " % p + "  ".join("%.4f" % gap for gap in gaps))


if __name__ == "__main__":
    exact_law()
    horizon_check()
    random_matrices()
    number_of_zeros()
    universality()
