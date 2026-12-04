"""Simulated power of H1 for the arm-B sizes discussed in PREREGISTRATION.md section 3.

    py -I validation/power.py

Binormal scores with a given true AUC, at-risk labels drawn with a given prevalence, and the
pre-registered percentile bootstrap (lower 95% bound > 0.70; fewer than 15 at-risk molecules is
inconclusive). Uses numpy. Results vary slightly with the seed; they are planning numbers only.
"""
from statistics import NormalDist

import numpy as np

REPS, DRAWS, SEED = 300, 400, 1


def auc(pos, neg):
    return (pos[:, None] > neg[None, :]).mean() + 0.5 * (pos[:, None] == neg[None, :]).mean()


def power(n, prevalence, true_auc, rng):
    shift = 2 ** 0.5 * NormalDist().inv_cdf(true_auc)
    supported = inconclusive = 0
    for _ in range(REPS):
        y = rng.random(n) < prevalence
        if y.sum() < 15:
            inconclusive += 1
            continue
        s = rng.normal(shift * y, 1.0)
        boot = []
        for _ in range(DRAWS):
            i = rng.integers(0, n, n)
            if y[i].all() or not y[i].any():
                continue
            boot.append(auc(s[i][y[i]], s[i][~y[i]]))
        supported += np.percentile(boot, 2.5) > 0.70
    return supported / REPS, inconclusive / REPS


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    print("true AUC | prevalence | N | P(H1 supported) | P(fewer than 15 at risk)")
    for true_auc in (0.80, 0.85):
        for prevalence in (0.15, 0.20, 0.25):
            for n in (60, 80, 100, 150):
                p, q = power(n, prevalence, true_auc, rng)
                print(f"{true_auc:.2f} | {prevalence:.2f} | {n} | {p:.2f} | {q:.2f}")
