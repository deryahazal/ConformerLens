"""Thermal weights and diagnostics. All internal energies are in kcal/mol."""

from dataclasses import dataclass
from math import exp, fsum, isfinite, log, sqrt
from random import Random

R = 0.00198720425864083
TIE_TOL = 1e-10


@dataclass(frozen=True)
class Conformer:
    key: str
    energy: float
    value: float
    degeneracy: int = 1


def evaluate(rows, temperature, target=None, shift=0.0):
    if not rows:
        raise ValueError("At least one conformer is required.")
    if not isfinite(temperature) or temperature <= 0 or not isfinite(shift):
        raise ValueError("Temperature must be positive and shift finite.")
    if target is not None and target not in {row.key for row in rows}:
        raise ValueError(f"Unknown conformer: {target}")
    energies = [r.energy + (shift if r.key == target else 0.0) for r in rows]
    minimum = min(energies)
    relative = [v - minimum for v in energies]
    if not all(isfinite(v) for v in relative):
        raise ValueError("Energy difference exceeds the supported numeric range.")
    logs = [log(r.degeneracy) - e / (R * temperature) for r, e in zip(rows, relative, strict=True)]
    top = max(logs)
    nums = [exp(s - top) for s in logs]
    denom = fsum(nums)
    weights = [n / denom for n in nums]
    mean = fsum(w * r.value for w, r in zip(weights, rows, strict=True))
    minimum_ids = [r.key for r, e in zip(rows, relative, strict=True) if e <= TIE_TOL]
    at_minimum = [r.value for r in rows if r.key in minimum_ids]
    return {
        "relative_kcal": relative,
        "weights": weights,
        "mean": mean,
        # Root-mean-square value; for dipole magnitudes this is the sqrt(<mu^2>) used with dielectric data.
        "rms": sqrt(fsum(w * r.value ** 2 for w, r in zip(weights, rows, strict=True))),
        "minimum_ids": minimum_ids,
        "dominant_ids": [r.key for r, s in zip(rows, logs, strict=True) if top - s <= TIE_TOL],
        # Largest |single minimum-energy conformer - ensemble mean|; ties report the worst case.
        "single_conformer_deviation": max(abs(v - mean) for v in at_minimum),
        "derivative_per_kcal": [-w * (r.value - mean) / (R * temperature)
                                for r, w in zip(rows, weights, strict=True)],
    }


def leave_one_out(rows, temperature):
    if len(rows) == 1:
        return [None]
    return [evaluate(rows[:i] + rows[i+1:], temperature)["mean"]
            for i in range(len(rows))]


def screen(rows, temperature):
    """Risk summary for one compatible group: how far a single conformer is from the ensemble."""
    result = evaluate(rows, temperature)
    slopes = [abs(d) for d in result["derivative_per_kcal"]]
    steepest = max(range(len(rows)), key=slopes.__getitem__)
    values = [r.value for r in rows]
    return {
        "conformers": len(rows),
        "mean": result["mean"],
        "rms": result["rms"],
        "minimum_ids": result["minimum_ids"],
        # with tied minima, the value of the tied conformer furthest from the mean, as in the deviation
        "minimum_value": max((r.value for r in rows if r.key in result["minimum_ids"]),
                             key=lambda v: abs(v - result["mean"])),
        "single_conformer_deviation": result["single_conformer_deviation"],
        "value_range": max(values) - min(values),
        "largest_weight": max(result["weights"]),
        "max_abs_derivative_per_kcal": slopes[steepest],
        "most_sensitive_id": rows[steepest].key,
    }


def extreme_means(rows, temperature, eps):
    """Lowest and highest Boltzmann mean when every conformer energy may move by at most eps kcal/mol.

    At the optimum each energy sits at a bound: conformers whose value lies above the optimal mean move
    down by eps and the others up (or the reverse for the lowest mean). So the exact extremes are found by
    scanning the n+1 thresholds along the conformers sorted by value.
    """
    if not isfinite(eps) or eps < 0:
        raise ValueError("The energy error bound must be finite and nonnegative.")
    rt = R * temperature
    logs = [log(r.degeneracy) - r.energy / rt for r in rows]
    top = max(logs)
    order = sorted(range(len(rows)), key=lambda i: rows[i].value)
    w = [exp(logs[i] - top) for i in order]
    wp = [wi * rows[i].value for wi, i in zip(w, order, strict=True)]
    n = len(rows)
    # Prefix (positions < k) and suffix (positions >= k) sums are accumulated separately. Computing the
    # suffix as total - prefix would lose the weights of conformers far above the minimum.
    sw, sp = [0.0] * (n + 1), [0.0] * (n + 1)
    tw, tp = [0.0] * (n + 1), [0.0] * (n + 1)
    for k in range(n):
        sw[k + 1], sp[k + 1] = sw[k] + w[k], sp[k] + wp[k]
    for k in range(n - 1, -1, -1):
        tw[k], tp[k] = tw[k + 1] + w[k], tp[k + 1] + wp[k]
    f = exp(-2 * eps / rt)  # relative factor between conformers moved down and up
    base = fsum(wp) / fsum(w)
    high, low = base, base
    for k in range(n + 1):
        # highest: values above the threshold (positions k..n-1) move down; the rest is damped by f
        den = f * sw[k] + tw[k]
        if den > 0:
            high = max(high, (f * sp[k] + tp[k]) / den)
        den = sw[k] + f * tw[k]
        if den > 0:
            low = min(low, (sp[k] + f * tp[k]) / den)
    return low, high


def critical_energy_error(rows, temperature, tolerance):
    """Smallest per-conformer energy error bound (kcal/mol) that can move the mean by `tolerance`.

    Returns None when no energy error can do it (the tolerance exceeds the distance from the mean to the
    largest or smallest property value).
    """
    if not isfinite(tolerance) or tolerance < 0:
        raise ValueError("The tolerance must be finite and nonnegative.")
    base = evaluate(rows, temperature)
    values = [r.value for r in rows]
    reach = max(max(values) - base["mean"], base["mean"] - min(values))
    slope = fsum(abs(d) for d in base["derivative_per_kcal"])
    result = {"tolerance": tolerance, "largest_possible_shift": reach,
              "first_order_estimate_kcal": tolerance / slope if slope else None,
              "critical_energy_error_kcal": None, "direction": None}
    if tolerance >= reach:
        return result

    def moved(eps):
        low, high = extreme_means(rows, temperature, eps)
        return max(high - base["mean"], base["mean"] - low)

    hi = 1.0
    while moved(hi) < tolerance:
        hi *= 2
        if hi > 1e6:  # the tolerance lies within rounding of the largest possible shift
            return result
    lo = 0.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if moved(mid) >= tolerance else (mid, hi)
    low, high = extreme_means(rows, temperature, hi)
    result.update(critical_energy_error_kcal=hi,
                  direction="up" if high - base["mean"] >= base["mean"] - low else "down")
    return result


def sample_energies(rows, temperature, sd, scale_sd, draws, seed, tolerance=None):
    """Monte Carlo over all relative energies at once.

    Each draw rescales every relative energy by one shared factor exp(scale_sd * z0), a systematic over- or
    underestimate of all gaps by the energy method, and adds independent noise sd * z_i (kcal/mol) to each
    conformer. Property values stay fixed.
    """
    for name, v in (("--energy-sd", sd), ("--gap-scale-sd", scale_sd)):
        if not isfinite(v) or v < 0:
            raise ValueError(f"{name} must be finite and nonnegative.")
    if not (sd or scale_sd):
        return None
    if len(rows) < 2 or not 100 <= draws <= 1000000:
        raise ValueError("Energy sampling requires two or more rows and 100–1,000,000 draws.")
    if draws * len(rows) > 50_000_000:
        raise ValueError("Too many draws for this many conformers; lower --draws (draws x conformers <= 5e7).")
    rt = R * temperature
    center = evaluate(rows, temperature)
    rel = center["relative_kcal"]
    lg = [log(r.degeneracy) for r in rows]
    rng = Random(seed)
    means, lowest = [], [0] * len(rows)
    for _ in range(draws):
        factor = exp(scale_sd * rng.gauss(0.0, 1.0)) if scale_sd else 1.0
        energies = [e * factor + (sd * rng.gauss(0.0, 1.0) if sd else 0.0) for e in rel]
        logs = [g - e / rt for g, e in zip(lg, energies, strict=True)]
        top = max(logs)
        nums = [exp(s - top) for s in logs]
        means.append(fsum(n * r.value for n, r in zip(nums, rows, strict=True)) / fsum(nums))
        lowest[min(range(len(rows)), key=energies.__getitem__)] += 1
    ordered = sorted(means)

    def quantile(p):
        pos = p * (draws - 1)
        left = int(pos)
        return ordered[left] + (pos - left) * (ordered[min(left + 1, draws - 1)] - ordered[left])

    prob_lowest = {r.key: c / draws for r, c in zip(rows, lowest, strict=True)}
    return {
        "model": "relative energies x exp(gap_scale_sd * z0) + energy_sd * z_i, z ~ N(0, 1)",
        "energy_sd_kcal": sd, "gap_scale_sd": scale_sd, "draws": draws, "seed": seed,
        "center_mean": center["mean"], "q05": quantile(.05), "q50": quantile(.5), "q95": quantile(.95),
        "prob_lowest": prob_lowest,
        "prob_minimum_changes": 1 - sum(prob_lowest[k] for k in center["minimum_ids"]),
        "prob_exceeds_tolerance": None if tolerance is None else
        sum(abs(m - center["mean"]) > tolerance for m in means) / draws,
    }


def sample_gap(rows, temperature, target, shift, sigma, draws, seed):
    """Independent draws of ONE offset to the target relative to all other rows."""
    if not isfinite(sigma) or sigma < 0:
        raise ValueError("Relative-energy uncertainty must be finite and nonnegative.")
    if not sigma:
        return None
    if len(rows) < 2 or not 100 <= draws <= 1000000:
        raise ValueError("Uncertainty requires two or more rows and 100–1,000,000 draws.")
    # Keep the unshifted group's log partition and mean fixed between draws.
    index = next(i for i, row in enumerate(rows) if row.key == target)
    other = rows[:index] + rows[index+1:]
    rest = evaluate(other, temperature)
    origin = min(r.energy for r in other)
    rt = R * temperature
    log_z = log(fsum(r.degeneracy * exp(-e / rt)
                     for r, e in zip(other, rest["relative_kcal"], strict=True)))
    item = rows[index]
    gap0 = item.energy - origin + shift
    rng = Random(seed)
    samples = []
    lowest = 0
    for _ in range(draws):
        gap = gap0 + rng.gauss(0.0, sigma)
        log_odds = log(item.degeneracy) - gap / rt - log_z
        z = exp(-abs(log_odds))
        weight = 1 / (1 + z) if log_odds >= 0 else z / (1 + z)
        samples.append(weight * item.value + (1 - weight) * rest["mean"])
        lowest += gap < -TIE_TOL
    samples.sort()

    def quantile(p):
        pos = p * (draws - 1)
        left = int(pos)
        return samples[left] + (pos - left) * (samples[left+1] - samples[left])

    return {"q05": quantile(.05), "q50": quantile(.5), "q95": quantile(.95),
            "prob_target_strictly_lowest": lowest / draws, "draws": draws,
            "model": "one Gaussian target offset relative to fixed other conformers"}
