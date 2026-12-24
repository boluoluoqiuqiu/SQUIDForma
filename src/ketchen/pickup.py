"""Fast isolated square pickup solution. Calibrate only the two dimensionless
shape factors. The washer uses its separate, frozen finite-slit model.
"""
from bisect import bisect_right
from math import log, pi
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.constants import mu_0
import csv


def _build():
    raw = {}
    with Path(__file__).with_name("pickup_mesh.csv").open(encoding="utf8") as f:
        for row in csv.DictReader(f):
            d, D, h, A, L = map(float, row.values())
            raw[d, D, h] = (A, L)
    values = []
    for d, D, h in raw:
        if h != 0.25:
            continue
        a, l = (2 * v - u for v, u in zip(raw[d, D, h], raw[d, D, 2 * h]))
        x = 2 * d / (D - d)
        values.append(
            (
                log(x),
                l / (mu_0 * 1e6 * 4 * d / (pi * 2.07) * (log(2.8 + x) + 0.875)),
                a / (d * D * (1 - 0.68 / (x + 2.07) ** 1.75)),
            )
        )
    if len(values) != 26 or len(raw) != 78:
        raise ValueError("Pickup 薄膜系数表不完整，请恢复发布包中的 pickup_mesh.csv。")
    knots, cl, ca = zip(*sorted(values))
    return knots, tuple(PchipInterpolator(knots, data).c.T.tolist() for data in (cl, ca))


_KNOTS, _COEFF = _build()
MIN_X = 12 / 102
MAX_X = 212 / 2


def _factor(x, kind):
    # Clamp the wide-film correction. At the narrow-wire end let the relative
    # correction decay to zero to preserve A -> d² as the width tends to zero.
    if x <= MIN_X:
        return _COEFF[kind][0][-1]
    t = log(min(x, MAX_X))
    i = min(len(_KNOTS) - 2, max(0, bisect_right(_KNOTS, t) - 1))
    u = t - _KNOTS[i]
    a, b, c, d = _COEFF[kind][i]
    q = ((a * u + b) * u + c) * u + d
    return q if x <= MAX_X else 1 + (q - 1) * MAX_X / x


def inductance(d, x):
    return mu_0 * 1e6 * 4 * d / (pi * 2.07) * (log(2.8 + x) + 0.875) * _factor(x, 0)


def area(d, D):
    if d == D:
        return d * d * 1e-6
    x = 2 * d / (D - d)
    return 1e-6 * d * D * (1 - 0.68 / (x + 2.07) ** 1.75) * _factor(x, 1)
