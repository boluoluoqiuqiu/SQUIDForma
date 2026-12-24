"""Parameter definitions and reversible identities. Display units at the API boundary."""
from dataclasses import dataclass
from math import atanh, tanh, hypot, inf, isclose, isfinite, log, pi, sqrt, tan

from . import slit as slot
from .fll import FLL_DEFAULTS, FLL_KEYS
from scipy.constants import Boltzmann as KB, h as H, e as E, mu_0 as MU0

PHI0 = H / (2 * E)
HANDBOOK_DOMAIN = {"bl": (0.5, 5.2), "gb": (0.0, 1.25), "gamma": (0.0, 1.0), "bc": (0.0, 1.0)}
LANGEVIN_DOMAIN = {"bl": (0.012, 25.0), "gamma": (0.0, 1.0), "bc": (0.0, 2.0)}
MAX_DAMPING_RATIO = 30.0


def effective_beta(beta, damping_ratio, normalized_voltage):
    """Magnitude of jωL || Rd, expressed as the equivalent screening parameter."""
    if damping_ratio == 0 or beta == 0:
        return beta
    return beta / hypot(1.0, pi * beta * damping_ratio * abs(normalized_voltage))


PERIMETER = {"square": 4.0, "octagon": 8 * tan(pi / 8), "circle": pi}


def hole(d, D, cfg):
    w = (D - d) / 2
    if cfg.shape != "circle":
        return polygon_hole(d, d / w, cfg.shape)
    r = d / D
    unit = D / 2 * (r - 0.197 * r**2 - 0.031 * r**6 + (1 + r) * atanh(r))
    return MU0 * 1e6 * unit


def polygon_hole(d, x, shape):
    q = PERIMETER[shape]
    return MU0 * 1e6 * q * d / pi * (log(x + 2.8) + 0.2 + 2.7 / q) / 2.07


def focusing_factor(d, D):
    """Drung (2016), Eq. (9), evaluated as w/(d+2.07w) even at w=0."""
    width = (D - d) / 2
    return 1 - 0.68 * (width / (d + 2.07 * width)) ** 1.75
