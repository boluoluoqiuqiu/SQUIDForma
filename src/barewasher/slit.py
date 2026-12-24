"""Finite straight slit in an isolated ideal washer, engineering units.

Basis coefficients are project fits, not Drung constants. Reproduce with
validation/film_reference.py and validation/compare_washers.py.
"""
from math import pi, sqrt
from scipy.special import ellipk, ellipkm1
from scipy.constants import mu_0

# Coefficients of [1,u,u²,p,pu], first inductance then focused excess area.
COEFF = {
    "square": (
        (0.5600856, -0.0217824, 0.5754757, -0.0624276, 1.2092004),
        (0.2885326, 0.0546819, 0.2981247, -0.2829114, 0.4527729),
    ),
    "circle": (
        (0.585062, 0.2124302, 0.3004832, 0.0225619, 1.2321835),
        (0.3127415, 0.0889482, 0.1650407, -0.2706301, 0.4208267),
    ),
    "octagon": (
        (0.5640096, 0.1898667, 0.3467187, -0.0454647, 1.2743949),
        (0.2983657, 0.123595, 0.1658048, -0.2786107, 0.4410028),
    ),
}


def line(a, w):
    """Drung §I.C, before (11). Baseline length and strip width both w."""
    k = a / (a + 2 * w)
    m = k * k
    # scipy uses parameter k². ellipkm1 avoids subtracting tiny k² from one.
    denominator = ellipkm1(m)
    return (
        float(mu_0 * 1e6 * w * ellipk(m) / denominator),
        float(w * (a + 2 * w) * pi / (2 * denominator)),
    )


def variables(x, r):
    return 1 / (1 + min(10, max(2 / 19, x))), sqrt(min(0.4, max(1 / 27, r)))


def scale(c, u, p):
    b0, b1, b2, b3, b4 = c
    return b0 + u * (b1 + b2 * u) + p * (b3 + b4 * u)


def finite(shape, d, w, a):
    u, p = variables(d / w, a / w)
    cl, ca = COEFF[shape]
    L, A = line(a, w)
    return L * scale(cl, u, p), 1e-6 * (a * w + scale(ca, u, p) * (A - a * w))


def ranges(shape, inner, width, slit):
    """Enclose Lsl [pH] and Asl [mm²] without assuming monotonic increments."""
    lo, hi = inner
    u, v = width
    a, b = slit
    # Both quadratics increase with the first variable on the fitted box.
    # For a fixed first variable the second appears only linearly.
    low, p = variables(hi / u, a / v)
    high, q = variables(lo / v, b / u)
    cl, ca = COEFF[shape]
    l0, l1 = min(scale(cl, low, z) for z in (p, q)), max(scale(cl, high, z) for z in (p, q))
    a0, a1 = min(scale(ca, low, z) for z in (p, q)), max(scale(ca, high, z) for z in (p, q))
    # K(k)/K(k') increases in k. Split length, outer span and modulus.
    Lmin, Amin = line(a, v)
    Lmax, Amax = line(b, u)
    return (
        (l0 * Lmin * (u / v), l1 * Lmax * (v / u)),
        (
            1e-6 * ((1 - a0) * a * u + a0 * Amin * (u / v) * (a + 2 * u) / (a + 2 * v)),
            1e-6 * ((1 - a1) * b * v + a1 * Amax * (v / u) * (b + 2 * v) / (b + 2 * u)),
        ),
    )
