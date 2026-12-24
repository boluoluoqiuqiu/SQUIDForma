"""Editable derived quantities. The simulation and the search share the same inverses."""
from math import isclose, pi, sqrt, isfinite
from .basis import PHI0, KB
from .parameters import BASE, SIGNED, NONNEG, independent_inputs
from .network import resolve

LINKED = {
    "Lp": ("dp", "Dp"),
    "Ap": ("Dp", "dp"),
    "wp": ("D", "d"),
    "wpick": ("Dp", "dp"),
    "I0": ("Jc", "jx", "jy"),
    "Ic2": ("Jc", "jx", "jy"),
    "gamma": ("Jc", "jx", "jy"),
    "C": ("cs", "jx", "jy", "Cadd"),
    "Rhalf": ("R",),
    "L": ("Lj", "LwAdd", "d"),
    "Ldc": ("Lj", "LwAdd", "Llead", "Lp", "d"),
    "Li": ("LiAdd", "d", "h"),
    "Mi": ("d", "a"),
    "ki": ("Lj", "LiAdd", "d"),
    "Cp": ("Cgp", "fringe", "er", "h"),
    "fs": ("er", "fringe", "h"),
    "MFL": ("Mstrayf", "Minputf"),
    "MCL": ("Mstrayc", "Minputc"),
    "bl": ("Jc", "jx", "jy", "Lj"),
    "blBare": ("Jc", "jx", "jy", "Lj"),
    "bc": ("R", "cs", "Jc", "jx", "jy", "Cadd"),
    "Lt": ("Llead", "Lp", "LiAdd"),
    "loadRatio": ("Lp", "Llead"),
    "Rh": ("RhSheet", "lh", "wh"),
    "Itrace": ("Jwire", "derate", "ti"),
    "Mf": (),
    "BmaxA": ("Rf", "Vmax"),
    "Ga": ("Rf",),
    "Phia": ("Rf", "Vmax"),
    "match": ("Rf", "Vadc"),
    "Badc": ("Rf", "Vadc"),
    "Rmatch": ("Vadc",),
    "Gt": ("Vadc",),
    "Phit": ("Vmax", "Vadc"),
    "BmaxT": ("Vmax", "Vadc"),
}


def options(k, cfg):
    if k in ("Lp", "Ap") and (cfg.pickup == "external" or k in cfg.ports):
        return ()
    if k == "Mf":
        return LINKED.get("M" + cfg.lock, ())
    if k in cfg.ports and k in ("L", "Li", "Mi", "Cp"):
        return ()
    return LINKED.get(k, ())


def close(x, y):
    return x is not None and isclose(x, y, rel_tol=5e-11, abs_tol=1e-13)


def electrical(d):
    a = d["jx"] * d["jy"]
    i = 0.01 * d["Jc"] * a
    c = d["cs"] * a + d["Cadd"]
    return dict(
        wp=(d["D"] - d["d"]) / 2,
        wpick=(d["Dp"] - d["dp"]) / 2 if "Dp" in d else None,
        I0=i,
        Ic2=2 * i,
        C=c,
        Rhalf=d["R"] / 2,
        gamma=2 * pi * KB * 4.2e6 / (i * PHI0) if i else None,
        bc=2 * pi * i * d["R"] ** 2 * c * 1e-21 / PHI0,
    )


def invert(d, cfg, k, t, x, compute=None):
    if k in ("wp", "wpick"):
        outer, inner = LINKED[k]
        return d[inner] + 2 * t if x == outer else d[outer] - 2 * t
    if k == "Rhalf":
        return 2 * t
    a = d["jx"] * d["jy"]
    if k in ("C", "bc"):
        if k == "bc":
            c = a * d["cs"] + d["Cadd"]
            product = t * PHI0 / (2 * pi * 1e-23)
            if x == "R":
                return sqrt(product / (d["Jc"] * a * c))
            if x == "Jc":
                return product / (d["R"] ** 2 * a * c)
            if x in ("jx", "jy"):
                # Solve A*(cs*A+Cadd)=constant using the positive root.
                z = product / (d["Jc"] * d["R"] ** 2)
                return (
                    2
                    * z
                    / (sqrt(d["Cadd"] ** 2 + 4 * d["cs"] * z) + d["Cadd"])
                    / d["jy" if x == "jx" else "jx"]
                )
            t = product / (a * d["Jc"] * d["R"] ** 2)
        if x == "Cadd":
            return t - d["cs"] * a
        if x == "cs":
            return (t - d["Cadd"]) / a
        return (t - d["Cadd"]) / d["cs"] / d["jy" if x == "jx" else "jx"]
    if k in ("bl", "blBare", "I0", "Ic2", "gamma"):
        if k.startswith("bl"):
            v = resolve(d, cfg)[0]
            if x == "Lj":
                return d[x] + (t - v[k]) * PHI0 / (2e-18 * v["I0"])
            t = t * PHI0 / (2e-18 * v["Ldc" if k == "bl" else "L"])
        if k == "gamma":
            t = 2 * pi * KB * 4.2e6 / (t * PHI0)
        if k == "Ic2":
            t /= 2
        return 100 * t / (a if x == "Jc" else d["Jc"] * d["jy" if x == "jx" else "jx"])
    v = resolve(d, cfg)[0]
    if k not in v:
        if not compute:
            raise ValueError("无法反算 " + k)
        y = compute(d).values[k]
        if y is None:
            raise ValueError("请检查反馈及拾取面积 " + k)
        inverse = (x == "Rf" and k in ("BmaxA", "Badc", "Phia")) or (
            x == "Vadc" and k in ("Phit", "BmaxT", "match")
        )
        return d[x] * (y / t if inverse else t / y)
    if v[k] is None:
        raise ValueError("当前模式无法反算 " + k)
    if close(v[k], t):
        return d[x]
    if k == "Mf":
        k = "M" + cfg.lock
        t = t if v[k] >= 0 else -t
    if k in ("MFL", "MCL"):
        return d[x] + (t - v[k]) * (1 if x.startswith("Mstray") else -1000 * v["Lt"] / v["Mi"])
    if k in ("L", "Ldc") and x == "Lj" or k == "Li" and x == "LiAdd" or k == "Lt":
        return d[x] + t - v[k]
    if k == "Ldc" and x in ("Lp", "Llead"):
        return d[x] + v["Mi"] ** 2 / (1000 * (v["L"] - t)) - v["Lt"]
    if k == "loadRatio":
        return d[x] + (t - v[k]) * v["Li"]
    if k == "Rh" or k == "Itrace":
        return d[x] * (v[k] / t if x == "wh" else t / v[k])
    # Local Newton iteration in displayed units. Every solution is checked by the forward model.
    value = d[x]
    for _ in range(16):
        y = resolve(d | {x: value}, cfg)[0][k]
        if close(y, t):
            return value
        dx = max(1, abs(value)) * 1e-6
        slope = (resolve(d | {x: value + dx}, cfg)[0][k] - y) / dx
        if not slope:
            break
        value += (t - y) / slope
    raise ValueError(k + " 对 " + x + " 不敏感或反算不收敛")


def solve(d, cfg, targets, pivots, compute=None):
    work = d.copy()
    for _ in range(12):
        before = work.copy()
        for k in LINKED:
            if k in pivots:
                x = pivots[k]
                y = invert(work, cfg, k, targets[k], x, compute)
                if not isfinite(y) or x not in SIGNED and (y < 0 or not y and x not in NONNEG):
                    raise ValueError(k + " 反算 " + x + " 超出物理范围")
                work[x] = y
        if all(close(work[x], before[x]) for x in pivots.values()):
            break
    return work


def _prepare_inverse_inputs(d, missing, entries, cfg):
    """Supply working values only for missing pivots, never for forward evaluation."""
    if "wp" in entries and entries["wp"] is not None:
        for x, other in (("D", "d"), ("d", "D")):
            if x in missing and d[other] is not None and other not in missing:
                d[x] = invert(d, cfg, "wp", entries["wp"], x)

    # Rh is proportional to length / width. A square is a neutral starting
    # ratio for the existing multiplicative inverse, not a heater dimension.
    if cfg.heater and entries.get("Rh") is not None:
        for x, other in (("lh", "wh"), ("wh", "lh")):
            if x in missing and other not in missing:
                d[x] = d[other]

    # For nonlinear inverses involving the hole, start inside the available
    # winding space. The existing Newton iteration and forward checks still apply.
    if d["d"] is None and d["D"] is not None and d["Ni"] is not None and any(
        entries.get(k) is not None and "d" in options(k, cfg) for k in LINKED
    ):
        def build(tag):
            n = d["N" + tag]
            return d["g" + tag] + n * d["w" + tag] + (n - 1) * d["s" + tag]

        inner = build("i")
        width = inner + d["ri"]
        if cfg.fl in ("main", "outer"):
            width = max(width, build("f") + d["rf"] + (inner if cfg.fl == "outer" else 0))
        if cfg.cl == "direct" and d["Nc"] is not None:
            width = max(width, build("c") + d["rc"])
        low = d["a"] / (0.4142135623730951 if cfg.shape == "octagon" else 1)
        high = d["D"] - 2 * width
        if high > low:
            d["d"] = (low + high) / 2

    # A trial must not hide missing input. Every provisional value still
    # has to be associated with a successful pivot in link().
    unresolved = sorted(k for k in missing if d[k] is None)
    if unresolved:
        raise ValueError("缺少独立输入或反算条件 " + "、".join(unresolved))


def link(entries, locks, priority, cfg):
    active = independent_inputs(cfg)
    d = {k: entries.get(k) for k in active}
    if d["Rd"] is None:
        d["Rd"] = float("inf")
    missing = {k for k in active if d[k] is None and k not in ("Lp", "Ap")}
    for k in missing:
        d[k] = BASE[k]
    if any(d[k] is None for k in missing):
        _prepare_inverse_inputs(d, missing, entries, cfg)
    # Reuse the last displayed dependent quantity only to fill a cleared independent input.
    fillers = [
        k
        for k in LINKED
        if k not in active
        and k not in priority
        and entries.get(k) is not None
        and missing.intersection(options(k, cfg))
    ]
    order = {k: i for i, k in enumerate(fillers + list(priority))}
    targets = {}
    pivots = {}
    conflict = set()
    for k in sorted(LINKED, key=lambda q: (q in locks, order.get(q, -1)), reverse=True):
        if k == "wpick" and cfg.pickup == "external":
            continue
        if k in active or k not in locks and k not in order:
            continue
        if entries.get(k) is None:
            if k in locks:
                conflict.add(k)
            continue
        opts = [
            x
            for x in options(k, cfg)
            if x in active and x not in locks and d[x] is not None and x not in pivots.values()
        ]
        if k not in locks:
            opts = [x for x in opts if x in missing or order.get(x, -1) < order[k]]
        if k in fillers:
            opts = [x for x in opts if x in missing]
        if not opts:
            if (
                priority
                and priority[-1] == k
                and not targets
                and k not in locks
                and set(options(k, cfg)).issubset(locks)
            ):
                targets[k] = entries[k]
            continue
        opts.sort(key=lambda x: (x not in missing, order.get(x, -1)))
        for x in opts:
            try:
                trial = solve(d, cfg, targets | {k: entries[k]}, pivots | {k: x})
                if k not in electrical(trial):
                    resolve(trial, cfg)
            except (ValueError, ArithmeticError):
                continue
            pivots[k] = x
            targets[k] = entries[k]
            break
        else:
            if k not in fillers:
                conflict.add(k)
    missing.difference_update(pivots.values())
    if missing:
        raise ValueError("缺少独立输入或反算条件 " + "、".join(sorted(missing)))
    d = solve(d, cfg, targets, pivots)
    state, meta = resolve(d, cfg)
    for k in locks | targets.keys():
        if k == "wpick" and cfg.pickup == "external":
            continue
        if k in LINKED and (entries.get(k) is None or not close(state.get(k), entries[k])):
            conflict.update({k} | (locks & set(options(k, cfg))))
    return d, state, meta, conflict
