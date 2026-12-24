"""Engineering-unit increments and interval propagation for the search."""
from dataclasses import dataclass
from math import ceil, floor, inf, isfinite, pi, sqrt, ulp

from .fll import FLL_LINKS, FLL_KEYS
from .parameters import (
    DESIGN,
    NONNEG,
    K_C,
    K_I,
    K_L,
    KB,
    H,
    MU0,
    OUTPUT,
    PHI0,
    GEOM_KEYS,
    COIL_KEYS,
    BASE,
    HANDBOOK_DOMAIN,
    LANGEVIN_DOMAIN,
    MAX_DAMPING_RATIO,
    effective_beta,
    PERIMETER,
    polygon_hole,
    parallel,
    PortError,
    square_pickup,
    ring_area,
    slot,
    geometry,
    hole,
)

PARAMETERS = DESIGN | OUTPUT

# Defaults describe search resolution or an objective dead band in the displayed unit.
# None of these values represents a measurement error or a fabrication specification.
UNIT_RESOLUTION = {
    "1": 0.001,
    "个": 1,
    "mm": 0.01,
    "µm": 0.01,
    "nm": 1,
    "mm²": 0.001,
    "pH": 0.1,
    "nH": 0.001,
    "µA": 0.01,
    "A/cm²": 10,
    "fF": 0.1,
    "fF/µm²": 0.1,
    "Ω": 0.1,
    "K": 0.01,
    "h": 0.1,
    "nV/√Hz": 0.001,
    "pA/√Hz": 0.01,
    "fT/√Hz": 0.05,
    "µΦ₀/√Hz": 0.01,
    "µV/Φ₀": 1,
    "µV": 1,
    "nT/Φ₀": 0.01,
    "µA/Φ₀": 0.01,
}
DEFAULT_PRECISION = {key: UNIT_RESOLUTION.get(p.unit, 0.01) for key, p in PARAMETERS.items()}
DEFAULT_PRECISION.update(
    dp=1.0,
    Dp=1.0,
    wpick=1.0,
    Ladd=0.1,
    d=1.0,
    D=1.0,
    a=0.1,
    wf=0.1,
    sf=0.1,
    gap=0.1,
    reserve=0.1,
    gamma=0.0001,
    jw=0.005,
    jl=0.005,
    Rd=0.5,
    Rf=1.0,
    Vadc=0.01,
    Vmax=0.01,
    Gt=0.01,
    Ga=0.01,
    BmaxT=0.001,
    BmaxA=0.001,
    Rmatch=1.0,
    Phia=1.0,
    Phit=1.0,
    span=1000.0,
)


def roundoff(a, b):
    finite = [abs(v) for v in (a, b) if isfinite(v)]
    return 32 * ulp(max(finite, default=0.0))


@dataclass(frozen=True)
class Grid:
    origin: float
    step: float
    lo: float
    hi: float

    @property
    def first(self):
        return ceil((self.lo - self.origin - roundoff(self.lo, self.origin)) / self.step)

    @property
    def last(self):
        return floor((self.hi - self.origin + roundoff(self.hi, self.origin)) / self.step)

    @property
    def size(self):
        return max(0, self.last - self.first + 1)

    def at(self, index):
        return min(self.hi, max(self.lo, self.origin + index * self.step))

    def snap(self, value):
        index = round((value - self.origin) / self.step)
        return self.at(min(self.last, max(self.first, index)))

    def sample(self, limit):
        if self.size <= limit:
            return [self.at(i) for i in range(self.first, self.last + 1)]
        return [self.at(self.first + round(i * (self.size - 1) / (limit - 1))) for i in range(limit)]


def power_links(cfg, solver, rd_range):
    dim = {"jw": 2} if cfg.square else {"jw": 1, "jl": 1}
    links = [
        ("I0", 0.01, {"Jc": 1, **dim}),
        ("C", 1.0, {"cs": 1, **dim}),
        ("gamma", K_I, {"T": 1, "I0": -1}),
        ("bl", K_L, {"L": 1, "I0": 1}),
        ("bc", K_C, {"I0": 1, "R": 2, "C": 1}),
        ("gb", K_I * K_L, {"T": 1, "L": 1}),
        ("Lf", 1e9 * (PHI0 / (2 * pi)) ** 2 / KB, {"T": -1}),
        ("BF", 1e15 * PHI0, {"A": -1}),
        ("If", 1e18 * PHI0, {"Mf": -1}),
        ("B", 1.0, {"F": 1, "BF": 1}),
        ("Bs", 1.0, {"Fs": 1, "BF": 1}),
        ("energy", PHI0**2 / (2 * H), {"F": 2, "L": -1}),
        ("Es", PHI0**2 / (2 * H), {"Fs": 2, "L": -1}),
        ("Vn", 0.001, {"F": 1, "Vphi": 1}),
        ("fV", 1000.0, {"en": 1, "Vphi": -1}),
    ]
    if solver.method == "fit":
        links += [
            ("Vpp", 1.0, {"Vs": 1}),
            ("Vs", 1 / pi, {"Vphi": 1}),
            ("fI", 1.0, {"in": 1, "Rdyn": 1, "Vphi": -1}),
            ("Mdyn", 1e18 * PHI0, {"Rdyn": 1, "Vphi": -1}),
        ]
        if cfg.rdyn_ohm is None and rd_range is not None:
            links.append(("Rdyn", 1.0, {"R": 1}))
    return links + FLL_LINKS


def sensitivity_limits(ranges, cfg, solver, axes, *, direct_only=False):
    """Upper derivative bounds for direct algebraic links, in display units."""
    jac = {key: {key: 1.0} for key in axes}

    def propagate(output, parts):
        if output in axes:
            return
        gradient = {}
        for child, factor in parts.items():
            for axis, d in jac.get(child, {}).items():
                gradient[axis] = gradient.get(axis, 0.0) + d * factor
        if gradient:
            jac[output] = gradient

    linear = {"wpick": {"dp": 0.5, "Dp": 0.5}, "wp": {"D": 0.5, "d": 0.5}}
    if all(k in ranges for k in ("Nf", "wf", "sf")):
        n, w, s = (ranges[k][1] for k in ("Nf", "wf", "sf"))
        linear["outer"] = {"d": 1.0, "gap": 2.0, "Nf": 2 * (w + s), "wf": 2 * n, "sf": 2 * (n - 1)}
        linear["margin"] = {"D": 0.5, "outer": 0.5}
    if cfg.square:
        linear["jl"] = {"jw": 1.0}
    if not direct_only and {"d", "D"} <= ranges.keys():
        # With x=d/w, 0 <= x(1+x/2) gamma'(x) <= 0.595 / 2.07**0.75 < 0.35.
        # The partials in d and D contain gamma plus and minus this term.
        scale = PERIMETER[cfg.shape] * 0.25e-6
        linear["A0"] = {"d": 1.35 * scale * ranges["D"][1], "D": scale * ranges["d"][1]}
        if cfg.ground_slit_ph is None and {"wp", "a"} <= ranges.keys():
            wmax, amin, amax = ranges["wp"][1], ranges["a"][0], ranges["a"][1]
            if amin > 0 and isfinite(amax + wmax):
                # deff <= a+2w. On the clipped fit box |dfA/du|<1.1,
                # |dfA/dp|<0.31. Include both derivatives through w=(D-d)/2.
                t = (amax + 2 * wmax) * 1e-6
                linear["Asl"] = {"d": 2.3 * t, "D": 1.2 * t, "a": 1.1 * wmax * t / amin}
        if cfg.aw_mm2 is None:
            linear["Aw"] = {"A0": 1.0, "Asl": 1.0}
    for output, parts in linear.items():
        propagate(output, parts)
    if not cfg.override_L:
        propagate("L", {"Lj": 1.0})
    links = power_links(cfg, solver, ranges.get("Rd"))
    # A product of interval extrema across composite links can combine
    # incompatible designs. The optimizer probes those outputs locally.
    if direct_only:
        links = [link for link in links if link[0] in {"I0", "C", "Lf", "If", "Rdyn"}]
    ordered = sorted(links, key=lambda link: link[0] != "Rdyn")
    processed = set()
    for output, k, terms in ordered:
        if output in FLL_KEYS and output in processed:
            continue
        processed.add(output)
        if any(
            x not in ranges or not all(isfinite(v) for v in ranges[x]) or ranges[x][0] < 0 for x in terms
        ):
            continue
        changes = {}
        for diff, power in terms.items():
            if diff not in jac:
                continue
            factor = k * abs(power)
            for x, w in terms.items():
                exponent = w - (x == diff)
                lo, hi = ranges[x]
                if exponent < 0 and lo <= 0:
                    factor = None
                    break
                factor *= (lo if exponent < 0 else hi) ** exponent
            if factor is not None and isfinite(factor):
                changes[diff] = factor
        propagate(output, changes)
    propagate("BminA", {"BminT": 1.0, "Badc": 1.0})
    return {
        (key, axis): slope for key, parts in jac.items() for axis, slope in parts.items() if slope > 0
    }


GEOMETRY_INPUTS = GEOM_KEYS


class NoCommonDomain(ValueError):
    """Input domains are known to be disjoint."""


@dataclass(frozen=True)
class DomainConflict:
    existing: tuple | None
    implied: tuple | None
    inputs: frozenset
    reason: str


def interval_text(span):
    a, b = span
    return f"{a:.12g}" if a == b else f"[{a:.12g}, {b:.12g}]"


def conflict_text(conflicts, inputs=None, limit=4):
    lines, seen = [], set()
    for key, item in conflicts.items():
        names = tuple(k for k in PARAMETERS if k in item.inputs)
        signature = (names, item.reason)
        if signature in seen:
            continue
        seen.add(signature)
        p = PARAMETERS[key]
        line = (
            f"{p.label}（{p.symbol}，{p.unit}）的区间 {interval_text(item.existing)} "
            f"与 {interval_text(item.implied)} 无公共域。"
            if item.existing is not None
            else f"{p.label} 相关输入没有公共可用域。"
        )
        line += f"\n原因：{item.reason.rstrip('。')}。"
        if names:
            fields = "、".join(
                f"{PARAMETERS[k].symbol}={interval_text(inputs[k])} {PARAMETERS[k].unit}"
                if inputs and k in inputs
                else PARAMETERS[k].symbol
                for k in names
            )
            line += "\n相关输入：" + fields + "。"
        lines.append(line)
        if len(lines) == limit:
            break
    return "\n\n".join(lines)


def infer_ranges(initial, constraints, cfg, solver, guards=None, *, model_domain=False):
    """Intersect conservative intervals and propagate algebra in both directions."""
    d = dict(initial)
    conflicts = {}
    guards = guards or {}
    origins = {k: ({k}, {k}) for k in initial}

    def sources(keys):
        return frozenset().union(*(a | b for k in keys for a, b in [origins.get(k, (set(), set()))]))

    def merge(key, contender, tolerance=0.0, where=(), reason="参数关联式"):
        a, b = d.get(key, (-inf, inf))
        low_source, high_source = origins.get(key, (frozenset(), frozenset()))
        came_from = frozenset(where)
        lo, hi = max(a, contender[0]), min(b, contender[1])
        if lo > hi:
            if lo - hi > max(tolerance, roundoff(lo, hi)):
                if key in PARAMETERS:
                    opposing = high_source if contender[0] > b else low_source
                    conflicts.setdefault(
                        key, DomainConflict((a, b), contender, came_from | opposing, reason)
                    )
                return
            # Preserve a user-specified exact endpoint across arithmetic roundoff.
            value = b if b < contender[0] else a
            lo = hi = value
        d[key] = (lo, hi)
        origins[key] = (came_from if lo > a else low_source, came_from if hi < b else high_source)

    def known(key):
        return key in d and all(isfinite(v) for v in d[key])

    def equation_label(keys):
        return "、".join(PARAMETERS[k].symbol for k in keys) + " 的关联式"

    def linear(terms, constant=0.0):
        for key, k in terms.items():
            others = {x: -c / k for x, c in terms.items() if x != key}
            if not all(x in d for x in others):
                continue
            spans = [sorted((u * c, v * c)) for x, c in others.items() for u, v in [d[x]]]
            offset = constant / k
            scale = max([abs(offset)] + [abs(v) for pair in spans for v in pair if isfinite(v)])
            low, high = offset + sum(a for a, _ in spans), offset + sum(b for _, b in spans)
            if low == low and high == high:
                merge(key, (low, high), roundoff(scale, 0.0), sources(others), equation_label(terms))

    def powers(key, coefficient, terms, relation, positive=False):
        if positive:
            # Closed interval enclosure for strictly positive factors. This
            # also handles one-sided equipment bounds, e.g. G_act >= G_th.
            lo = hi = coefficient
            try:
                for x, w in terms.items():
                    a, b = d.get(x, (0.0, inf))
                    if b <= 0 or a == inf:
                        return
                    a = max(0.0, a)
                    lo *= (a if w > 0 else b) ** w
                    hi *= b**w if w > 0 else (a**w if a else inf)
            except OverflowError:
                return
            if lo == lo and hi == hi:
                # The FLL has redundant relations. Do not erode a valid grid
                # endpoint by a few ulps on every pass through a closed cycle.
                old = d.get(key, (-inf, inf))
                if lo != hi:
                    if abs(lo - old[0]) <= roundoff(lo, old[0]):
                        lo = old[0]
                    if abs(hi - old[1]) <= roundoff(hi, old[1]):
                        hi = old[1]
                merge(key, (lo, hi), where=sources(terms), reason=relation)
            return
        if not all(known(k) and d[k][0] >= 0 and (w >= 0 or d[k][0] > 0) for k, w in terms.items()):
            return
        lo = hi = coefficient
        for x, w in terms.items():
            try:
                a, b = sorted(v**w for v in d[x])
            except OverflowError:
                return
            lo *= a
            hi *= b
        if isfinite(lo) and isfinite(hi):
            merge(key, (lo, hi), where=sources(terms), reason=relation)

    equations = [
        {"D": 1, "d": -1, "wp": -2},
        {"Dp": 1, "dp": -1, "wpick": -2},
        {"Lgeo": 1, "Lpar": -1, "Lj": -1},
        {"Asigned": 1, "AwPart": -1, "ApPart": -1},
    ]
    merge("Lk", (cfg.kinetic, cfg.kinetic), reason="动能电感设置")
    if cfg.ground_slit_ph:
        merge("Lsl", (cfg.ground_slit_ph,) * 2, reason="局部地平面提取值")
    if cfg.ground_slit_ph is not None:
        merge("Asl", (0.0, 0.0), reason="局部屏蔽不加狭缝面积")
    geo_keys = tuple(k for k in GEOM_KEYS if not cfg.override_Mf or k not in COIL_KEYS)
    if not cfg.override_Mf:
        equations.append({"margin": 2, "outer": 1, "D": -1})
    for output, val, terms in (
        ("Aw", cfg.aw_mm2, {"A0": -1, "Asl": -1}),
        ("Ap", cfg.ap_mm2, {"Ap0": -1}),
        ("Lw", cfg.lw_ph, {"Lh": -1, "Lsl": -1, "Lk": -1}),
        ("Lp", cfg.lp_ph, {"Lp0": -1, "Ladd": -1}),
    ):
        if val is not None:
            merge(output, (val, val), reason="支路覆盖设置")
        else:
            equations.append({output: 1, **terms})
    if cfg.square:
        equations.append({"jl": 1, "jw": -1})
    if not cfg.override_L:
        equations.append({"L": 1, "Lgeo": -1})
    if not cfg.override_Mf:
        equations.append({"Mf": 1, "Mgeo": -1})
    if solver.method == "fit" and cfg.rdyn_ohm is not None:
        merge("Rdyn", (cfg.rdyn_ohm, cfg.rdyn_ohm), reason="模型页实测动态电阻")
    if cfg.area_mm2 is not None:
        merge("A", (cfg.area_mm2, cfg.area_mm2), reason="模型页有效面积覆盖值")
    for key, b in constraints.items():
        merge(key, (b.lo, b.hi), where=(key,), reason="用户填写的范围")
    for key in DESIGN:
        merge(key, (1.0 if key in {"Nf", "er", "fringe"} else 0.0, inf), reason="参数的物理允许范围")
    if model_domain:
        for key in (*FLL_KEYS, "Bs", "Fs", "BF", "If"):
            merge(key, (0.0, inf), reason="磁场、磁通、灵敏度和 FLL 增益的幅值必须为正")
    for key, b in guards.items():
        merge(key, b, where=sources(GEOMETRY_INPUTS + tuple(DESIGN)), reason="固定设计的模型计算值")
    if solver.method == "fit":
        merge("Rd", (inf, inf), reason="Handbook 经验法要求阻尼开路，有限值请用 Langevin")
    rd_lo, rd_hi = d["Rd"]
    open_only = rd_lo == inf
    domain, domain_name, strict_lower, strict_upper = {}, "", (), ()
    if model_domain:
        if solver.method == "langevin":
            domain, domain_name = LANGEVIN_DOMAIN, "Langevin 数值工作区"
            strict_upper = ("gamma",)
        elif open_only:
            domain, domain_name = HANDBOOK_DOMAIN, "Handbook 开路拟合工作区"
            strict_lower, strict_upper = ("bl", "gb"), ("gamma",)
        for key, span in domain.items():
            merge(key, span, reason=domain_name)
    for key in ("A0", "Asl", "Lsl", "Lh", "Aw", "Ap", "Ap0", "Lw", "Lp", "Lp0", "Lpar", "A", "Mgeo"):
        merge(key, (0.0, inf), reason="几何分量非负")
    links = power_links(cfg, solver, d.get("Rd"))
    if model_domain:
        links.append(("gb", 1.0, {"gamma": 1, "bl": 1}))
    for _ in range(10):
        previous = d.copy()
        for relation in equations:
            linear(relation)
        # Bound the square loop with independent positive factors, then verify
        # correlated points in geometry(). Do not assume signs for matrix inputs.
        di, de, width_p = d["dp"], d["Dp"], d["wpick"]
        ps = sources(("dp", "Dp", "wpick"))
        if di[0] >= de[1] or width_p[1] <= 0:
            conflicts["wpick"] = DomainConflict(None, None, ps, "Pickup 外边长必须大于内边长")
            break
        if 0 < di[0] <= di[1] < inf and de[1] < inf and de[0] >= di[0] and de[1] >= di[1]:
            merge(
                "Ap0",
                (square_pickup.area(di[0], de[0]), square_pickup.area(di[1], de[1])),
                where=ps,
                reason="Pickup 方环磁通聚焦",
            )
            if 0 < width_p[0] <= width_p[1] < inf:
                lo = square_pickup.inductance(di[0], di[0] / width_p[1])
                hi = square_pickup.inductance(di[1], di[1] / width_p[0])
                if di[0] == di[1] and de[0] == de[1]:
                    lo = hi = square_pickup.inductance(di[0], 2 * di[0] / (de[0] - di[0]))
                merge("Lp0", (lo, hi), where=ps, reason="Pickup 方环自感")
        # Invert on the positive definite branch only. At Lpar = Lother
        # the missing inductance may be unidentifiable. Do not divide there.
        if known("Lpar"):
            m = cfg.mutual_ph
            r0, r1 = d["Lpar"]
            for key, other in (("Lp", "Lw"), ("Lw", "Lp")):
                a, b = d[other]
                if a != b or not (0 < a < inf) or a == m or d[key][0] == d[key][1]:
                    continue
                eps = roundoff(a, r1)
                if a - r0 <= eps or r0 <= 0:
                    continue
                low = r0 + (r0 - m) ** 2 / (a - r0)
                high = r1 + (r1 - m) ** 2 / (a - r1) if a - r1 > eps else inf
                if r0 != r1:
                    low -= eps * (1 + ((a - m) / (a - r0)) ** 2)
                    if high < inf:
                        high += eps * (1 + ((a - m) / (a - r1)) ** 2)
                # Keep existing, narrower forward information when subtraction
                # is ill-conditioned at the endpoints.
                if low >= d[key][0] and high <= d[key][1]:
                    merge(key, (low, high), where=sources((other, "Lpar")), reason="并联电感反算")
        if known("Lw") and known("Lp"):
            w0, w1 = d["Lw"]
            p0, p1 = d["Lp"]
            origin = sources(("Lw", "Lp"))
            m = cfg.mutual_ph
            # At fixed m the weight functions are linear-fractional, and the
            # derivatives of Lpar in w,p are the squared branch weights.
            # Only take corner extrema on a wholly positive definite box.
            if min(w0, p0) > 0 and w1 * p1 < m * m - roundoff(w1 * p1, m * m):
                conflicts["Lpar"] = DomainConflict(None, None, origin, "支路互感超过正定上限")
                break
            if min(w0, p0) > 0 and (m == 0 or w0 * p0 - m * m > 1e-12 * w0 * p0):
                corners = [parallel(w, p, m) for w in set(d["Lw"]) for p in set(d["Lp"])]
                for j, key in enumerate(("Lpar", "etaW", "etaP")):
                    vals = [v[j] for v in corners]
                    merge(key, (min(vals), max(vals)), where=origin, reason="两支路电感矩阵消元")

                def weighted(interval, weight, sign=1):
                    v = [sign * x * y for x in interval for y in d[weight]]
                    return min(v), max(v)

                def magnitude(interval):
                    a, b = interval
                    return (0.0 if a <= 0 <= b else min(abs(a), abs(b)), max(abs(a), abs(b)))

                for key, weight, target, sign in (
                    ("Aw", "etaW", "AwPart", 1),
                    ("Ap", "etaP", "ApPart", -1 if cfg.reverse else 1),
                ):
                    if known(key):
                        merge(
                            target,
                            weighted(d[key], weight, sign),
                            where=sources((key, weight)),
                            reason="局部场响应加权",
                        )
                if cfg.area_mm2 is None and known("Asigned"):
                    merge("A", magnitude(d["Asigned"]), where=sources(("Asigned",)), reason="系统有向面积取幅值")
                if not cfg.override_Mf and known("Mfw"):
                    a, b = weighted(d["Mfw"], "etaW")
                    c, e = weighted((cfg.mfp_ph,), "etaP")
                    if a == b and c == e and abs(a + c) <= 1e-12 * (abs(a) + abs(c)):
                        conflicts["Mf"] = DomainConflict(
                            None, None, sources(("etaW", "etaP", "Mfw")), "有效反馈互感抵消或接近零，请核对反馈路径。"
                        )
                        break
                    merge(
                        "Mgeo",
                        magnitude((a + c, b + e)),
                        where=sources(("etaW", "etaP", "Mfw")),
                        reason="标准反馈经并联折算",
                    )
        radial_tol = 0.0
        if not cfg.override_Mf:
            n0, n1 = d["Nf"]
            n0 = ceil(n0 - roundoff(n0, 0)) if isfinite(n0) else n0
            n1 = floor(n1 + roundoff(n1, 0)) if isfinite(n1) else n1
            merge("Nf", (n0, n1), where=sources(("Nf",)), reason="反馈匝数必须为正整数")
            # Radial clearance uses metal edges only. Propagate even with open bounds.
            src = sources(("d", "D", "wp", "Nf", "gap", "wf", "sf", "reserve", "margin", "outer"))
            reason = "反馈绕组须完全落在垫圈内，单侧宽度 ≥ g + Nf wf + (Nf−1)sf + m₀"
            g, w, s, r = (d[k][0] for k in ("gap", "wf", "sf", "reserve"))
            m = max(r, d.get("margin", (0, inf))[0])
            # Differences such as (D-outer)/2 can lose several digits. Scale
            # roundoff to the operands, not the small gap left by subtraction.
            radial_tol = max(roundoff(d["D"][1], d["d"][1]), roundoff(d["wp"][1], m))

            def radial(key, span, divisor=1.0):
                merge(key, span, tolerance=radial_tol / divisor, where=src, reason=reason)

            radial("margin", (r, inf))
            radial("reserve", (0, d["margin"][1]))
            if isfinite(n0):
                build = g + n0 * w + (n0 - 1) * s
                radial("wp", (build + m, inf))
                upper = d["wp"][1] - m
                if isfinite(upper):
                    radial("gap", (0, upper - n0 * w - (n0 - 1) * s))
                    radial("wf", (0, (upper - g - (n0 - 1) * s) / n0), n0)
                    if n0 > 1:
                        radial("sf", (0, (upper - g - n0 * w) / (n0 - 1)), n0 - 1)
                    if w + s > 0:
                        limit = (upper - g + s) / (w + s)
                        if isfinite(limit) and abs(limit - round(limit)) * (w + s) <= radial_tol:
                            limit = round(limit)
                        radial("Nf", (1, limit), w + s)
            if n0 == n1 and isfinite(n0):
                line = {"outer": 1, "d": -1, "gap": -2, "wf": -2 * n0}
                if n0 > 1:
                    line["sf"] = -2 * (n0 - 1)
                linear(line)
                linear({"Mfw": 1, "Lh": -n0, "Lsl": -n0 / 2})
        if d["a"][0] >= d["d"][1]:
            conflicts["a"] = DomainConflict(None, None, sources(("a", "d")), "缝宽须小于孔口长度")
        if conflicts:
            break
        inner, diam, width = d["d"], d["D"], d["wp"]
        if 0 < inner[0] <= inner[1] < inf and 0 < width[0] <= width[1] < inf:
            lo, hi = inner
            u, v = width
            span = (polygon_hole(lo, lo / v, cfg.shape), polygon_hole(hi, hi / u, cfg.shape))
            # Only the unslotted area is known to increase in both dimensions.
            a, b = diam
            if a >= lo and b >= hi and isfinite(b):
                merge(
                    "A0",
                    (ring_area(lo, a, cfg), ring_area(hi, b, cfg)),
                    where=sources(("d", "D")),
                    reason="无缝环聚焦",
                )
            if cfg.ground_slit_ph is None and 0 < d["a"][0] <= d["a"][1] < inf:
                sl, sa = slot.ranges(cfg.shape, inner, width, d["a"])
                for key, interval in (("Lsl", sl), ("Asl", sa)):
                    merge(key, interval, where=sources(("d", "wp", "a")), reason="有限直缝及共面线解")
            if lo == hi and diam[0] == diam[1] and diam[0] > lo:
                span = (hole(lo, diam[0], cfg),) * 2
            merge("Lh", span, where=sources(("d", "D", "wp")), reason="垫圈孔电感与形状")
        if all(known(k) and d[k][0] == d[k][1] for k in geo_keys):
            try:
                exact = geometry(BASE | {k: d[k][0] for k in geo_keys}, cfg)
                if (
                    cfg.override_L
                    and not cfg.override_Mf
                    and known("L")
                    and exact["Mgeo"] ** 2 >= d["L"][1] * exact["LflEff"] * 1000
                ):
                    raise PortError("Mf", "外部 L 与几何反馈估计不相容，要求 Mf² < L·LFL,eff。")
                for key, v in exact.items():
                    if v is None:
                        continue
                    tol = radial_tol if key in {"margin", "outer"} else 0.0
                    merge(key, (v, v), tolerance=tol, where=sources(geo_keys), reason="直耦几何与并联关系")
            except PortError as exc:
                conflicts[exc.key] = DomainConflict(None, None, sources(geo_keys + ("L",)), str(exc))
                break
            except (ValueError, ArithmeticError) as exc:
                conflicts["D"] = DomainConflict(None, None, sources(geo_keys), str(exc))
                break
        if d["bc"][1] == 0.0:
            merge("C", (0.0, 0.0), where=sources(("bc",)), reason="I₀ 和 R 为正，βc = 0 要求 C = 0")
        if d["C"][1] == 0.0:
            merge("cs", (0.0, 0.0), where=sources(("C",)), reason="结面积为正，C = 0 要求 cJJ = 0")
        for key, factor, terms in links:
            if key in FLL_KEYS and not model_domain:
                continue
            positive = model_domain and (key in FLL_KEYS or key in ("Bs", "BF", "If"))
            relation = equation_label((key, *terms))
            powers(key, factor, terms, relation, positive)
            # Rearrange each positive monomial without dividing by a possible zero.
            for x, w in terms.items():
                others = {z: -a / w for z, a in terms.items() if z != x}
                powers(x, factor ** (-1 / w), {key: 1 / w, **others}, relation, positive)
        if model_domain:
            # max(x,y) can constrain both upper bounds. Its lower bound
            # constrains a particular operand only when the other cannot meet it.
            reason = "B_min,act = max(B_min,th, B_ADC)，B_min,th = √S_B,sys"
            left, right = d["BminT"], d["Badc"]
            merge(
                "BminA",
                (max(left[0], right[0]), max(left[1], right[1])),
                where=sources(("BminT", "Badc")),
                reason=reason,
            )
            minimum, maximum = d["BminA"]
            for side, other in (("BminT", "Badc"), ("Badc", "BminT")):
                dominates = d["match"][0] >= 1 if side == "BminT" else d["match"][1] <= 1
                required = (
                    minimum
                    if dominates or d[other][1] + roundoff(d[other][1], minimum) < minimum
                    else 0.0
                )
                merge(side, (required, maximum), where=sources(("BminA", other, "match")), reason=reason)
                if dominates:
                    merge("BminA", d[side], where=sources((side, "match")), reason=reason)
            if conflicts:
                break
        if "bl" in d:
            if open_only:
                linear({"beff": 1, "bl": -1})
        if model_domain and solver.method == "langevin" and not open_only:
            merge(
                "Rd",
                (d["R"][0] / MAX_DAMPING_RATIO, inf),
                where=sources(("R",)),
                reason="Langevin 数值区要求 R/R_damping≤30",
            )
            if d["Rd"][1] < inf:
                merge(
                    "R",
                    (0.0, MAX_DAMPING_RATIO * d["Rd"][1]),
                    where=sources(("Rd",)),
                    reason="Langevin 数值区要求 R/R_damping≤30",
                )
        quad = ("F", "fV", "fI")
        if all(known(k) and d[k][0] >= 0 for k in quad):
            merge(
                "Fs",
                tuple(sqrt(sum(d[k][i] ** 2 for k in quad)) for i in (0, 1)),
                where=sources(quad),
                reason="系统磁通白噪声平方和",
            )
        if known("Fs") and d["Fs"][0] >= 0:
            for k in quad:
                others = [x for x in quad if x != k]
                if all(known(x) and d[x][0] >= 0 for x in others):
                    low = d["Fs"][0] ** 2 - sum(d[x][1] ** 2 for x in others)
                    high = d["Fs"][1] ** 2 - sum(d[x][0] ** 2 for x in others)
                    error = roundoff(high, d["Fs"][1] ** 2)
                    if high >= -error:
                        merge(
                            k,
                            (sqrt(max(0.0, low - error)), sqrt(max(0.0, high + error))),
                            where=sources(("Fs", *others)),
                            reason="系统磁通白噪声平方和",
                        )
                    else:
                        conflicts.setdefault(
                            "Fs",
                            DomainConflict(
                                d["Fs"],
                                (sqrt(sum(d[x][0] ** 2 for x in others)), inf),
                                sources(("Fs", *others)),
                                "系统磁通白噪声平方和",
                            ),
                        )
        if d == previous:
            break
    if model_domain:
        for key in (*FLL_KEYS, "Bs", "Fs", "BF", "If"):
            if d[key][1] <= 0 or d[key][0] == inf:
                conflicts.setdefault(
                    key, DomainConflict(d[key], (0.0, inf), sources((key,)), "物理幅值必须为正有限数")
                )
    for key in DESIGN.keys() & d.keys():
        lo, hi = d[key]
        if hi < 0 or hi == 0 and key not in NONNEG or lo == inf and key != "Rd":
            conflicts.setdefault(key, DomainConflict(d[key], (0.0, inf), sources((key,)), "参数不在物理允许范围内"))
    for keys, index in ((strict_lower, 0), (strict_upper, 1)):
        for key in keys:
            edge = domain[key][index]
            other_end = d[key][1 - index]
            if (index == 0 and other_end <= edge) or (index == 1 and other_end >= edge):
                conflicts.setdefault(
                    key,
                    DomainConflict(
                        d[key],
                        domain[key],
                        sources((key,)),
                        f"{domain_name}要求 {PARAMETERS[key].symbol} {'>' if index==0 else '<'} {edge:g}",
                    ),
                )
    return d, conflicts
