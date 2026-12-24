"""Precision-aware, mixed-integer search for independent and calculated parameters."""
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from itertools import combinations, product
from math import ceil, floor, inf, isfinite, nextafter, prod

import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.stats import qmc, rankdata

from .fll import FLL_DEFAULTS, FLL_KEYS, FLL_STATIC, static_limits
from .model import evaluate, performance, recalculate_range
from .parameters import (
    BASE,
    DESIGN,
    ENVELOPES,
    KB,
    OUTPUT,
    PHI0,
    independent_inputs,
    positive_key,
    resolve,
)
from .precision import (
    Grid,
    NoCommonDomain,
    PARAMETERS,
    conflict_text,
    infer_ranges,
    interval_text,
    roundoff,
    sensitivity_limits,
)

DEFAULT_ENVELOPES = {**ENVELOPES, "L": (10, 1000), "Mf": (5, 5000)}
from .parameters import GEOM_OUTPUTS, COIL_KEYS, COIL_VALUES

STATIC_OUTPUTS = {*FLL_STATIC, "gb", "Lf", "BF", "If", *GEOM_OUTPUTS}


@dataclass(frozen=True)
class Bound:
    lo: float = -inf
    hi: float = inf
    strict_lo: bool = False
    strict_hi: bool = False
    step: float | None = None

    def __post_init__(self):
        if self.lo != self.lo or self.hi != self.hi:
            raise ValueError("约束不能使用 NaN。")
        if self.lo > self.hi or self.fixed and (self.strict_lo or self.strict_hi):
            raise NoCommonDomain("约束上下界没有交集。")
        if self.step is not None and not (isfinite(self.step) and self.step > 0):
            raise ValueError("步长必须是正有限数。")

    @property
    def fixed(self):
        return self.lo == self.hi

    def scale(self):
        return max([abs(x) for x in (self.lo, self.hi) if isfinite(x)] + [1e-6])

    def margin(self, value):
        if self.fixed:
            return (
                -abs(value - self.lo) / self.scale()
                if isfinite(value) and isfinite(self.lo)
                else (0.0 if value == self.lo else -inf)
            )
        return min(
            (value - self.lo) / self.scale() if self.lo != -inf else inf,
            (self.hi - value) / self.scale() if self.hi != inf else inf,
        )

    def accepts(self, value):
        if value is None:
            return False
        if self.fixed:
            if value == self.lo:
                return True
            return (
                isfinite(value)
                and isfinite(self.lo)
                and abs(value - self.lo) <= max(1e-9 * self.scale(), roundoff(value, self.lo))
            )
        lower = value > self.lo if self.strict_lo else value >= self.lo - roundoff(value, self.lo)
        upper = value < self.hi if self.strict_hi else value <= self.hi + roundoff(value, self.hi)
        return lower and upper


@dataclass(frozen=True)
class Goal:
    key: str
    mode: str
    target: float | None = None
    tolerance: float = 0.0

    def cost(self, value):
        if self.mode == "min":
            return value
        if self.mode == "max":
            return -value
        return abs(value - self.target)

    def tolerance_check(self, actual, reference):
        """Deviation from the target or best feasible value, in the goal's own unit."""
        deviation = 0.0 if actual == reference else abs(actual - reference)
        excess = (
            0.0
            if deviation <= self.tolerance + roundoff(actual, reference)
            else deviation - self.tolerance
        )
        return deviation, excess


@dataclass
class SearchResult:
    status: str
    message: str
    designs: list
    constraints: dict
    goals: list
    settings: dict = field(default_factory=dict)
    samples: list = field(default_factory=list)
    plots: list = field(default_factory=list)
    limits: dict = field(default_factory=dict)
    ranking: list = field(default_factory=list)
    grids: dict = field(default_factory=dict)
    pivots: dict = field(default_factory=dict)
    step_sources: dict = field(default_factory=dict)


def value(result, key):
    return result.design[key] if key in DESIGN else result.values.get(key)


def sample_value(row, key):
    return row["design"][key] if key in DESIGN else row["values"].get(key)


class Problem:
    def __init__(self, constraints, goals, cfg, solver, cancel=None, *, free_unset=False):
        self.keep_steps = False
        self.constraints = constraints.copy()
        self.unrestricted = (
            set(DESIGN).difference(constraints, (g.key for g in goals)) if free_unset else set()
        )
        self.review_warning = ""
        self.goals = goals
        self.cfg, self.solver, self.cancel = cfg, solver, cancel
        self.free = independent_inputs(cfg)
        active = set(constraints) | {g.key for g in goals}
        rd_bound = constraints.get("Rd")
        self.unavailable = {"Ib", "Vb", "noise_se"} if solver.method == "fit" else {"Vn_fit"}
        if solver.method == "fit" and rd_bound is not None and not rd_bound.accepts(inf):
            self.unavailable.add("Vn_fit")
        if cfg.override_Mf:
            self.unavailable.update((*COIL_KEYS, *COIL_VALUES))
        if bad := self.unavailable & active:
            labels = "、".join(PARAMETERS[k].symbol for k in sorted(bad))
            raise ValueError(f"此计算设置无法输出 {labels}。请检查工作点或并联阻尼设置。")
        self.fixed = {}
        self.limits = {}
        self.origin = {}
        self.open_rd = False
        for key in self.free:
            bound = constraints.get(key)
            if key == "Rd" and solver.method == "fit":
                if bound is not None and not bound.accepts(inf):
                    raise ValueError("经验公式要求 Rd 开路，有限阻尼请用 Langevin。")
                self.fixed[key] = inf
                continue
            if key == "Rd" and bound is None and key not in active and not free_unset:
                self.fixed[key] = inf
                continue
            if bound is None and not free_unset and key not in active:
                if key in BASE:
                    self.fixed[key] = BASE[key]
                    continue
                raise ValueError(f"请输入 {DESIGN[key].symbol} 的约束或选择搜索。")
            bound = bound or Bound()
            if key == "Nf" and bound.step is not None and not float(bound.step).is_integer():
                raise ValueError("反馈匝数 Nf 的步长必须是正整数。")
            if bound.fixed:
                if (
                    not positive_key(key, bound.lo)
                    or key == "Nf"
                    and not (bound.lo >= 1 and float(bound.lo).is_integer())
                ):
                    raise NoCommonDomain(f"{DESIGN[key].symbol} 的固定值 {bound.lo:g} 与物理允许域没有交集。")
                self.fixed[key] = bound.lo
                continue
            dlo, dhi = DEFAULT_ENVELOPES[key]
            lo = bound.lo if isfinite(bound.lo) else min(dlo, bound.hi * 0.5)
            hi = bound.hi if isfinite(bound.hi) else max(dhi, lo * 2)
            if key == "Nf":
                lo = max(1, floor(lo) + 1 if bound.strict_lo else ceil(lo))
                hi = ceil(hi) - 1 if bound.strict_hi else floor(hi)
            else:
                lo = max(lo, 0.0)
                if lo == 0 and not positive_key(key, 0.0):
                    lo = min(dlo, max(1e-12, 1e-6 * hi)) if isfinite(bound.lo) else min(dlo, hi * 0.5)
                if bound.strict_lo and lo == bound.lo:
                    lo = nextafter(lo, inf)
                if bound.strict_hi and hi == bound.hi:
                    hi = nextafter(hi, -inf)
            if not (
                isfinite(lo)
                and isfinite(hi)
                and lo <= hi
                and positive_key(key, lo)
                and positive_key(key, hi)
            ):
                raise NoCommonDomain(
                    f"{DESIGN[key].symbol} 的区间 {interval_text((bound.lo,bound.hi))} 与物理允许域没有交集。"
                )
            self.origin[key] = bound.lo if isfinite(bound.lo) and bound.lo >= 0 and key != "Nf" else lo
            if lo == hi:
                self.fixed[key] = lo
            else:
                self.limits[key] = Bound(lo, hi)
            if key == "Rd" and not bound.fixed and bound.accepts(inf):
                self.open_rd = key in self.limits
        self.grids = {}
        self.step_sources = {}
        self.pivots = {}
        self.archive = {}
        self.cached_evaluation = lru_cache(maxsize=16384)(self._evaluate_items)
        self._last_numeric = (None, None)
        self.rejections = 0
        self.error_example = ""
        self.attempts = 0
        self.dependent = {k: b for k, b in constraints.items() if k not in self.free}

    @property
    def vary(self):
        return list(self.limits)

    def preview(self):
        initial = {
            **{k: (v, v) for k, v in self.fixed.items()},
            **{k: (b.lo, b.hi) for k, b in self.limits.items()},
        }
        for k, grid in self.grids.items():
            initial[k] = (grid.at(grid.first), grid.at(grid.last))
        if self.open_rd:
            initial["Rd"] = (initial["Rd"][0], inf)
        ranges, conflicts = infer_ranges(
            initial, self.constraints, self.cfg, self.solver, model_domain=True
        )
        # Exact values at a fully specified design can propagate to all fit outputs.
        if (
            not conflicts
            and self.solver.method == "fit"
            and all(
                k in ranges and ranges[k][0] == ranges[k][1] for k in self.free if k not in FLL_DEFAULTS
            )
        ):
            # The user-supplied readout ASDs already include the feedback
            # network. Changing the FLL scale alone leaves SQUID noise fixed.
            physical = {k: ranges[k][0] for k in self.free if k in ranges}
            result = self.cached_evaluation(tuple(sorted(physical.items())))
            if result is not None:
                exact = {
                    k: (v, v) for k, v in result.values.items() if v is not None and k not in FLL_KEYS
                }
                ranges, conflicts = infer_ranges(
                    initial, self.constraints, self.cfg, self.solver, exact, model_domain=True
                )
        return ranges, conflicts

    def physical_at(self, values):
        return self.fixed | dict(zip(self.vary, values))

    def decode(self, x, snap=True):
        d = self.fixed.copy()
        for k, t in zip(self.vary, x):
            b = self.limits[k]
            if k == "Rd" and self.open_rd and t > 1.0:
                d[k] = inf
                continue
            v = b.lo + float(t) * (b.hi - b.lo)
            if snap and k in self.grids:
                v = self.grids[k].snap(v)
            elif k == "Nf":
                v = float(round(v))
            d[k] = v
        return d

    def encode(self, d):
        return np.asarray([(d[k] - b.lo) / (b.hi - b.lo) for k, b in self.limits.items()])

    def _evaluate_items(self, items):
        try:
            if self.solver.method == "langevin":
                core = tuple((k, v) for k, v in items if k not in FLL_DEFAULTS)
                if self._last_numeric[0] == core:
                    return recalculate_range(self._last_numeric[1], dict(items))
            d, g = resolve(dict(items), self.cfg)
            r = performance(d, g, self.cfg, self.solver, include_series=False, cancel=self.cancel)
            if self.solver.method == "langevin":
                self._last_numeric = core, r
            return r
        except (ValueError, ArithmeticError) as exc:
            self.error_example = str(exc)
            return None

    def probe(self, physical, dynamic=False):
        """Use directly calculated values even when an electrical model point is invalid."""
        try:
            d, g = resolve(physical, self.cfg)
        except (ValueError, ArithmeticError):
            return {}
        out = {
            **d,
            **g,
            "gb": d["gamma"] * d["bl"],
            "If": 1e18 * PHI0 / d["Mf"],
            "BF": 1e15 * PHI0 / g["A"],
            "Lf": 1e9 * (PHI0 / (2 * np.pi)) ** 2 / (KB * d["T"]),
        }
        out.update(static_limits(d, out))
        if self.solver.method == "fit" or dynamic:
            r = self.cached_evaluation(tuple(sorted(physical.items())))
            if r is not None:
                out.update({k: v for k, v in r.values.items() if v is not None})
        return out

    def prepare(self, ranges, precision):
        singletons = {}
        # Algebra can eliminate a free axis or narrow it before sampling.
        for key, b in list(self.limits.items()):
            lo, hi = ranges.get(key, (b.lo, b.hi))
            lo, hi = max(b.lo, lo), min(b.hi, hi)
            if key == "Nf":
                lo, hi = ceil(lo - roundoff(lo, hi)), floor(hi + roundoff(lo, hi))
            if lo > hi:
                raise ValueError(f"{DESIGN[key].symbol} 的关联范围内没有可搜索的取值。")
            if lo == hi and not (key == "Rd" and self.open_rd):
                # A closed inequality can leave just one admissible endpoint.
                # Keep the original axis for slope probes until the grid has
                # been checked. Exact dependent equations may eliminate it.
                singletons[key] = lo
            elif lo < hi:
                self.limits[key] = Bound(lo, hi)
        steps = {k: b.step for k, b in self.constraints.items() if b.step is not None and not b.fixed}
        for goal in self.goals:
            if goal.tolerance > 0.0:
                steps[goal.key] = min(steps.get(goal.key, inf), goal.tolerance)
        exact = {
            k: b
            for k, b in self.dependent.items()
            if b.fixed
            and isfinite(b.lo)
            and (self.solver.method == "fit" or k in DESIGN or k in STATIC_OUTPUTS)
        }
        if exact and singletons:
            initial = {k: (v, v) for k, v in self.fixed.items()} | {
                k: (b.lo, b.hi) for k, b in self.limits.items()
            }
            from_equalities, _ = infer_ranges(initial, exact, self.cfg, self.solver)
            for x, v in list(singletons.items()):
                a, b = from_equalities.get(x, (-inf, inf))
                if x not in {"Rd", "Nf"} and a == b:
                    self.fixed[x] = v
                    del self.limits[x], singletons[x]
        if precision:
            for key in self.vary:
                if key in self.constraints and key in precision and precision[key] is not None:
                    steps.setdefault(key, precision[key])
        # Explicitly protected grids need no sensitivity probes. Exact
        # equalities still need slopes to choose their elimination coordinates.
        free_axes = {x for x in self.vary if x not in self.unrestricted or x == "Nf"}
        need_steps = any(not self.keep_steps or x not in steps for x in free_axes)
        requested = (set(steps) - set(self.vary)) if need_steps else set()
        probe_keys = requested | set(exact)
        dynamic = self.solver.method != "fit" and any(
            k in OUTPUT and k not in STATIC_OUTPUTS for k in probe_keys
        )
        slopes = self.sensitivities(probe_keys, dynamic) if probe_keys and self.limits else {}
        analytic = (
            sensitivity_limits(ranges, self.cfg, self.solver, self.vary, direct_only=True)
            if requested
            else {}
        )
        for pair, slope in analytic.items():
            if pair[0] in requested:
                slopes[pair] = slope
        # Exact dependent constraints choose continuous pivots. They are solved
        # from the equalities after the remaining coordinates have been snapped.
        for k in exact:
            if k in ranges and ranges[k][0] == ranges[k][1] and not self.limits:
                continue
            available = [
                x
                for x in self.vary
                if x not in {"Nf", "Rd"} and x not in singletons and x not in self.pivots.values()
            ]
            if not available:
                break
            best = max(
                available,
                key=lambda x: (
                    slopes.get((k, x), 0.0) * (self.limits[x].hi - self.limits[x].lo),
                    x not in steps,
                ),
            )
            if slopes.get((k, best), 0.0) > 0:
                self.pivots[k] = best
        for x, b in self.limits.items():
            if x in self.pivots.values():
                continue
            if x in self.unrestricted and x != "Nf":
                continue
            candidates = [(steps[x], x, 1.0)] if x in steps else []
            for k, h in steps.items():
                derivative = slopes.get((k, x), 0.0)
                if k != x and derivative > 0 and not (self.keep_steps and x in steps):
                    candidates.append((h / derivative, k, derivative))
            if candidates:
                step, source, slope = min(candidates, key=lambda choice: choice[0])
            elif precision and x in precision:
                step, source, slope = precision[x], None, None
            elif x == "Nf":
                step, source, slope = 1.0, None, None
            else:
                continue
            if x == "Nf":
                step = max(1.0, floor(step + 1e-9))

            if not isfinite(step) or step < max(roundoff(b.lo, b.hi), 1e-15):
                raise ValueError(f"{DESIGN[x].symbol} 的折算步长小于浮点分辨率。")
            grid = Grid(self.origin[x], step, singletons.get(x, b.lo), singletons.get(x, b.hi))
            if not grid.size:
                raise ValueError(f"{DESIGN[x].symbol} 的关联范围内没有与步长对应的网格点。")
            self.grids[x] = grid
            self.step_sources[x] = (source, slope)
        for x, v in singletons.items():
            self.fixed[x] = v
            self.limits.pop(x)
            self.grids.pop(x, None)
            self.step_sources.pop(x, None)

    def sensitivities(self, keys, dynamic):
        """Estimate total changes from paired physical designs, never mixed extrema."""
        nominal, center = {}, {}
        for k, b in self.limits.items():
            center[k] = (b.lo + b.hi) / 2
            ref = BASE.get(k, center[k])
            nominal[k] = min(b.hi, max(b.lo, ref if isfinite(ref) else center[k]))
        for point in (nominal, center):
            if "Nf" in point:
                point["Nf"] = round(point["Nf"])
        cache = {}

        def at(ref, x, v):
            point = self.fixed | ref | {x: v}
            tag = tuple(sorted(point.items()))
            if tag not in cache:
                if self.cancel and self.cancel():
                    raise InterruptedError("计算已取消。")
                cache[tag] = self.probe(point, dynamic)
            return cache[tag]

        # Prefer samples within the requested design constraints. If no such
        # sample exists, retain a model-valid local estimate for narrow windows.
        def meets(point):
            return bool(point) and all(bound.accepts(point.get(k)) for k, bound in self.dependent.items())

        preferred, fallback = {}, {}

        def measure(ref, x, anchor):
            b = self.limits[x]
            h = (b.hi - b.lo) * (0.02 if dynamic else 0.0005)
            if x == "Nf":
                h = max(1, round(h))
            elif anchor > 0:
                h = min(h, max(0.02 * anchor, 2 * roundoff(b.lo, b.hi)))
            a, z = max(b.lo, anchor - h), min(b.hi, anchor + h)
            if z <= a:
                return
            # Langevin uses one paired perturbation per axis, same seed.
            points = (a, z) if dynamic else sorted({a, anchor, z})
            samples = [at(ref, x, v) for v in points]
            for left, right, dx in zip(samples, samples[1:], np.diff(points)):
                ok = meets(left) or meets(right)
                for k in keys & left.keys() & right.keys():
                    v, w = left[k], right[k]
                    if k == x or not (isfinite(v) and isfinite(w)):
                        continue
                    pair = (k, x)
                    dest = preferred if ok else fallback
                    slope = abs(v - w) / float(dx) if abs(v - w) > roundoff(v, w) else 0.0
                    dest[pair] = max(dest.get(pair, 0.0), slope)

        for x, b in self.limits.items():
            if not (keys - {x}):
                continue
            refs = [nominal] if dynamic else [nominal, center]
            # On a two-dimensional search box include the other axis's faces.
            # This captures trade-offs such as the minimum hole at B <= B_limit.
            if not dynamic and len(self.limits) == 2 and self.dependent:
                other = next(k for k in self.limits if k != x)
                side = self.limits[other]
                refs.extend(nominal | {other: v} for v in (side.lo, side.hi))
            for ref in refs:
                anchors = {ref[x]} if dynamic else {ref[x], b.lo, b.hi}
                if not dynamic and self.dependent and x != "Nf":
                    points = sorted(anchors)
                    for low, high in zip(points, points[1:]):
                        good = meets(at(ref, x, low))
                        if good == meets(at(ref, x, high)):
                            continue
                        # Only locate a nearby crossing. This does not truncate
                        # the domain, assume global monotonicity or change bounds.
                        for _ in range(12):
                            mid = (low + high) / 2
                            if meets(at(ref, x, mid)) == good:
                                low = mid
                            else:
                                high = mid
                        anchors.add(low if good else high)
                for anchor in sorted(anchors):
                    measure(ref, x, anchor)
                    # Check the transverse slope too: the largest response may
                    # occur at the boundary encountered along the other axis.
                    if len(self.limits) == 2 and not dynamic and anchor not in (ref[x], b.lo, b.hi):
                        other = next(k for k in self.limits if k != x)
                        measure(ref | {x: anchor}, other, ref[other])
        return fallback | preferred

    def evaluate_physical(self, physical, track=True):
        if self.cancel and self.cancel():
            raise InterruptedError("计算已取消。")
        key = tuple(sorted(physical.items()))
        r = self.cached_evaluation(key)
        if track:
            self.attempts += 1
            if r is not None:
                self.archive[key] = r
            else:
                self.rejections += 1
        return r

    def evaluate(self, x):
        return self.evaluate_physical(self.decode(x))

    def feasible(self, r):
        return all(b.accepts(value(r, k)) for k, b in self.constraints.items()) and all(
            value(r, g.key) is not None for g in self.goals
        )

    def residuals(self, r):
        if r is None:
            return 100.0
        penalty = 0.0
        for k, b in self.constraints.items():
            v = value(r, k)
            if not b.accepts(v):
                penalty += 1.0 if v is None else min(100.0, max(1e-10, -b.margin(v)))
        return penalty

    def repair(self, x):
        if not self.pivots:
            return x
        indices = [self.vary.index(k) for k in self.pivots.values()]
        x = np.asarray(x)
        targets = [(k, self.dependent[k]) for k in self.pivots]

        def residual(y):
            z = x.copy()
            z[indices] = y
            p = self.probe(self.decode(z))
            return [(p[k] - b.lo) / b.scale() if k in p and isfinite(p[k]) else 10.0 for k, b in targets]

        if max(abs(r) for r in residual(x[indices])) > 2e-11:
            fit = least_squares(
                residual, x[indices], bounds=(0.0, 1.0), max_nfev=45, gtol=1e-13, ftol=1e-13, xtol=1e-13
            )
            x = x.copy()
            x[indices] = fit.x
        return x

    def initial_points(self, budget, seed):
        n = len(self.vary)
        if not n:
            return [np.empty(0)], "fixed"
        if len(self.grids) == n and prod(g.size for g in self.grids.values()) <= budget:
            pts = [
                self.encode(self.physical_at(values))
                for values in product(*(self.grids[k].sample(budget) for k in self.vary))
            ]
            mode = "grid"
        else:
            count = max(2, int(np.ceil(np.log2(max(4, budget)))))
            sobol = qmc.Sobol(n, scramble=True, seed=seed).random_base2(count)
            midpoint = np.full(n, 0.5)
            nominal = self.encode(
                {k: min(b.hi, max(b.lo, BASE.get(k, (b.lo + b.hi) / 2))) for k, b in self.limits.items()}
            )
            extras = [midpoint, nominal]
            # Probe around a typical design as well as the linear box centre.
            # Log spacing keeps low positive scales represented in wide boxes.
            log_points = sobol[: min(128, len(sobol))].copy()
            for i, b in enumerate(self.limits.values()):
                if b.lo > 0 and b.hi / b.lo > 5:
                    log_points[:, i] = (b.lo * np.exp(log_points[:, i] * np.log(b.hi / b.lo)) - b.lo) / (
                        b.hi - b.lo
                    )
            if self.solver.method == "fit":
                extras.extend(log_points)
                extras.extend(nominal + 0.15 * (sobol[:32] - nominal))
            for i, k in enumerate(self.vary):
                if i >= 32:
                    break
                g = self.grids.get(k)
                if g and k == "Nf" and g.size <= min(64, budget):
                    b = self.limits[k]
                    values = [(v - b.lo) / (b.hi - b.lo) for v in g.sample(budget)]
                else:
                    values = [0.0, 1.0]
                for t in values:
                    row = midpoint.copy()
                    row[i] = t
                    extras.append(row)
                    if k == "Nf":
                        trial = nominal.copy()
                        trial[i] = t
                        extras.append(trial)
            pts = [*extras, *sobol]
            mode = "sobol"
        if self.open_rd:
            j = self.vary.index("Rd")
            sources = pts if mode == "grid" else pts[: max(4, min(24, budget // 4))]
            lifted = {}
            for x in sources:
                branch = x.copy()
                branch[j] = 2.0
                lifted[tuple(branch)] = branch
            pts.extend(lifted.values())
        return pts, mode


def objective_matrix(results, goals):
    """Use a finite ordering surrogate for the open-circuit endpoint."""
    raw = np.asarray(
        [
            [g.cost(value(r, g.key)) if value(r, g.key) is not None else inf for g in goals]
            for r in results
        ],
        dtype=float,
    )
    for col in raw.T:
        finite = col[np.isfinite(col)]
        if len(finite):
            gap = max(float(np.ptp(finite)), float(np.max(np.abs(finite))) * 0.05, 1e-9)
            col[np.isneginf(col)] = float(np.min(finite)) - gap
            col[np.isposinf(col)] = float(np.max(finite)) + gap
        else:
            col[:] = np.sign(col)
    return raw


def recommend(feasible, goals, limit=50):
    # Without user goals, the default comparison is system field noise.
    goals = goals or [Goal("Bs", "min")]
    raw = objective_matrix(feasible, goals)
    ideals = np.array([0.0 if g.mode == "near" else min(raw[:, i]) for i, g in enumerate(goals)])
    gaps = np.maximum(0.0, raw - ideals)
    tolerances = np.asarray([g.tolerance for g in goals])
    scale = np.maximum(np.max(gaps, axis=0), np.maximum(tolerances, 1e-12))
    adjusted = np.maximum(0.0, gaps - tolerances) / scale
    normalized = gaps / scale
    # A worst-goal component keeps a single poor objective from being hidden
    # by many good objectives. Raw distance orders ties inside the tolerance.
    main = 0.5 * (np.max(adjusted, axis=1) + np.mean(adjusted, axis=1))
    exact = 0.5 * (np.max(normalized, axis=1) + np.mean(normalized, axis=1))
    targets = {
        g.key: (
            g.target
            if g.mode == "near"
            else (min if g.mode == "min" else max)(value(r, g.key) for r in feasible)
        )
        for g in goals
    }
    checks = [[g.tolerance_check(value(r, g.key), targets[g.key]) for g in goals] for r in feasible]
    all_within = [all(excess == 0.0 for _, excess in row) for row in checks]
    order = np.lexsort((np.arange(len(raw)), exact, main, np.logical_not(all_within)))
    seen = set()
    unique = []
    for i in order:
        key = tuple(
            round(v, 10 - int(np.floor(np.log10(abs(v))))) if v and isfinite(v) else v
            for k, v in feasible[i].design.items()
            if k in BASE or k in ("L", "Mf")
        )
        if key not in seen:
            seen.add(key)
            unique.append(int(i))
    if len(unique) > limit and len(goals) > 1:
        within = [i for i in unique if all_within[i]]
        if len(within) >= limit:
            unique = within
        chosen = unique[: max(len(within) if len(within) < limit else 0, limit * 7 // 10)]
        # Preserve objective extremes, then fill by spacing across objective space.
        for col in range(len(goals)):
            endpoint = min(unique, key=lambda i: raw[i, col])
            if endpoint not in chosen and len(chosen) < limit:
                chosen.append(endpoint)
        remaining = [i for i in unique if i not in chosen]
        if len(chosen) < limit and remaining:
            points = normalized[remaining]
            distances = np.full(len(points), inf)
            for parent in chosen:
                distances = np.minimum(distances, np.linalg.norm(points - normalized[parent], axis=1))
            for _ in range(min(limit - len(chosen), len(remaining))):
                j = int(np.argmax(distances))
                chosen.append(remaining[j])
                distances = np.minimum(distances, np.linalg.norm(points - points[j], axis=1))
                distances[j] = -1.0
        selected = set(chosen)
        unique = [i for i in unique if i in selected]
    unique = unique[:limit]
    ranking = []
    for i in unique:
        deviations, excesses = zip(*checks[i])
        ranking.append(
            dict(
                score=float(main[i]),
                distance=float(exact[i]),
                baseline=targets,
                within=[extra == 0.0 for extra in excesses],
                deviations=deviations,
                excesses=excesses,
            )
        )
    return [feasible[i] for i in unique], ranking


def chart_specs(samples, best, problem, ranking):
    if not best:
        return []
    goals = problem.goals
    plots = []

    def scatter(x, y, gx=None, gy=None):
        rows = []
        for row in samples:
            a, b = sample_value(row, x), sample_value(row, y)
            if a is not None and b is not None and isfinite(a) and isfinite(b):
                rows.append((a, b, "feasible" if row["feasible"] else "infeasible", None))
        for rank, r in enumerate(best, 1):
            a, b = value(r, x), value(r, y)
            if isfinite(a) and isfinite(b):
                rows.append((a, b, "selected", rank))
        if not rows:
            return
        opts = {}
        for axis, key, g in (("x", x, gx), ("y", y, gy)):
            if g and g.mode == "near":
                opts[f"t{axis}"] = g.target
                opts[f"tol_{axis}"] = g.tolerance
            elif bound := problem.constraints.get(key):
                opts[f"{axis}_bounds"] = [v for v in (bound.lo, bound.hi) if isfinite(v)]
        plots.append(dict(kind="tradeoff", x=x, y=y, rows=rows, **opts))

    pairs = list(combinations(goals, 2)) if len(goals) <= 4 else [(goals[0], g) for g in goals[1:]]
    for a, b in pairs:
        scatter(a.key, b.key, a, b)
    margins = []
    for i, r in enumerate(best, 1):
        for k, b in problem.constraints.items():
            if not b.fixed and (isfinite(b.lo) or isfinite(b.hi)):
                v = value(r, k)
                margins.append((i, k, v, b.lo, b.hi, b.margin(v)))
    if margins:
        plots.append(dict(kind="margins", rows=margins))
    if len(best) > 1:
        plots.append(
            dict(
                kind="ranking",
                rows=[
                    (i, row["score"], row["distance"], all(row["within"]))
                    for i, row in enumerate(ranking, 1)
                ],
            )
        )
    objective = goals[0] if goals else Goal("Bs", "min")
    valid = [
        row for row in samples if (v := sample_value(row, objective.key)) is not None and isfinite(v)
    ]
    axes = [
        k
        for k in problem.vary
        if k != objective.key
        and k not in problem.pivots.values()
        and not (k == "Rd" and any(r.design[k] == inf for r in best))
    ]
    if valid and axes:
        target = rankdata([sample_value(row, objective.key) for row in valid])

        def relevance(k):
            x = rankdata([row["design"][k] for row in valid])
            return abs(np.corrcoef(x, target)[0, 1]) if np.ptp(x) and np.ptp(target) else 0.0

        axes.sort(key=relevance, reverse=True)
        if len(axes) >= 2 and problem.solver.method == "fit":
            x, y = axes[:2]
            base = {k: best[0].design[k] for k in problem.free}
            xy = []
            for k in (x, y):
                b = problem.limits[k]
                xy.append(
                    problem.grids[k].sample(17) if k in problem.grids else np.linspace(b.lo, b.hi, 17)
                )
            if all(len(v) > 1 for v in xy):
                rows = []
                for a, b in product(*xy):
                    p = base | {x: float(a), y: float(b)}
                    r = problem.evaluate_physical(
                        problem.decode(problem.repair(problem.encode(p))), track=False
                    )
                    v = value(r, objective.key) if r is not None else None
                    rows.append((float(a), float(b), v, bool(r is not None and problem.feasible(r))))
                plots.append(
                    dict(
                        kind="slice",
                        x=x,
                        y=y,
                        metric=objective.key,
                        rows=rows,
                        chosen=[base[x], base[y]],
                        chosen_value=value(best[0], objective.key),
                    )
                )
                return plots
        scatter(axes[0], objective.key, gy=objective)
    return plots


def _seek_feasible(problem, scored, budget, progress):
    """Solve interval residuals from distinct starts, then check the actual grid."""
    if (
        problem.review_warning
        or not problem.dependent
        or not problem.vary
        or any(problem.feasible(r) for _, r in scored)
    ):
        return
    if progress:
        progress("正在从不同起点搜索满足约束的设计。")
    active = [j for j, k in enumerate(problem.vary) if k != "Nf"]
    if not active or not scored:
        return
    numerical = problem.solver.method == "langevin"
    starts = sorted(scored, key=lambda pair: problem.residuals(pair[1]))
    # Try the best representative of each integer count and damping branch first.
    representatives = {}
    for pair in starts:
        design = pair[1].design
        representatives.setdefault((design["Nf"], design["Rd"] == inf), pair)
    seeds = list(representatives.values()) + starts[:10]
    dependent = list(problem.dependent.items())
    max_starts = 3 if numerical else min(40, max(16, budget // 4))
    for original, _ in seeds[:max_starts]:
        free = [j for j in active if original[j] <= 1.0]
        if not free:
            continue

        def expand(z):
            x = original.copy()
            x[free] = z
            return x

        def residual(z):
            physical = problem.decode(expand(z), snap=False)
            # Static constraints can be resolved without running the integrator.
            values = problem.probe(physical)
            errors = []
            for key, bound in dependent:
                v = values.get(key)
                if v is None or not isfinite(v):
                    errors.append(0.0 if numerical or bound.accepts(v) else 1.0)
                    continue
                if bound.hi - bound.lo < 0.02 * bound.scale():
                    distance = v - (bound.lo + bound.hi) / 2
                else:
                    distance = v - min(bound.hi, max(bound.lo, v))
                errors.append(distance / bound.scale())
            return errors

        fit = least_squares(
            residual, original[free], bounds=(0.0, 1.0), max_nfev=60, ftol=1e-11, xtol=1e-11, gtol=1e-12
        )
        x = problem.repair(expand(fit.x))
        r = problem.evaluate(x)
        if r is not None:
            scored.append((x, r))
            if problem.feasible(r):
                return
        if numerical:
            continue
        # Continuous roots often land between adjacent fabrication grid points.
        for j in free:
            key = problem.vary[j]
            if key not in problem.grids:
                continue
            b = problem.limits[key]
            for sign in (-1, 1):
                trial = x.copy()
                trial[j] = np.clip(x[j] + sign * problem.grids[key].step / (b.hi - b.lo), 0.0, 1.0)
                trial = problem.repair(trial)
                r = problem.evaluate(trial)
                if r is not None:
                    scored.append((trial, r))
                    if problem.feasible(r):
                        return


def _extend_search(problem, budget, seed, progress):
    """Resample narrow feasible regions and collect distinct comparison points."""
    if not problem.vary or any(problem.feasible(r) for r in problem.archive.values()):
        return
    if progress:
        progress("正在补充搜索，核对邻近设计和未满足的约束。")
    numeric = problem.solver.method == "langevin"
    count = 128 if numeric else min(2048, max(256, budget * 2))
    ranked = sorted(problem.archive.values(), key=problem.residuals)[:8]
    sampler = qmc.Sobol(len(problem.vary), scramble=True, seed=seed + 1)
    for j, z in enumerate(sampler.random_base2(int(ceil(np.log2(count))))):
        if ranked and j % 3:
            parent = problem.encode(ranked[j % len(ranked)].design)
            point = np.clip(parent + (z - 0.5) * (0.15 if j % 3 == 1 else 0.02), 0.0, 1.0)
            point[np.isposinf(parent)] = 2.0
        else:
            point = z
        result = problem.evaluate(problem.repair(point))
        if result is not None and problem.feasible(result):
            return
        if numeric and len(problem.archive) >= 50:
            break


def _closest(problem, results):
    """Rank by hard-constraint violation first, then by objective quality."""
    usable = [
        r
        for r in results
        if all(value(r, k) is not None for k in problem.constraints)
        and all(value(r, g.key) is not None for g in problem.goals)
    ]
    if not usable:
        return [], []
    ordered = sorted(usable, key=problem.residuals)
    pool = ordered[:200]
    # Apply the same objective comparison and duplicate removal to reference designs.
    designs, ranks = recommend(pool, problem.goals, limit=len(pool))
    pairs = sorted(zip(designs, ranks), key=lambda pair: problem.residuals(pair[0]))[:50]
    for design, row in pairs:
        row["violation"] = problem.residuals(design)
    return [r for r, _ in pairs], [row for _, row in pairs]


def _refine(problem, scored, budget, seed, progress):
    if progress:
        progress("正在核查邻近网格与不同目标的取舍。")
    active = [
        i
        for i, k in enumerate(problem.vary)
        if k not in problem.pivots.values() and not (k == "Rd" and problem.open_rd)
    ]
    if not active:
        return
    goals = problem.goals
    if not goals and any(problem.feasible(r) for _, r in scored):
        return
    costs = objective_matrix([r for _, r in scored], goals)
    low = np.min(costs, axis=0)
    span = np.maximum(np.ptp(costs, axis=0), np.maximum(abs(low) * 1e-5, 1e-10))
    tolerance = np.array([g.tolerance for g in goals])
    weights = [np.ones(len(goals))]
    if len(goals) > 1:
        for i in np.linspace(0, len(goals) - 1, min(8, len(goals)), dtype=int):
            weight = np.full(len(goals), 0.035)
            weight[i] = 1.0
            weights.append(weight)
        weights.extend(np.random.default_rng(seed).dirichlet(np.ones(len(goals)), 4))
    max_evals = max(72, min(280, budget // 2))
    for weight in weights:

        def merit(r):
            penalty = 80 * problem.residuals(r)
            if r is None or not goals:
                return penalty
            current = np.array(
                [g.cost(value(r, g.key)) if value(r, g.key) is not None else inf for g in goals]
            )
            current = np.nan_to_num(current, posinf=1e8, neginf=-1e8)
            regret = (current - low) / span
            excess = (current - low - tolerance) / span
            for i, g in enumerate(goals):
                if g.mode == "near":
                    excess[i] = max(0.0, current[i] - g.tolerance) / span[i]
            return float(penalty + np.max(weight * excess) + 0.04 * np.sum(weight * regret))

        starts = sorted(scored, key=lambda pair: merit(pair[1]))[: 3 if len(weights) == 1 else 2]
        for original, _ in starts:

            def eval_at(x):
                repaired = problem.repair(x)
                return merit(problem.evaluate(repaired))

            def objective(z):
                x = original.copy()
                x[active] = z
                return eval_at(x)

            # For a lattice the line search sees a staircase. Probe adjacent
            # grid points as well as using a bounded coarse search.
            result = minimize(
                objective,
                original[active],
                method="Powell",
                bounds=[(0, 1)] * len(active),
                options={"maxfev": max_evals, "xtol": 0.0003},
            )
            x = original.copy()
            x[active] = result.x
            best = eval_at(x)
            for i in active:
                k = problem.vary[i]
                if k not in problem.grids:
                    continue
                b = problem.limits[k]
                delta = problem.grids[k].step / (b.hi - b.lo)
                for direction in (-1, 1):
                    z = x.copy()
                    z[i] = np.clip(z[i] + direction * delta, 0, 1)
                    rank = eval_at(z)
                    if rank < best:
                        x, best = z, rank

    # A constraint can require a joint move that neither axial step can reach.
    # Keep the extra work bounded to small neighborhoods of the best feasible point.
    if (
        len(goals) == 1
        and len(problem.vary) == 2
        and not problem.pivots
        and not problem.open_rd
        and all(k in problem.grids for k in problem.vary)
    ):
        cost = lambda r: goals[0].cost(value(r, goals[0].key))
        winner = min((r for r in problem.archive.values() if problem.feasible(r)), key=cost, default=None)
        if winner is None:
            return
        for _ in range(4):
            axes = []
            for key in problem.vary:
                grid = problem.grids[key]
                center = round((winner.design[key] - grid.origin) / grid.step)
                axes.append(
                    [
                        grid.at(i)
                        for i in range(max(grid.first, center - 2), min(grid.last, center + 2) + 1)
                    ]
                )
            old = winner
            for pair in product(*axes):
                r = problem.evaluate_physical(problem.physical_at(pair))
                if r is not None and problem.feasible(r) and cost(r) < cost(winner):
                    winner = r
            if old is winner:
                break


@dataclass
class OptimizationPlan:
    problem: Problem
    ranges: dict
    budget: int
    seed: int
    settings: dict

    def review_rows(self):
        problem = self.problem
        goals = {g.key: g for g in problem.goals}
        for key, parameter in PARAMETERS.items():
            bound = problem.constraints.get(key)
            goal = goals.get(key)
            if bound is not None:
                requested = interval_text((bound.lo, bound.hi))
            elif goal is not None:
                requested = {"min": "尽量小", "max": "尽量大", "near": f"接近 {goal.target}"}[goal.mode]
            else:
                requested = "任意" if key in problem.unrestricted or key in OUTPUT else "—"
            if key in problem.unavailable:
                domain = "当前设置无输出"
                kind = "模型输出范围"
            elif key in problem.fixed:
                domain = interval_text((problem.fixed[key],) * 2)
                kind = "固定值"
            elif key in problem.grids:
                grid = problem.grids[key]
                domain = interval_text((grid.at(grid.first), grid.at(grid.last)))
                source, _ = problem.step_sources.get(key, (None, None))
                note = "自身" if source == key else PARAMETERS[source].symbol if source else "默认"
                if key == "Nf" and source and source != key:
                    note += "，整数步长"
                kind = f"步长 {grid.step:.12g}（{note}）"
            elif key in problem.limits:
                b = problem.limits[key]
                domain = interval_text((b.lo, b.hi))
                kind = "等式反算" if key in problem.pivots.values() else "连续范围"
            elif key in self.ranges:
                domain = interval_text(self.ranges[key])
                kind = "按公域约束逐点核查" if bound is not None else "关联估计，逐点计算"
            else:
                domain = "逐点计算"
                kind = "运行前暂无解析区间"
            if key == "Rd" and problem.open_rd:
                domain += " 或 inf"
            yield (key, parameter.label, parameter.symbol, parameter.unit, requested, domain, kind)


def optimize(
    constraints,
    goals,
    cfg,
    solver,
    *,
    budget=512,
    seed=2026,
    progress=None,
    cancel=None,
    free_unset=False,
    precision=None,
    keep_steps=False,
):
    """Prepare and search a bounded domain. Older gt/lt goal calls remain supported."""
    plan = prepare_optimization(
        constraints,
        goals,
        cfg,
        solver,
        budget=budget,
        seed=seed,
        progress=progress,
        cancel=cancel,
        free_unset=free_unset,
        precision=precision,
        keep_steps=keep_steps,
    )
    return plan if isinstance(plan, SearchResult) else run_optimization(plan, progress=progress)


def _reference_plan(problem, reason, keys, budget, seed, settings, precision, free_unset):
    """Show any enlargement before searching. Score every original requirement."""
    original = problem.constraints
    independent = {k: b for k, b in original.items() if k in problem.free}
    # Keep the user design ranges first. If those are physically incompatible,
    # let just the implicated coordinates vary in their documented envelopes.
    choices = [set(), set(keys).intersection(independent)]
    if not choices[-1]:
        choices.pop()
    for release in choices:
        bounds = independent.copy()
        for key in release:
            low, high = DEFAULT_ENVELOPES[key]
            bounds[key] = Bound(low, high, step=independent[key].step if problem.keep_steps else None)
        try:
            fallback = Problem(
                bounds, problem.goals, problem.cfg, problem.solver, problem.cancel, free_unset=free_unset
            )
            fallback.keep_steps = problem.keep_steps
            relaxed, remaining = fallback.preview()
            if remaining:
                continue
            fallback.prepare(relaxed, precision)
            relaxed, remaining = fallback.preview()
            if remaining:
                continue
        except (ValueError, ArithmeticError):
            continue
        fallback.review_warning = reason
        if release:
            names = "、".join(DESIGN[k].symbol for k in sorted(release))
            fallback.review_warning += f"\n仅供参考的搜索将放宽 {names}，请核对下表中的实际范围。"
        fallback.constraints = original
        fallback.dependent = problem.dependent
        settings["domain_conflict"] = fallback.review_warning
        return OptimizationPlan(fallback, relaxed, budget, seed, settings)
    return SearchResult(
        "infeasible",
        reason + "\n可用模型范围内没有可计算的参考点。",
        [],
        original,
        problem.goals,
        settings,
        limits=problem.limits,
    )


def prepare_optimization(
    constraints,
    goals,
    cfg,
    solver,
    *,
    budget=512,
    seed=2026,
    progress=None,
    cancel=None,
    free_unset=False,
    precision=None,
    keep_steps=False,
):
    """Build the exact search grid for review before drawing or refining any samples."""
    if not isinstance(budget, int) or budget < 1:
        raise ValueError("搜索预算应为正整数。")
    constraints = dict(constraints)
    run_settings = {
        **asdict(cfg),
        **{f"solver_{k}": v for k, v in asdict(solver).items()},
        "requested_budget": budget,
        "seed": seed,
        "free_unset": free_unset,
        "device": "DirectlyCoupled",
        "keep_steps": keep_steps,
        "precision": precision,
    }
    run_settings["step_policy"] = "保持独立量指定步长" if keep_steps else "直接关系解析折算，复合量同点割线估算"
    active = []
    for g in goals:
        if g.key not in PARAMETERS or g.mode not in {"ignore", "min", "max", "near", "lt", "gt"}:
            raise ValueError("未识别的优化目标。")
        if g.mode == "ignore":
            continue
        if g.mode in {"near", "lt", "gt"} and (g.target is None or g.target != g.target):
            raise ValueError(f"{PARAMETERS[g.key].symbol} 缺少有效目标值。")
        if g.mode in {"lt", "gt"}:
            if g.key in constraints:
                raise ValueError(f"{PARAMETERS[g.key].symbol} 的旧式阈值与区间重复。")
            if g.mode == "gt" and g.target == inf or g.mode == "lt" and g.target == -inf:
                return SearchResult("infeasible", "无解。严格阈值没有有限解。", [], constraints, active, run_settings)
            constraints[g.key] = (
                Bound(lo=g.target, strict_lo=True)
                if g.mode == "gt"
                else Bound(hi=g.target, strict_hi=True)
            )
            continue
        if (
            not (isfinite(g.tolerance) and g.tolerance >= 0.0)
            or g.mode == "near"
            and not isfinite(g.target)
        ):
            raise ValueError(f"{PARAMETERS[g.key].symbol} 的目标值须有限，容差须有限且非负。")
        active.append(g)
    if overlap := {g.key for g in active} & constraints.keys():
        raise ValueError("同一参数只能选一个角色：" + "、".join(PARAMETERS[k].symbol for k in sorted(overlap)))
    if (set(constraints) - PARAMETERS.keys()) or len({g.key for g in active}) != len(active):
        raise ValueError("存在未知约束或重复目标。")
    problem = Problem(constraints, active, cfg, solver, cancel, free_unset=free_unset)
    if any(
        (
            cfg.full_plane,
            cfg.override_L,
            cfg.override_Mf,
            cfg.area_mm2,
            cfg.ground_slit_ph,
            cfg.lp_ph,
            cfg.lw_ph,
            cfg.ap_mm2,
            cfg.aw_mm2,
            cfg.mutual_ph,
            cfg.mfp_ph,
        )
    ):
        if set(problem.limits).intersection({"d", "D", "dp", "Dp", "a", "Nf", "wf", "sf", "gap", "h"}):
            run_settings["external_note"] = "几何变化时外部覆盖值不会自动重提取，请按候选版图独立复核。"
    if not cfg.ground_slit_ph and not cfg.full_plane:
        run_settings["slit_note"] = "有限缝修正按 d/w ∈ [2/19,10]，a/w ∈ [1/27,0.4] 限幅，外端闭合桥宽假定 a/2。超出时建议提取复核。"
    problem.keep_steps = keep_steps
    from . import __version__

    run_settings.update(
        keep_steps=keep_steps, precision=precision, device="DirectlyCoupled", version=__version__
    )
    ranges, conflicts = problem.preview()
    inputs = {key: (bound.lo, bound.hi) for key, bound in constraints.items()}

    def alternatives(conflicts):
        keys = set().union(*(conflict.inputs for conflict in conflicts.values()))
        return _reference_plan(
            problem,
            conflict_text(conflicts, inputs),
            keys,
            budget,
            seed,
            run_settings,
            precision,
            free_unset,
        )

    if conflicts:
        return alternatives(conflicts)
    if progress:
        progress("正在折算关联步长并生成搜索网格。")
    try:
        problem.prepare(ranges, precision)
    except ValueError as exc:
        if problem.dependent:
            return _reference_plan(
                problem, str(exc), (), budget, seed, run_settings, precision, free_unset
            )
        return SearchResult(
            "infeasible",
            "无解。" + str(exc),
            [],
            constraints,
            active,
            run_settings,
            limits=problem.limits,
            grids=problem.grids,
            pivots=problem.pivots,
            step_sources=problem.step_sources,
        )
    if cancel and cancel():
        raise InterruptedError("计算已取消。")
    effective, conflicts = problem.preview()
    if conflicts:
        return alternatives(conflicts)
    return OptimizationPlan(problem, effective, budget, seed, run_settings)


def run_optimization(plan, *, progress=None):
    problem = plan.problem
    cfg, solver, cancel = problem.cfg, problem.solver, problem.cancel
    constraints, active = problem.constraints, problem.goals
    budget, seed = plan.budget, plan.seed
    seq, mode = problem.initial_points(budget, seed)
    scored = []
    for i, x in enumerate(seq):
        if cancel and cancel():
            raise InterruptedError("计算已取消。")
        x = problem.repair(x)
        r = problem.evaluate(x)
        if r is not None:
            scored.append((x, r))
        if progress and i % max(1, len(seq) // 35) == 0:
            progress(f"已评估 {i+1}/{len(seq)} 个初始设计，计算有效 {len(scored)} 个。")
    if mode == "sobol":
        _seek_feasible(problem, scored, budget, progress)
    if scored and mode == "sobol" and solver.method == "fit":
        _refine(problem, scored, budget, seed, progress)
    if mode == "sobol":
        _extend_search(problem, budget, seed, progress)
    found, samples = [], []
    for r in problem.archive.values():
        feasible = problem.feasible(r)
        samples.append(dict(design=r.design, values=r.values, feasible=feasible))
        if feasible:
            found.append(r)
    settings = dict(
        plan.settings,
        search_method=mode,
        initial_points=len(seq),
        attempts=problem.attempts,
        invalid_attempts=problem.rejections,
        evaluated=len(samples),
        feasible=len(found),
        model=solver.method,
        first_model_error=problem.error_example,
    )
    kwargs = dict(
        limits=problem.limits,
        grids=problem.grids,
        pivots=problem.pivots,
        step_sources=problem.step_sources,
    )
    if not found:
        status = "infeasible" if problem.review_warning or mode in ("grid", "fixed") else "not_found"
        message = "无解。当前固定条件或已枚举网格没有可行设计。" if status == "infeasible" else "在所列搜索边界与计算预算内未找到可行设计。"
        if problem.review_warning:
            message = "关联约束没有公共域。"
        shown, ranking = _closest(problem, problem.archive.values())
        if shown:
            message += f"以下 {len(shown)} 个为未通过约束的参考设计，按约束违反程度排序。"
        else:
            message += "没有可计算的参考设计。" + problem.error_example
        plots = chart_specs(samples, shown, problem, ranking)
        for plot in plots:
            plot["reference"] = True
        return SearchResult(
            status,
            message,
            shown,
            constraints,
            active,
            settings,
            samples,
            plots,
            ranking=ranking,
            **kwargs,
        )
    shown, ranking = recommend(found, active)
    if solver.method != "fit":
        # Search uses the same integration settings with traces omitted.
        # Attach a full record only for the leading design to bound latency.
        physical = {k: shown[0].design[k] for k in problem.free}
        shown[0] = evaluate(physical, cfg, solver, cancel=cancel)
    charts = chart_specs(samples, shown, problem, ranking)
    message = f"{len(found)} 个设计通过约束，显示 {len(shown)} 个。"
    if active:
        shown_within = sum(all(row["within"]) for row in ranking)
        notice = f"显示的候选中有 {shown_within} 个的所有目标均在容差内。" if shown_within else "本次搜索未找到所有目标同时在容差内的候选。"
        message = notice + message
    else:
        message += "按系统磁场白噪声排序。"
    return SearchResult(
        "feasible",
        message,
        shown,
        constraints,
        active,
        settings,
        samples,
        charts,
        ranking=ranking,
        **kwargs,
    )
