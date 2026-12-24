"""Explicit discrete search with exact small-grid results and replayable sampling."""
from dataclasses import dataclass, asdict, field
from collections import Counter
from .ranking import Grid, Goal, recommend
from .parameters import SIGNED, NONNEG
from .linkage import options, solve, LINKED, close
from .model import result_inputs
from math import floor, ceil, log2
from itertools import product
from math import prod, isfinite, isclose, ceil, inf
import random
from .parameters import Config, BASE, SPEC, INTEGER, independent_inputs
from .model import Solver, evaluate

from .network import resolve


@dataclass
class Candidate:
    result: object
    checks: dict
    passed: bool
    violation: float
    rank: dict

    def inputs(self):
        return result_inputs(self.result)


@dataclass
class SearchResult:
    status: str
    candidates: list
    request: dict
    grids: dict
    total: int | None
    tried: int
    feasible: int
    failures: dict
    exhaustive: bool
    samples: list[dict] = field(default_factory=list)

    @property
    def best(self):
        return self.candidates[0] if self.status == "feasible" else None


def values(r):
    return r.design | r.values


def checks(v, bounds):
    out = {}
    error = 0.0
    for key, (a, b) in bounds.items():
        x = v.get(key)
        if x is None or not isfinite(x):
            out[key] = False
            error += 1e6
            continue
        dist = max([0] + [t for t in (a - x if a != None else 0, x - b if b != None else 0)])
        edge = a if a is not None and x < a else b
        scale = max(1e-14, abs(x), abs(edge or 0))
        ok = dist <= scale * 5e-11
        out[key] = ok
        if not ok:
            error += dist / scale
    return out, error


# Exploration windows for open bounds, never manufacturing specifications.
ENVELOPES = dict(
    T=(3.8, 4.5),
    d=(5, 500),
    D=(30, 3000),
    a=(0.25, 20),
    Lj=(0, 100),
    dp=(10, 20000),
    Dp=(20, 25000),
    Ladd=(0, 2000),
    Nf=(1, 25),
    wf=(0.5, 20),
    sf=(0.5, 20),
    gap=(0, 30),
    reserve=(0, 30),
    h=(50, 2000),
    er=(1, 15),
    fringe=(1, 1.6),
    jx=(0.2, 5),
    jy=(0.2, 5),
    Jc=(50, 10000),
    cs=(5, 150),
    R=(0.5, 100),
    Rd=(0.5, 300),
    en=(0, 5),
    **{"in": (0, 100)},
    Vadc=(0.01, 1e6),
    Vmax=(0.01, 20),
    Rf=(1, 1e6),
)
ENVELOPES.update(
    Ni=(1, 300),
    Nc=(1, 120),
    nPath=(1, 32),
    Lp=(0.01, 1e5),
    Ap=(0.001, 1e4),
    kSus=(-0.99, 0.99),
    derate=(0.01, 1),
    Llead=(0, 1000),
    LiAdd=(0, 1000),
)
FIELD = set("A Asigned At Ap B Bs BF BmaxA BmaxT BminA BminT Badc Iload".split())


def domain(k, a, b):
    ref = abs(BASE[k] or 1)
    lo, hi = ENVELOPES.get(
        k,
        (-1000, 1000)
        if k in SIGNED
        else (0 if k in NONNEG else 0.1 * ref, max(4 * ref, 100 if not BASE[k] else 0)),
    )
    if a is None and b is not None and b <= lo:
        lo = min(0, b - abs(b)) if k in SIGNED else b / 10
    if b is None and a is not None and a >= hi:
        hi = max(a * 2, a + 1)
    lo = lo if a is None else a
    hi = hi if b is None else b
    if k in INTEGER:
        lo = max(1, ceil(lo))
        hi = min(floor(hi), 32 if k == "nPath" else 100000)
    if not isfinite(lo) or not isfinite(hi) or hi < lo:
        raise ValueError("无有效区间 " + k)
    return lo, hi


def narrow(ranges, base, bounds):
    """Contract affine and positive product constraints, retaining each grid's original anchor."""
    boxes = {k: list(v) for k, v in ranges.items()}

    def ends(k):
        return boxes.get(k, (base[k], base[k]))

    def cut(k, a, b):
        if k in boxes:
            l, h = boxes[k]
            l = max(l, a)
            h = min(h, b)
            if l <= h:
                boxes[k] = [l, h]

    for _ in range(4):
        for k, (a, b) in bounds.items():
            a = -inf if a is None else a
            b = inf if b is None else b
            if k in boxes:
                cut(k, a, b)
            if k in ("wp", "wpick"):
                outer, inner = LINKED[k]
                if outer not in base:
                    continue
                cut(outer, ends(inner)[0] + 2 * a, ends(inner)[1] + 2 * b)
                cut(inner, ends(outer)[0] - 2 * b, ends(outer)[1] - 2 * a)
            if k == "Rhalf":
                cut("R", 2 * a, 2 * b)
            if k in ("I0", "Ic2", "C"):
                keys = ["jx", "jy", "cs" if k == "C" else "Jc"]
                f = {"I0": 0.01, "Ic2": 0.02, "C": 1}[k]
                if k == "C":
                    a -= ends("Cadd")[1]
                    b -= ends("Cadd")[0]
                for x in keys:
                    lo, hi = [f * prod(ends(q)[j] for q in keys if q != x) for j in (0, 1)]
                    if lo > 0:
                        cut(x, a / hi, b / lo)
    return boxes


def optimize(
    fixed=None,
    ranges=None,
    constraints=None,
    objectives=None,
    *,
    config=Config(),
    solver=Solver(),
    budget=512,
    seed=2026,
    keep_steps=False,
    precision=None,
    pivots=None,
    limit=50,
    progress=None,
    cancel=None,
    preview_only=False,
    free_unset=False,
):
    """Display-unit bounds may be one-sided. None step means continuous except for integer counts."""
    if isinstance(config, dict):
        config = Config(**config)
    if isinstance(solver, dict):
        solver = Solver(**solver)
    fixed = dict(fixed or {})
    ranges = dict(ranges or {})
    bounds = dict(constraints or {})
    pivots = dict(pivots or {})
    precision = dict(precision or {})
    active = independent_inputs(config)
    if set(fixed) & set(ranges):
        raise ValueError("同一输入不能同时固定和搜索")
    if (set(fixed) | set(ranges)) - set(active):
        raise ValueError("使用了未知或未启用的输入")
    if (set(precision) | set(bounds)) - set(SPEC):
        raise ValueError("未知约束或精度")
    if any(not isinstance(x, int) or x < 1 for x in (budget, limit)):
        raise ValueError("预算和展示数须为正整数")
    if any(not isfinite(x) or x <= 0 for x in precision.values()):
        raise ValueError("精度须为有限正数")
    for k in active:
        if k not in ranges and k not in fixed:
            if free_unset and k not in ("Lp", "Ap") and not (k == "Rd" and solver.method == "fit"):
                ranges[k] = (None, None, None)
            else:
                fixed[k] = BASE[k]
    for k, (a, b, step) in list(ranges.items()):
        if k in INTEGER and any(t is not None and not float(t).is_integer() for t in (a, b)):
            raise ValueError("匝数或个数上下界须为整数 " + k)
        if step is not None and (not isfinite(step) or step <= 0 or k in INTEGER and int(step) != step):
            raise ValueError("步长须为正，匝数步长须为整数 " + k)
        if a is not None and a == b:
            fixed[k] = a
            del ranges[k]
    for k, x in fixed.items():
        if x is None and k in ("Lp", "Ap"):
            continue
        if x is None:
            raise ValueError("缺少固定值 " + k)
        fixed[k] = float(x)
        if not isfinite(fixed[k]) and not (k == "Rd" and fixed[k] == inf):
            raise ValueError("固定值非有限 " + k)
        if k in INTEGER and not fixed[k].is_integer():
            raise ValueError("须为整数 " + k)
    if solver.method == "fit" and fixed.get("Rd") != inf:
        raise ValueError("有限 Rd 请切换 Langevin")
    no_area = config.pickup == "external" and "Ap" in fixed and fixed["Ap"] is None
    goals = []
    for k, way, *rest in objectives or [(("Fs" if no_area else "Bs"), "min")]:
        tol = rest[0] if rest else 0
        if (
            k not in SPEC
            or way not in ("min", "max", "near")
            or (len(rest) != 2 if way == "near" else len(rest) > 1)
            or not all(isfinite(t) for t in rest)
            or tol < 0
        ):
            raise ValueError("请检查目标、方向和容差 " + k)
        goals.append((k, way, tol, *rest[1:]))
    if no_area and FIELD.intersection(set(bounds) | {g[0] for g in goals}):
        raise ValueError("磁场目标或约束需要外接 Ap。请填写有效面积，或取消场量约束并改用 Fs 等目标。")
    for k, (a, b) in bounds.items():
        if (
            a is b is None
            or any(x is not None and not isfinite(x) for x in (a, b))
            or a is not None
            and b is not None
            and b < a
        ):
            raise ValueError("无效约束 " + k)
    targets = {k: a for k, (a, b) in bounds.items() if a == b}
    for k, x in pivots.items():
        if k not in targets or x not in ranges or x not in options(k, config):
            raise ValueError("无效等式反算 " + k)
    if len(set(pivots.values())) != len(pivots):
        raise ValueError("反算量重复")
    for k in LINKED:
        if k not in targets or k in pivots or k in active:
            continue
        choices = [x for x in options(k, config) if x in ranges and x not in pivots.values()]
        if choices:
            pivots[k] = choices[0]
    domains = {k: domain(k, a, b) for k, (a, b, _) in ranges.items()}
    base = fixed.copy()
    for k, (a, b) in domains.items():
        ref = BASE[k]
        base[k] = min(b, max(a, ref)) if ref is not None and isfinite(ref) else (a + b) / 2
    boxes = narrow(domains, base, bounds)

    def compute(d):
        if cancel and cancel():
            raise InterruptedError("搜索取消")
        return evaluate(d, config, solver, include_series=False, cancel=cancel)

    def repair(d):
        return solve(d, config, targets, pivots, compute) if pivots else d

    increments = precision.copy()
    for k, _, tol, *_ in goals:
        if tol:
            increments[k] = min(increments.get(k, inf), tol)

    def slopes(k, lo, hi):
        out = {k: 1}
        if not increments.keys() - {k}:
            return out
        points = []
        for x in dict.fromkeys((lo, base[k], hi, (lo + hi) / 2)):
            if k in INTEGER:
                x = round(x)
            try:
                d = repair(base | {k: x})
                v = resolve(d, config)[0]
                if increments.keys() - v.keys():
                    try:
                        v = values(compute(d))
                    except (ValueError, ArithmeticError):
                        pass
                points.append((x, v))
            except (ValueError, ArithmeticError):
                continue
        points.sort(key=lambda pair: pair[0])
        for (x, u), (y, v) in zip(points, points[1:]):
            if x == y:
                continue
            for q in increments:
                a, b = u.get(q), v.get(q)
                if a is not None and b is not None and a != b and isfinite(a - b):
                    out[q] = max(out.get(q, 0), abs((a - b) / (y - x)))
        return out

    grids = {}
    axes = {}
    continuous = False
    for k, (a, b, step) in ranges.items():
        low, high = domains[k]
        lo, hi = boxes[k]
        pivot = k in pivots.values()
        source = "指定" if step else "自由搜索"
        if a is None or b is None:
            source += " · 含自动边界"
        actual = step if step else 1 if k in INTEGER else None
        if pivot:
            source = "等式反算 " + next(q for q, x in pivots.items() if x == k) + " · 仅检查范围"
            actual = None
        elif not keep_steps and increments and actual:
            for q, slope in slopes(k, low, high).items():
                if q not in increments:
                    continue
                suggested = float(f"{increments[q]/slope:.13g}")
                if k in INTEGER:
                    suggested = max(1, floor(suggested))
                if suggested < actual:
                    actual = suggested
                    source = "精度折算 " + q
        count = None
        if not pivot:
            if actual is not None:
                grid = Grid(low, actual, lo, hi)
                if not grid.size:
                    grid = Grid(low, actual, low, high)
                    source += " · 缩窄后无格点，检查原网格"
                if (
                    grid.size > 10**14
                    or grid.size > 1
                    and grid.at(grid.first) == grid.at(grid.first + 1)
                ):
                    raise ValueError("步长过小 " + k)
                axes[k] = grid
                count = grid.size
                lo, hi = grid.at(grid.first), grid.at(grid.last)
            elif lo == hi:
                base[k] = lo
                count = 1
            else:
                axes[k] = None
                continuous = True
        grids[k] = dict(
            min=lo, max=hi, step=step, actual=actual, source=source, pivot=pivot, count=count, origin=low
        )
    total = None if continuous else prod(grid.size for grid in axes.values())
    request = dict(
        fixed=fixed,
        ranges=ranges,
        config=asdict(config),
        solver=asdict(solver),
        objectives=goals,
        constraints=bounds,
        budget=budget,
        seed=seed,
        precision=precision,
        keep_steps=keep_steps,
        pivots=pivots,
        limit=limit,
        free_unset=free_unset,
    )
    if preview_only:
        return request, grids, total

    rng = random.Random(seed)
    exhaustive = total is not None and total <= budget
    size = total if exhaustive else budget
    feasible = []
    refs = []
    failures = Counter()
    criteria = [Goal(k, way, rest[0] if rest else None, tol) for k, way, tol, *rest in goals]

    def points():
        if exhaustive:
            for ids in product(*(range(g.first, g.last + 1) for g in axes.values())):
                yield {k: g.at(i) for (k, g), i in zip(axes.items(), ids)}
            return
        from scipy.stats import qmc

        engine = qmc.Sobol(len(axes), seed=seed)
        seen = set()

        def snap(k, x):
            g = axes[k]
            return g.snap(x) if g else max(grids[k]["min"], min(grids[k]["max"], x))

        def initial():
            yield [base[k] for k in axes]
            for t in (0, 1, 0.5):
                yield [grids[k]["min"] + (grids[k]["max"] - grids[k]["min"]) * t for k in axes]
            for row in engine.random_base2(ceil(log2(max(2, budget)))):
                p = []
                for k, t in zip(axes, row):
                    a, b = grids[k]["min"], grids[k]["max"]
                    p.append(a * (b / a) ** t if a > 0 and b / a > 100 else a + (b - a) * t)
                yield p

        def trials():
            for p in initial():
                if len(seen) >= 0.65 * budget and (feasible or refs):
                    rng_goal = rng.choice(criteria)
                    best = (
                        min(feasible, key=lambda c: rng_goal.cost(values(c.result)[rng_goal.key]))
                        if feasible
                        else refs[0]
                    )
                    trial = [best.result.design[k] for k in axes]
                    j = rng.randrange(len(axes))
                    k = list(axes)[j]
                    trial[j] += rng.choice((-1, 1)) * (
                        grids[k]["actual"] or 0.01 * (grids[k]["max"] - grids[k]["min"])
                    )
                    yield trial
                yield p
            for _ in range(max(100, budget * 20)):
                yield [
                    g.at(rng.randint(g.first, g.last))
                    if g
                    else rng.uniform(grids[k]["min"], grids[k]["max"])
                    for k, g in axes.items()
                ]

        for p in trials():
            if len(seen) >= budget:
                break
            point = tuple(snap(k, x) for k, x in zip(axes, p))
            if point in seen:
                continue
            seen.add(point)
            yield dict(zip(axes, point))

    # Keep every trial, independently of the display limit and ranking.
    samples = []
    tried = 0
    for tried, point in enumerate(points(), 1):
        item, row = assess_trial(base | point, request, grids, compute, domains)
        samples.append(row)
        if item is None:
            failures[row["reason"]] += 1
        elif item.passed:
            feasible.append(item)
        else:
            refs.append(item)
            refs.sort(key=lambda item: item.violation)
            del refs[limit:]
        if progress and (tried % max(1, size // 100) == 0 or tried == size):
            progress(tried, size, len(feasible))
    chosen = refs
    if feasible:
        lookup = {id(c.result): c for c in feasible}
        shown, ranks = recommend([c.result for c in feasible], criteria, limit)
        chosen = [lookup[id(r)] for r in shown]
        for c, rank in zip(chosen, ranks):
            c.rank = rank
    status = "feasible" if feasible else "infeasible" if exhaustive else "not_found"
    return SearchResult(
        status, chosen, request, grids, total, tried, len(feasible), dict(failures), exhaustive, samples
    )


def assess_trial(inputs, request, grids, compute, domains):
    """Identical equality repair and bounds for optimization and optional display slices."""
    bounds = request["constraints"]
    pivots = request["pivots"]
    goals = [g[0] for g in request["objectives"]]
    tracked = dict.fromkeys([*grids, *goals, *bounds, "Bs", "Fs", "Vphi", "BmaxA"])
    try:
        d = inputs
        if pivots:
            config = Config(**request["config"])
            d = solve(inputs, config, {k: bounds[k][0] for k in pivots}, pivots, compute)
            for x in pivots.values():
                if not checks(d, {x: domains[x]})[0][x]:
                    raise ValueError("反算超界 " + x)
        r = compute(d)
        v = values(r)
        passed, loss = checks(v, bounds)
        for k in goals:
            if v.get(k) is None or not isfinite(v[k]) and k != "Rd":
                raise ValueError("目标缺失 " + k)
        item = Candidate(r, passed, all(passed.values()), loss, {})
        return item, dict(ok=item.passed, reason="", **{k: v.get(k) for k in tracked})
    except (ValueError, ArithmeticError) as exc:
        return None, dict(
            ok=None,
            reason=str(exc),
            **{k: inputs[k] if k in grids and not grids[k]["pivot"] else None for k in tracked},
        )
