"""Live simulation linkage. Only locked entries constrain the hard domain."""
from dataclasses import dataclass, field
from math import ceil, floor, inf, isfinite, isnan

from .fll import FLL_DEFAULTS
from .optimize import Bound
from .parameters import BASE, DESIGN, independent_inputs, positive_key, resolve
from .precision import conflict_text, infer_ranges

# Keep a fabrication preset where possible. For example, changing I0 can
# update Jc while preserving the selected junction dimensions and temperature.
PREFERRED_ORDER = (
    "T",
    "d",
    "D",
    "a",
    "Lj",
    "dp",
    "Dp",
    "Ladd",
    "Nf",
    "wf",
    "sf",
    "gap",
    "reserve",
    "h",
    "er",
    "fringe",
    "jw",
    "jl",
    "cs",
    "R",
    "Rd",
    "en",
    "in",
    "Jc",
    "L",
    "Mf",
    *FLL_DEFAULTS,
)


@dataclass
class LinkedSimulation:
    values: dict = field(default_factory=dict)
    conflicts: dict = field(default_factory=dict)
    message: str = ""


def parse_sim_value(text):
    raw = text.strip()
    if not raw:
        return None
    value = float(raw)
    if isnan(value):
        raise ValueError("请输入一个数值。")
    return value


def _choices(key, span, reference):
    lo, hi = span
    if lo == hi:
        return (lo,) if positive_key(key, lo) else ()
    if key == "Nf":
        lo = max(1, ceil(lo) if isfinite(lo) else 1)
        hi = floor(hi) if isfinite(hi) else inf
    start = min(hi, max(lo, reference))
    values = [start]
    if isfinite(lo) and isfinite(hi):
        values += [lo + (hi - lo) * x for x in (0.5, 0.25, 0.75, 0.0, 1.0)]
    elif isfinite(lo):
        values += [lo, max(lo * 1.2, lo + max(0.01, abs(start) * 0.2))]
    elif isfinite(hi):
        values += [hi, hi * 0.5]
    if key == "Nf":
        values = [float(round(v)) for v in values if isfinite(v)]
    return tuple(dict.fromkeys(v for v in values if lo <= v <= hi and positive_key(key, v)))


def link_simulation(locked, hints, cfg, solver):
    """Propagate exact locks first; typed and preset values are soft preferences."""

    def infer(bounds):
        return infer_ranges({}, bounds, cfg, solver)

    locked_bounds = {key: Bound(value, value) for key, value in locked.items()}
    ranges, rules_conflicts = infer(locked_bounds)
    if rules_conflicts:
        return LinkedSimulation(
            conflicts=rules_conflicts,
            message=conflict_text(rules_conflicts, {k: (v, v) for k, v in locked.items()}),
        )

    # Complete physical inputs can use the optimizer's exact evaluation order.
    # Rebuilding them through interval arithmetic can shift the last bit and
    # change a long stochastic trajectory even with the same random seed.
    if locked.keys() == set(independent_inputs(cfg)):
        try:
            return LinkedSimulation(resolve(locked, cfg)[0])
        except ValueError:
            pass  # Keep the usual detailed input diagnostics.

    chosen = dict(locked_bounds)
    for key, value in hints.items():
        if key in chosen:
            continue
        trial = chosen | {key: Bound(value, value)}
        narrowed, conflicts = infer(trial)
        if any(k in {"Mf", "A", "Lpar"} and c.existing is None for k, c in conflicts.items()):
            # A failed port check cannot be repaired by dropping a late
            # unrelated hint (e.g. fringe capacitance or dielectric constant).
            return LinkedSimulation(
                conflicts=conflicts,
                message=conflict_text(conflicts, {k: (v.lo, v.hi) for k, v in trial.items()}),
            )
        if not conflicts:
            chosen, ranges = trial, narrowed

    inputs = [k for k in PREFERRED_ORDER if k in independent_inputs(cfg)]
    for key in inputs:
        lo, hi = ranges.get(key, (-inf, inf))
        if lo == hi:
            continue
        if key in BASE:
            ref = BASE[key]
        elif isfinite(lo) and isfinite(hi):
            ref = (lo + hi) / 2
        else:
            continue
        for val in _choices(key, (lo, hi), ref):
            trial = chosen | {key: Bound(val, val)}
            narrowed, conflicts = infer(trial)
            if not conflicts:
                chosen, ranges = trial, narrowed
                break

    available = {key: lo for key, (lo, hi) in ranges.items() if key in DESIGN and lo == hi}
    resolved, _, errors, missing = resolve(available, cfg, partial=True)
    if errors or missing:
        notices = errors + (["待指定或推导 " + "、".join(missing)] if missing else [])
        return LinkedSimulation(resolved, message="\n".join(notices))
    if outside := [k for k, b in locked_bounds.items() if not b.accepts(resolved[k])]:
        notices = "、".join(DESIGN[k].symbol for k in outside)
        return LinkedSimulation(resolved, message=f"计算值与锁定值不一致（{notices}）。请检查锁定参数。")
    return LinkedSimulation(resolved)
