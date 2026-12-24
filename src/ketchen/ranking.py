"""Same tolerance scoring, diversity and resolution conventions as Directly-Coupled v1.1.0."""
from dataclasses import dataclass
from math import inf, isfinite, ulp, ceil, floor
import numpy as np
from .parameters import BASE, SPEC


def value(r, k):
    return r.values.get(k, r.design.get(k))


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
DEFAULT_PRECISION = {key: UNIT_RESOLUTION.get(p[-1], 0.01) for key, p in SPEC.items()}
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
    jx=0.005,
    jy=0.005,
    wp=1,
    Ni=1,
    Nf=1,
    Nc=1,
    nPath=1,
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
