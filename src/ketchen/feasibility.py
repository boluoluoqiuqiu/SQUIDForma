"""Evaluated search points and optional, separately identified design slices."""
from math import isfinite
from .parameters import SPEC, INTEGER


def map_choices(search):
    axes = [
        k for k, g in search.grids.items() if not g["pivot"] and g["count"] != 1 and g["min"] != g["max"]
    ]
    goals = [g[0] for g in search.request["objectives"]]
    keys = dict.fromkeys([*goals, "Bs", "Fs", "Vphi", "BmaxA"])
    metrics = [
        k
        for k in keys
        if any(r["ok"] is not None and r.get(k) is not None and isfinite(r[k]) for r in search.samples)
    ]
    if not metrics and len(axes) > 1:
        metrics = goals[:1]
    return axes, metrics


def map_spec(search, index=0, x=None, y=None, metric=None):
    axes, metrics = map_choices(search)
    if not axes or not metrics:
        return None
    x = x or axes[0]
    y = y or next((k for k in axes if k != x), None)
    metric = metric or metrics[0]
    if x not in axes or (y is not None and (y not in axes or x == y)) or metric not in metrics:
        raise ValueError("可行域坐标或指标不在本次搜索中")
    v = {}
    if 0 <= index < len(search.candidates):
        current = search.candidates[index].result
        v = current.design | current.values
    others = [k for k in axes if k not in (x, y)]
    fixed = {k: v[k] for k in others} if v and search.exhaustive else {}
    rows = [r for r in search.samples if all(r[k] == val for k, val in fixed.items())]
    mode = (
        "profile"
        if not y
        else "slice"
        if search.exhaustive and len(fixed) == len(others)
        else "projection"
        if others
        else "scatter"
    )
    return dict(
        mode=mode,
        x=x,
        y=y,
        metric=metric,
        fixed=fixed,
        selected=index + 1 if v else None,
        reference=not bool(search.best),
        chosen=[v[x], v[y or metric], v[metric]] if v else None,
        count=len(rows),
        feasible=sum(r["ok"] is True for r in rows),
        failed=sum(r["ok"] is None for r in rows),
    )


def axis_label(key):
    unit = SPEC[key][-1]
    unit = {"匝": "turns", "个": "count"}.get(unit, unit)
    return key if unit == "1" else f"{key} ({unit})"


def draw_map(fig, search, spec):
    """Plot complete grid slices only. Unstructured samples never imply a filled area."""
    import numpy as np
    from matplotlib.ticker import MaxNLocator
    from matplotlib.colors import Normalize
    from pathlib import Path
    import os

    font = Path(os.environ.get("WINDIR", "")) / "Fonts" / "msyh.ttc"
    zh = font.is_file()

    def tr(cn, en):
        return cn if zh else en

    fonts = {}
    if zh:
        from matplotlib.font_manager import FontProperties

        fonts = {"fontproperties": FontProperties(fname=str(font), size=10)}
    x, y, m = spec["x"], spec["y"], spec["metric"]
    fixed = spec["fixed"]
    rows = spec.get("supplement") or [
        r for r in search.samples if all(r[k] == val for k, val in fixed.items())
    ]
    xx = np.array([r[x] for r in rows], dtype=float)
    zz = np.array([r[m] if r["ok"] is not None else None for r in rows], dtype=float)
    yy = np.array([r[y] for r in rows], dtype=float) if y else zz
    valid = np.isfinite(zz)
    ok = np.array([r["ok"] is True for r in rows])
    failed = np.array([r["ok"] is None for r in rows])
    fig.clear()
    ax = fig.subplots()
    surface = None
    if valid.any():
        lo, hi = zz[valid].min(), zz[valid].max()
        norm = Normalize(lo, hi)
        if spec["mode"] == "slice" and lo < hi and len(np.unique(zz[valid])) > 1:
            ux, ix = np.unique(xx, return_inverse=True)
            uy, iy = np.unique(yy, return_inverse=True)
            if len(ux) * len(uy) == len(rows) and min(len(ux), len(uy)) > 1:
                grid = np.full((len(uy), len(ux)), np.nan)
                grid[iy, ix] = zz
                allowed = np.zeros_like(grid)
                allowed[iy, ix] = ok
                finite = np.isfinite(grid)
                complete = finite[:-1, :-1] & finite[1:, :-1] & finite[:-1, 1:] & finite[1:, 1:]
                levels = np.unique(np.linspace(lo, hi, 19))
                if complete.any() and len(levels) > 2:
                    surface = ax.contourf(
                        ux,
                        uy,
                        np.ma.masked_invalid(grid),
                        levels=levels,
                        norm=norm,
                        cmap="viridis",
                        corner_mask=False,
                    )
                    if ok.any() and not ok.all():
                        ax.contour(ux, uy, allowed, levels=[0.5], colors=["#183149"], linewidths=2.4)
                        ax.contour(
                            ux,
                            uy,
                            allowed,
                            levels=[0.5],
                            colors=["white"],
                            linestyles="--",
                            linewidths=1.6,
                        )
                    ax.set(xlim=(ux[0], ux[-1]), ylim=(uy[0], uy[-1]))
        if surface is None:
            if hi == lo:
                width = max(abs(lo) * 0.01, 1e-12)
                norm = Normalize(lo - width, hi + width)
            surface = ax.scatter(
                xx[valid],
                yy[valid],
                c=zz[valid],
                cmap="viridis",
                norm=norm,
                s=41,
                edgecolors="#152f43",
                linewidths=0.35,
            )
        else:
            ax.scatter(
                xx[ok], yy[ok], s=6, c="#ffffff", alpha=0.56, linewidths=0, zorder=3, clip_on=False
            )
        if hi != lo:
            bar = fig.colorbar(surface, ax=ax, label=axis_label(m), pad=0.025, aspect=26)
            bar.ax.tick_params(labelsize=9)
        else:
            ax.set_title(f"{axis_label(m)} = {lo:.6g}", fontsize=10)
    outside = ~ok & ~failed & np.isfinite(yy)
    if outside.any():
        for color, width in [("#182937", 2.7), ("#e2e7ec", 1.15)]:
            ax.scatter(
                xx[outside],
                yy[outside],
                marker="x",
                s=22,
                color=color,
                linewidths=width,
                zorder=4,
                clip_on=False,
                label=None,
            )
        ax.scatter([], [], marker="x", color="#8899ab", s=32, label=tr("超出范围", "Outside limits"))
    if failed.any():
        ax.scatter(
            xx[failed],
            yy[failed] if y else np.full(failed.sum(), 0.03),
            transform=ax.transData if y else ax.get_xaxis_transform(),
            marker="s",
            s=27,
            c="#bb5465",
            edgecolors="white",
            linewidths=0.5,
            zorder=5,
            clip_on=False,
            label=tr("无法求值", "Invalid") if y else tr("无法求值（底部）", "Invalid (bottom)"),
        )
    if spec["chosen"] and all(t is not None and isfinite(t) for t in spec["chosen"]):
        a, b, z = spec["chosen"]
        label = tr("参考", "Reference") if spec["reference"] else tr("候选", "Candidate")
        ax.scatter(
            a,
            b,
            c="#ff963b",
            edgecolors="#112e41",
            marker="*",
            linewidths=1.3,
            s=275,
            zorder=7,
            clip_on=False,
            label=f"{label} {spec['selected']}   {m} = {z:.6g}",
        )
    ax.set(xlabel=axis_label(x), ylabel=axis_label(y or m))
    for axis, key in [(ax.xaxis, x), (ax.yaxis, y or m)]:
        if key in INTEGER:
            axis.set_major_locator(MaxNLocator(integer=True, nbins=10))
    if ax.get_legend_handles_labels()[0]:
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, 1.085 if valid.any() and hi == lo else 1.01),
            ncol=3,
            frameon=False,
            prop=fonts.get("fontproperties", {"size": 9}),
            columnspacing=1.1,
            handletextpad=0.25,
        )
    return ax


def supplemental_slice(search, spec, cancel=None):
    """At most 18 x 18 values from the original axes. Never update the optimizer."""
    from itertools import product
    import numpy as np
    from .ranking import Grid
    from .model import evaluate
    from .optimize import assess_trial, domain
    from .parameters import BASE

    x, y = spec["x"], spec["y"]
    if search.exhaustive or not y or not spec["selected"]:
        raise ValueError("补算切片需要抽样搜索、两个自由量和一个可计算设计。")
    candidate = search.candidates[spec["selected"] - 1]
    cfg, solver = candidate.result.config, candidate.result.solver
    if solver.method != "fit":
        raise ValueError("Langevin 模式仅显示实际试算点。")
    base = candidate.inputs()
    req = search.request
    domains = {k: domain(k, a, b) for k, (a, b, _) in req["ranges"].items()}
    for k in req["pivots"].values():
        lo, hi = domains[k]
        ref = BASE[k]
        base[k] = min(hi, max(lo, ref)) if ref is not None and isfinite(ref) else (lo + hi) / 2

    def positions(k):
        g = search.grids[k]
        if g["actual"] is not None:
            points = Grid(g["origin"], g["actual"], g["min"], g["max"]).sample(17)
        else:
            points = np.linspace(g["min"], g["max"], 17).tolist()
        return sorted(set(points + [base[k]]))

    def compute(d):
        if cancel and cancel():
            raise InterruptedError("切片取消")
        return evaluate(d, cfg, solver, include_series=False, cancel=cancel)

    rows = []
    for a, b in product(positions(x), positions(y)):
        if cancel and cancel():
            raise InterruptedError("切片取消")
        _, row = assess_trial(base | {x: a, y: b}, req, search.grids, compute, domains)
        rows.append(row)
    fixed = {k: base[k] for k in map_choices(search)[0] if k not in (x, y)}
    return dict(
        mode="slice",
        fixed=fixed,
        supplement=rows,
        count=len(rows),
        feasible=sum(r["ok"] is True for r in rows),
        failed=sum(r["ok"] is None for r in rows),
    )
