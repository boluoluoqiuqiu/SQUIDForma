"""Excel snapshots and reproducible optimization figures."""
from datetime import datetime
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from openpyxl import Workbook
from scipy.constants import epsilon_0
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from . import __version__
from .model import settings
from .fll import ADC_FACTOR, FLL_DEFAULTS, FLL_KEYS, range_status
from .optimize import value
from .precision import PARAMETERS
from .parameters import DESIGN, E, H, KB, MU0, OUTPUT, PHI0


def name(key):
    p = PARAMETERS[key]
    return f"{p.symbol} ({p.unit})"


def axis_name(key):
    return "Nf (turns)" if key == "Nf" else name(key)


def layout_spec(r, reference=False):
    d = r.design
    pitch = 0 if r.config.override_Mf else d["wf"] + d["sf"]
    rows = [
        (j + 1, d["d"] + 2 * (d["gap"] + j * pitch), d["d"] + 2 * (d["gap"] + j * pitch + d["wf"]))
        for j in range(int(d["Nf"] or 0))
    ]
    return dict(
        kind="layout",
        reference=reference,
        rows=rows,
        dp=d["dp"],
        Dp=d["Dp"],
        wpick=d["wpick"],
        A=r.values["A"],
        manual=r.config.override_Mf,
        shape=r.config.shape,
        d=d["d"],
        D=d["D"],
        a=d["a"],
        margin=r.values["margin"],
        reserve=d["reserve"],
    )


def build_figure(spec, figure=None):
    fig = (
        figure
        if figure is not None
        else Figure(figsize=(7.8, 4.85), layout="constrained", facecolor="#ffffff")
    )
    fig.clear()
    ax = fig.subplots()
    ax.set_axisbelow(True)
    kind = spec["kind"]
    if kind == "layout":
        from matplotlib.patches import Rectangle

        fig.clear()
        pickup, ax = fig.subplots(1, 2)

        def layer(axis, size, color):
            axis.add_patch(Rectangle((-size / 2, -size / 2), size, size, fc=color, lw=0))

        def frame(axis, size):
            axis.set(
                xlim=(-0.58 * size, 0.58 * size),
                ylim=(-0.58 * size, 0.58 * size),
                aspect="equal",
                xlabel="x (µm)",
                ylabel="y (µm)",
            )
            axis.tick_params(labelsize=8)

        P, p, D, d = (spec[k] for k in ("Dp", "dp", "D", "d"))
        layer(pickup, P, "#23877e")
        layer(pickup, p, "#ffffff")
        frame(pickup, P)
        pickup.set_title(f"Pickup   /   {P:g} µm", fontsize=11)
        pickup.text(
            0,
            0,
            f"{p:g} µm",
            ha="center",
            va="center",
            fontsize=9,
            color="#164b49",
            bbox=dict(boxstyle="round,pad=.3", fc="white", ec="none"),
        )
        layer(ax, D, "#a7c4d8")
        layer(ax, d, "white")
        ax.add_patch(Rectangle((0, -spec["a"] / 2), D / 2, spec["a"], fc="white", lw=0))
        for _, inner, outer in spec["rows"]:
            for sign in (-1, 1):
                ax.add_patch(
                    Rectangle(
                        (-outer / 2, inner / 2 if sign == 1 else -outer / 2),
                        outer,
                        (outer - inner) / 2,
                        fc="#b35616",
                        lw=0,
                    )
                )
                ax.add_patch(
                    Rectangle(
                        (inner / 2 if sign == 1 else -outer / 2, -inner / 2),
                        (outer - inner) / 2,
                        inner,
                        fc="#b35616",
                        lw=0,
                    )
                )
        ax.scatter([D / 2] * 2, [-spec["a"] / 2, spec["a"] / 2], s=15, color="#155a55", zorder=4)
        frame(ax, D)
        feedback = "external Mf" if spec["manual"] else f'{len(spec["rows"])} feedback turns'
        ax.set_title(f"Washer   /   {feedback}", fontsize=11)
        fig.suptitle(
            ("Infeasible reference   ·   " if spec.get("reference") else "")
            + f'Directly coupled    /    Aeff = {spec["A"]:.6g} mm²',
            fontsize=12,
        )
        pickup.text(
            0.5,
            -0.25,
            f'Line width {spec["wpick"]:g} µm',
            transform=pickup.transAxes,
            ha="center",
            fontsize=9,
        )
        ax.text(
            0.5, -0.25, "Slit terminals marked in green", transform=ax.transAxes, ha="center", fontsize=9
        )
        fig.supxlabel(
            "Separate scales   ·   Parallel connection at slit ends   ·   Leads and pickup opening omitted",
            fontsize=8,
        )
        return fig
    if kind == "tradeoff":
        for tag, label, color, mark, size, z in [
            ("infeasible", "Infeasible", "#bfc8cf", ".", 12, 1),
            ("feasible", "Feasible", "#087e8b", ".", 20, 2),
            ("selected", "Selected", "#db7428", "*", 115, 4),
        ]:
            xy = [(x, y) for x, y, stage, _ in spec["rows"] if stage == tag]
            if xy:
                x, y = np.asarray(xy).T
                ax.scatter(x, y, c=color, s=size, marker=mark, zorder=z, label=label, alpha=0.85)
        leader = next(((x, y) for x, y, _, rank in spec["rows"] if rank == 1), None)
        if leader is not None:
            ax.annotate(
                "#1",
                leader,
                xytext=(5, 6),
                textcoords="offset points",
                fontsize=9,
                fontweight="bold",
                color="#9b461a",
            )
        for axis, color, line, span in (
            ("x", "#ac3855", ax.axvline, ax.axvspan),
            ("y", "#8e476d", ax.axhline, ax.axhspan),
        ):
            target = spec.get(f"t{axis}")
            tolerance = spec.get(f"tol_{axis}", 0.0)
            if target is not None:
                line(target, color=color, linestyle="--", label=f"Target ({axis})")
                if tolerance:
                    span(
                        target - tolerance,
                        target + tolerance,
                        color=color,
                        alpha=0.12,
                        label=f"Tolerance ({axis})",
                    )
            for i, edge in enumerate(dict.fromkeys(spec.get(f"{axis}_bounds", []))):
                line(edge, color=color, linestyle=":", label=f"Closed limit ({axis})" if i == 0 else None)
        ax.set(xlabel=axis_name(spec["x"]), ylabel=axis_name(spec["y"]), title="Evaluated designs")
        ax.legend(loc="best", frameon=False, fontsize=8)
    elif kind == "slice":
        rows = np.asarray(
            [(x, y, float(v) if v is not None else np.nan, ok) for x, y, v, ok in spec["rows"]]
        )
        x, y = np.unique(rows[:, 0]), np.unique(rows[:, 1])
        grid = rows[:, 2].reshape(len(x), len(y)).T
        mask = rows[:, 3].reshape(len(x), len(y)).T.astype(bool)
        if np.count_nonzero(np.isfinite(grid)) > 2 and len(x) > 1 and len(y) > 1:
            filled = ax.contourf(x, y, np.ma.masked_invalid(grid), levels=16, cmap="viridis")
            fig.colorbar(filled, ax=ax, label=name(spec["metric"]))
            if mask.any() and not mask.all():
                ax.contour(
                    x,
                    y,
                    mask.astype(float),
                    levels=[0.5],
                    colors=["white"],
                    linewidths=1.1,
                    linestyles="--",
                )
        no = rows[~rows[:, 3].astype(bool)]
        if len(no):
            ax.scatter(no[:, 0], no[:, 1], marker="x", s=9, c="#c4cbd1", label="Outside constraints")
        ax.scatter(
            *spec["chosen"],
            marker="*",
            s=225,
            c="#f8943c",
            edgecolors="#152830",
            zorder=10,
            label="Selected design",
        )
        ax.set(
            xlabel=axis_name(spec["x"]),
            ylabel=axis_name(spec["y"]),
            title=f"Design slice · {name(spec['metric'])}",
        )
        ax.legend(loc="best", frameon=True, fontsize=8)
    elif kind == "margins":
        rows = sorted((r for r in spec["rows"] if r[0] == 1 and isfinite(r[5])), key=lambda row: row[5])[
            :12
        ]
        y = np.arange(len(rows))
        ax.barh(y, [100 * r[5] for r in rows], color="#087e8b")
        ax.set_yticks(y, [axis_name(r[1]) for r in rows], fontsize=8)
        ax.invert_yaxis()
        ax.axvline(0, color="#233948", linewidth=1)
        ax.set(xlabel="Margin / constraint scale (%)", title="Tightest bounds · candidate 1")
    elif kind == "ranking":
        x, score, distance, within = np.asarray(spec["rows"], dtype=float).T
        ax.plot(x, score, color="#087e8b", linewidth=2, label="Tolerance-adjusted")
        ax.plot(x, distance, color="#486a80", linewidth=1.3, linestyle="--", label="Raw distance")
        mask = within.astype(bool)
        if mask.any():
            ax.scatter(
                x[mask], score[mask], s=26, color="#db7428", zorder=3, label="Within all tolerances"
            )
        ax.set(xlabel="Candidate rank", ylabel="Normalized distance", title="Candidate ranking")
        ax.legend(frameon=False, fontsize=8)
    elif kind == "curve":
        x, y = np.asarray(spec["rows"], dtype=float).T
        ax.plot(x, y, color="#087e8b", linewidth=2)
        if "work" in spec:
            ax.axvline(spec["work"], color="#db7428", linestyle="--", label="Operating flux")
            ax.legend(frameon=False)
        ax.set(xlabel="Applied flux / Φ₀", ylabel="Voltage (µV)", title="Numerical voltage modulation")
    if spec.get("reference"):
        ax.set_title(ax.get_title() + " · Infeasible references", fontsize=11)
    ax.grid(color="#e2ecf1", linewidth=0.65, alpha=0.65)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return fig


def value_for_excel(value):
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not isfinite(value):
        return str(value)
    return value


def add_table(wb, title, headers, rows):
    ws = wb.create_sheet(title)
    ws.append(list(headers))
    ws.freeze_panes = "C2"
    ws.sheet_view.showGridLines = False
    widths = [min(60, max(10, len(str(h)) + 3)) for h in headers]
    for row in rows:
        ws.append([value_for_excel(v) for v in row])
        for col, entry in enumerate(row, 1):
            if isinstance(entry, str) and entry.startswith("="):
                ws.cell(ws.max_row, col).data_type = "s"
        if ws.max_row < 120:
            for i, v in enumerate(row):
                if v is not None:
                    length = sum(2 if ord(c) > 255 else 1 for c in str(v))
                    widths[i] = min(60, max(widths[i], length + 2))
    ws.auto_filter.ref = ws.dimensions
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    for cell in ws[1]:
        cell.fill = PatternFill("solid", fgColor="123647")
        cell.font = Font(name="Microsoft YaHei", color="FFFFFF", bold=True)
        cell.alignment = Alignment(vertical="center", wrap_text=True)
    ws.row_dimensions[1].height = 30
    if ws.max_row <= 2000:
        for row in ws.iter_rows(min_row=2):
            for c in row:
                c.font = Font(name="Microsoft YaHei", size=10, color="173547")
                if isinstance(c.value, float):
                    c.number_format = "0.000000E+00" if 0 < abs(c.value) < 0.0001 else "0.########"
                elif isinstance(c.value, str) and len(c.value) > 40:
                    c.alignment = Alignment(wrap_text=True, vertical="center")
            if row[0].row % 2 == 0:
                for c in row:
                    c.fill = PatternFill("solid", fgColor="EEF7F8")
    return ws


def export(folder, *, sim=None, search=None, validation=None):
    folder = Path(folder)
    wb = Workbook()
    wb.remove(wb.active)
    candidates = search.designs if search is not None else ([] if sim is None else [sim])
    summary = [
        ("导出时间", datetime.now().astimezone().isoformat(timespec="seconds")),
        ("构型", "Directly-Coupled"),
        ("程序版本", __version__),
        ("模式", "优化" if search is not None else "仿真"),
        ("结果用途", "白噪声设计与候选复核"),
        ("设计数", len(candidates)),
    ]
    if search is not None:
        summary.extend(
            [
                ("结果", search.status),
                ("保持独立量指定步长", search.settings.get("keep_steps", False)),
                ("说明", search.message),
                *((k, str(v) if isinstance(v, dict) else v) for k, v in search.settings.items()),
            ]
        )
    add_table(wb, "概览", ("项目", "值"), summary)
    rows = []
    warnings = []
    run_settings = []
    for number, r in enumerate(candidates, 1):
        rows.extend(
            (
                number,
                "设计",
                key,
                spec.label,
                spec.symbol,
                r.design.get(key),
                spec.unit,
                spec.meaning,
                spec.formula,
                spec.source,
            )
            for key, spec in DESIGN.items()
        )
        rows.extend(
            (
                number,
                "性能",
                key,
                r.parameter_label(key, spec),
                spec.symbol,
                r.values.get(key),
                spec.unit,
                spec.meaning,
                spec.formula,
                spec.source,
            )
            for key, spec in OUTPUT.items()
        )
        warnings.extend((number, msg) for msg in r.warnings)
        run_settings.extend((number, k, v) for k, v in settings(r).items())
    add_table(wb, "设计与性能", ("候选", "类别", "键", "名称", "符号", "数值", "单位", "含义", "公式", "参考来源"), rows)
    fll_columns = [*FLL_DEFAULTS, "Mf", "A", "Fs", "Bs", *FLL_KEYS]
    add_table(
        wb,
        "FLL量程",
        ("候选", "三倍采集判据", *[PARAMETERS[k].label + " (" + PARAMETERS[k].unit + ")" for k in fll_columns]),
        [
            (i, range_status(r.values), *[value(r, k) for k in fll_columns])
            for i, r in enumerate(candidates, 1)
        ],
    )
    add_table(
        wb,
        "常量",
        ("符号", "数值", "单位", "来源"),
        [
            ("Φ₀", PHI0, "Wb", "h/(2e), SI"),
            ("kB", KB, "J/K", "SI exact"),
            ("h", H, "J·s", "SI exact"),
            ("e", E, "C", "SI exact"),
            ("µ₀", MU0, "H/m", "scipy.constants, CODATA"),
            ("ε₀", epsilon_0, "F/m", "scipy.constants, CODATA"),
            ("采集卡门槛倍数", ADC_FACTOR, "1", "用户指定的 FLL 设计判据"),
        ],
    )
    add_table(wb, "模型配置与诊断", ("候选", "设置或诊断", "数值"), run_settings)
    add_table(wb, "模型提示", ("候选", "说明"), warnings)
    plots = list(search.plots) if search is not None else []
    if search is not None:
        add_table(
            wb,
            "参数约束",
            ("参数", "名称", "单位", "下界", "上界", "填写步长", "严格下界", "严格上界"),
            [
                (k, PARAMETERS[k].label, PARAMETERS[k].unit, b.lo, b.hi, b.step, b.strict_lo, b.strict_hi)
                for k, b in search.constraints.items()
            ],
        )
        add_table(
            wb,
            "实际搜索精度",
            ("参数", "单位", "搜索下界", "搜索上界", "网格根点", "实际步长", "步长来源", "源变化／本量变化", "由等式反算"),
            [
                (
                    k,
                    DESIGN[k].unit,
                    b.lo,
                    b.hi,
                    search.grids[k].origin if k in search.grids else None,
                    search.grids[k].step if k in search.grids else None,
                    *search.step_sources.get(k, (None, None)),
                    next((y for y, x in search.pivots.items() if x == k), None),
                )
                for k, b in search.limits.items()
            ],
        )
        reference = search.status != "feasible"
        add_table(
            wb,
            "候选排序",
            (
                "参考设计" if reference else "候选",
                "约束违反程度" if reference else "推荐分数",
                "原始距离",
                "容差内目标数",
                "目标数",
                *[name(g.key) for g in search.goals],
            ),
            [
                (
                    i,
                    row.get("violation", row["score"]),
                    row["distance"],
                    sum(row["within"]) if search.goals else None,
                    len(search.goals),
                    *[value(r, g.key) for g in search.goals],
                )
                for i, (r, row) in enumerate(zip(candidates, search.ranking), 1)
            ],
        )
        add_table(
            wb,
            "目标与候选核对",
            ("候选", "目标", "单位", "方式", "输入目标值", "样本最佳／目标", "容差", "实际值", "容差内", "偏差", "超出容差"),
            [
                (
                    i,
                    g.key,
                    PARAMETERS[g.key].unit,
                    g.mode,
                    g.target,
                    row["baseline"][g.key],
                    g.tolerance,
                    value(r, g.key),
                    within,
                    deviation,
                    excess,
                )
                for i, (r, row) in enumerate(zip(candidates, search.ranking), 1)
                for g, within, deviation, excess in zip(
                    search.goals, row["within"], row["deviations"], row["excesses"]
                )
            ]
            or [
                (
                    None,
                    g.key,
                    PARAMETERS[g.key].unit,
                    g.mode,
                    g.target,
                    None,
                    g.tolerance,
                    None,
                    None,
                    None,
                    None,
                )
                for g in search.goals
            ],
        )
        add_table(
            wb,
            "约束与候选核对",
            ("候选", "参数", "单位", "下界", "上界", "实际值", "通过", "归一化余量"),
            [
                (
                    i,
                    k,
                    PARAMETERS[k].unit,
                    b.lo,
                    b.hi,
                    value(r, k),
                    b.accepts(value(r, k)),
                    b.margin(value(r, k)) if value(r, k) is not None else None,
                )
                for i, r in enumerate(candidates, 1)
                for k, b in search.constraints.items()
            ],
        )
        columns = [
            "d",
            "D",
            "wp",
            "dp",
            "Dp",
            "wpick",
            "Lw",
            "Lp",
            "Aw",
            "Ap",
            "Nf",
            "margin",
            "L",
            "Mf",
            "A",
            "B",
            "Bs",
            "Fs",
            "Vphi",
            "BmaxA",
            "BminA",
            "match",
            "Ib",
            "Vb",
        ]
        add_table(
            wb,
            "候选指标",
            ("候选", "硬约束", *[f"{k} ({PARAMETERS[k].unit})" for k in columns]),
            [
                (i, "参考 · 未通过" if reference else "通过", *[value(r, k) for k in columns])
                for i, r in enumerate(candidates, 1)
            ],
        )
        keys = list(DESIGN) + list(OUTPUT)
        add_table(
            wb,
            "搜索采样",
            ("序号", "满足全部约束", *[name(k) for k in keys]),
            [
                (i, row["feasible"], *[(row["design"] | row["values"]).get(k) for k in keys])
                for i, row in enumerate(search.samples, 1)
            ],
        )
    if candidates:
        plots.append(layout_spec(candidates[0], bool(search and search.status != "feasible")))
    for i, r in enumerate(candidates, 1):
        curve = r.series.get("V-Phi")
        if curve is not None and (search is None or i == 1):
            plots.append(dict(kind="curve", rows=curve[1], work=r.solver.flux))
    for series_name in ("V-Phi", "偏置扫描", "噪声块"):
        parts = [
            (i, r.series[series_name]) for i, r in enumerate(candidates, 1) if series_name in r.series
        ]
        if parts:
            add_table(
                wb,
                series_name,
                ("候选", *parts[0][1][0]),
                [(i, *row) for i, (_, rs) in parts for row in rs],
            )
    if validation is not None:
        for title, headers, rows in validation:
            add_table(wb, title, headers, rows)
    base_name = ("优化_" if search is not None else "仿真_") + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    with TemporaryDirectory(prefix=".directly_coupled_", dir=folder) as tmp:
        staging = Path(tmp) / base_name
        staging.mkdir()
        for idx, spec in enumerate(plots, 1):
            kind = spec["kind"]
            filename = f"{idx:02d}_{kind}.png"
            fig = build_figure(spec)
            FigureCanvasAgg(fig).print_figure(staging / filename, dpi=160)
            fig.clear()
            if kind == "layout":
                add_table(
                    wb,
                    f"图数据{idx:02d}",
                    ("结构 / 匝", "内尺寸 (µm)", "外尺寸 (µm)"),
                    [("Pickup", spec["dp"], spec["Dp"]), ("Washer", spec["d"], spec["D"]), *spec["rows"]],
                )
            elif kind in {"slice", "tradeoff"}:
                first = (name(spec["x"]), name(spec["y"]))
                if kind == "slice":
                    header = (*first, name(spec["metric"]), "可行", "标记")
                    rows = [(*r, None) for r in spec["rows"]]
                    rows.append(
                        (
                            *spec["chosen"],
                            spec["chosen_value"],
                            not spec.get("reference"),
                            "参考" if spec.get("reference") else "选中",
                        )
                    )
                else:
                    header = (*first, "状态", "候选排名")
                    rows = spec["rows"]
                add_table(wb, f"图数据{idx:02d}", header, rows)
            elif kind == "margins":
                add_table(wb, f"图数据{idx:02d}", ("候选", "指标", "计算值", "下界", "上界", "归一化余量"), spec["rows"])
            elif kind == "ranking":
                add_table(wb, f"图数据{idx:02d}", ("候选", "推荐分数", "原始距离", "全部容差内"), spec["rows"])
            else:
                add_table(wb, f"图数据{idx:02d}", ("Φa/Φ₀", "V (µV)"), spec["rows"])
        add_table(
            wb,
            "图片索引",
            ("图片", "类型", "数据表", "X 目标", "Y 目标", "X 容差", "Y 容差", "X 边界", "Y 边界", "工作磁通 Φa/Φ₀"),
            [
                (
                    f"{i:02d}_{s['kind']}.png",
                    s["kind"],
                    f"图数据{i:02d}",
                    s.get("tx"),
                    s.get("ty"),
                    s.get("tol_x"),
                    s.get("tol_y"),
                    str(s.get("x_bounds", "")),
                    str(s.get("y_bounds", "")),
                    s.get("work"),
                )
                for i, s in enumerate(plots, 1)
            ],
        )
        import json
        from dataclasses import asdict

        def serialize(v):
            if isinstance(v, dict):
                return {k: serialize(x) for k, x in v.items()}
            if isinstance(v, (list, tuple)):
                return [serialize(x) for x in v]
            if isinstance(v, np.generic):
                return serialize(v.item())
            if isinstance(v, float) and not isfinite(v):
                return str(v)
            return v

        payload = dict(
            device="DirectlyCoupled",
            version=__version__,
            units={k: p.unit for k, p in PARAMETERS.items()},
            parameters={k: asdict(p) for k, p in PARAMETERS.items()},
            candidates=[asdict(r) for r in candidates],
        )
        if search is not None:
            payload.update(
                status=search.status,
                settings=search.settings,
                message=search.message,
                constraints={k: asdict(b) for k, b in search.constraints.items()},
                goals=[asdict(g) for g in search.goals],
                ranking=search.ranking,
                grids={k: asdict(g) for k, g in search.grids.items()},
                pivots=search.pivots,
                limits={k: asdict(b) for k, b in search.limits.items()},
                step_sources=search.step_sources,
                checks=[
                    {k: b.accepts(value(r, k)) for k, b in search.constraints.items()} for r in candidates
                ],
            )
        (staging / "records.json").write_text(
            json.dumps(serialize(payload), ensure_ascii=False, allow_nan=False, indent=2), encoding="utf8"
        )
        wb.save(staging / "SQUID_结果.xlsx")
        final = folder / base_name
        staging.rename(final)
    return final
