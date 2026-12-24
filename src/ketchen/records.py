"""UTF-8 JSON is authoritative. XLSX and PNG are derived views."""
import json, math, os
from datetime import datetime
from pathlib import Path
from dataclasses import asdict
import numpy as np
from . import __version__, Config, Solver, evaluate
from .parameters import SPEC
from .model import result_inputs
from .optimize import SearchResult, values, checks


def clean(obj):
    if isinstance(obj, np.ndarray):
        return clean(obj.tolist())
    if isinstance(obj, np.floating):
        return clean(float(obj))
    if isinstance(obj, np.generic):
        return clean(obj.item())
    if isinstance(obj, float) and obj == math.inf:
        return "inf"
    if isinstance(obj, (list, tuple)):
        return [clean(x) for x in obj]
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    return obj


def dumps(obj):
    return json.dumps(clean(obj), ensure_ascii=False, allow_nan=False, indent=2)


def save_preset(file, data):
    f = Path(file)
    f.parent.mkdir(exist_ok=True, parents=True)
    stage = f.with_suffix(".tmp")
    stage.write_text(dumps(dict(version=__version__, kind="Ketchen", editor=data)), encoding="utf8")
    os.replace(stage, f)


def load_preset(file):
    p = json.loads(Path(file).read_text(encoding="utf-8-sig"))
    if p.get("kind") != "Ketchen" or p.get("version") not in (
        "1.0.0",
        "1.1.0",
        "1.2.0",
        "1.3.0",
        "1.4.0",
        "1.4.1",
        "1.5.0",
        "1.5.1",
        __version__,
    ):
        raise ValueError("预设版本不符，请使用原冻结包")
    return p["editor"]


def pack(r, passed=None, tests=None, rank=None):
    return dict(
        inputs=result_inputs(r),
        config=asdict(r.config),
        solver=asdict(r.solver),
        design=r.design,
        values=r.values,
        diagnostics=r.diagnostics,
        warnings=r.warnings,
        series=r.series,
        passed=passed,
        checks=tests,
        rank=rank,
    )


def document(obj):
    doc = dict(device="Ketchen", version=__version__, units={k: v[-1] for k, v in SPEC.items()})
    if isinstance(obj, SearchResult):
        doc["search"] = {k: v for k, v in vars(obj).items() if k != "candidates"}
        doc["records"] = [pack(x.result, x.passed, x.checks, x.rank) for x in obj.candidates]
    else:
        doc["records"] = [pack(obj)]
    return doc


def replay(file):
    doc = json.loads(Path(file).read_text(encoding="utf8"))
    if doc["device"] != "Ketchen" or doc["version"] != __version__:
        raise ValueError("请使用对应版本的冻结包")
    out = []
    for x in doc["records"]:
        r = evaluate(
            x["inputs"], Config(**x["config"]), Solver(**x["solver"]), include_series=bool(x["series"])
        )
        if (
            clean(r.values) != x["values"]
            or clean(r.design) != x["design"]
            or clean(r.series) != x["series"]
        ):
            raise ValueError("复算与原记录不一致")
        if "search" in doc:
            state, _ = checks(values(r), doc["search"]["request"]["constraints"])
            if state != x["checks"] or all(state.values()) != x["passed"]:
                raise ValueError("约束重放失败")
        out.append(r)
    return out


def export(obj, parent, *, view=None):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    folder = Path(parent) / datetime.now().strftime("Ketchen_%Y%m%d_%H%M%S_%f")
    folder.mkdir(parents=True)
    doc = document(obj)
    if isinstance(obj, SearchResult):
        from .feasibility import draw_map, map_spec

        if view is None:
            view = map_spec(obj)
        if view:
            doc["map"] = view
    (folder / "records.json").write_text(dumps(doc), encoding="utf8")
    rows = doc["records"]
    book = Workbook()
    book.remove(book.active)

    def sheet(name, header, data, widths=None):
        ws = book.create_sheet(name)
        from itertools import chain
        from openpyxl.cell import Cell

        for row in chain((header,), data):
            # Write literal labels and sample values in one pass, even on large grids.
            cells = []
            for value in row:
                cell = Cell(ws, value=clean(value))
                if cell.data_type == "f":
                    cell.data_type = "s"
                cells.append(cell)
            ws.append(cells)
        ws.freeze_panes = "B2"
        ws.auto_filter.ref = ws.dimensions
        for cell in ws[1]:
            cell.font = Font(color="FFFFFF", bold=True)
            cell.fill = PatternFill("solid", fgColor="164664")
            ws.column_dimensions[get_column_letter(cell.column)].width = (widths or {}).get(
                cell.column, 20
            )

    state = doc.get("search", {})
    sheet(
        "概览",
        ["Ketchen", __version__],
        [[k, state.get(k)] for k in ("status", "total", "tried", "feasible", "exhaustive")]
        + [["显示记录", len(rows)], ["复现", "见同目录 records.json"]],
        {2: 48},
    )
    from .highlights import PANELS, key_value, tolerance_count

    sheet(
        "重点参数",
        [
            "类别",
            "参数",
            "符号",
            "单位",
            *[f"{i} · 参考" if row["passed"] is False else str(i) for i, row in enumerate(rows, 1)],
        ],
        [
            [group, label, sym, u, *[key_value(row["design"] | row["values"], k) for row in rows]]
            for group, items in PANELS
            for k, label, sym, u in items
        ],
        {1: 29, 2: 25, 3: 16, 4: 18},
    )
    focus = book["重点参数"]
    focus.freeze_panes = "E2"
    for row in list(focus.rows)[1:]:
        for cell in row[4:]:
            cell.font = Font(color="175996", bold=True)
            if row[3].value == "J/Hz":
                cell.number_format = "0.000000E+00"
    keys = ["Bs", "Fs", "Vphi", "BmaxA", "B", "F", "BminA", "match", "L", "Ldc", "Li", "Mi", "A"]
    sheet(
        "同一设计",
        ["序号", "满足范围约束", *[k + " " + SPEC[k][-1] for k in keys], *(["容差内 / 目标数"] if state else [])],
        [
            [
                i,
                r["passed"],
                *[r["values"][k] for k in keys],
                *([tolerance_count(r["rank"])] if state else []),
            ]
            for i, r in enumerate(rows, 1)
        ],
    )
    sheet(
        "参数与结果",
        ["字段", "名称", "单位", *[str(i + 1) for i in range(len(rows))]],
        [[k, SPEC[k][1], SPEC[k][2], *[(r["design"] | r["values"]).get(k) for r in rows]] for k in SPEC],
        {2: 34},
    )
    sheet(
        "设置与判定",
        ["序号", "类别", "内容"],
        [
            [i, k, dumps(r[k])]
            for i, r in enumerate(rows, 1)
            for k in ("config", "solver", "checks", "rank", "warnings", "diagnostics")
        ],
        {3: 98},
    )
    if state:
        sheet("搜索", ["项目", "内容"], [[k, dumps(v)] for k, v in state.items() if k != "samples"], {2: 108})
        for name, samples in [
            ("搜索采样", state["samples"]),
            ("切片补算", view.get("supplement") if view else None),
        ]:
            if not samples:
                continue
            keys_sample = [k for k in samples[0] if k not in ("ok", "reason")]
            labels = {None: "无法求值", False: "超出范围", True: "可行"}
            sheet(
                name,
                ["序号", "判定", "排除原因", *[k + " (" + SPEC[k][-1] + ")" for k in keys_sample]],
                (
                    [i, labels[r["ok"]], r["reason"], *[r[k] for k in keys_sample]]
                    for i, r in enumerate(samples, 1)
                ),
                {1: 10, 2: 16, 3: 46},
            )
        if view:
            sheet(
                "可行域",
                ["项目", "取值"],
                [
                    ["横轴", view["x"]],
                    ["纵轴", view["y"] or view["metric"]],
                    ["着色", view["metric"]],
                    ["设计编号", view["selected"]],
                    ["类型", "参考设计" if view["reference"] else "候选"],
                    ["图中总点数", view["count"]],
                    ["可行点数", view["feasible"]],
                    ["无法求值", view["failed"]],
                    ["固定的其他自由量", dumps(view["fixed"])],
                    [
                        "图类型",
                        "单独补算切片"
                        if view.get("supplement")
                        else {
                            "slice": "完整网格切片",
                            "profile": "单变量",
                            "scatter": "采样点",
                            "projection": "多维采样投影",
                        }[view["mode"]],
                    ],
                ],
                {2: 64},
            )
            fig = Figure(figsize=(9, 5.5), dpi=150, layout="constrained")
            FigureCanvasAgg(fig)
            draw_map(fig, obj, view)
            fig.savefig(folder / "feasibility.png")
    if len(rows) == 1:
        for key, (header, data) in rows[0]["series"].items():
            sheet(key, header, data)
    book.save(folder / "Ketchen.xlsx")
    if rows:
        fig = Figure(figsize=(9, 5), dpi=145, layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots(2, 2).flat
        for ax, key, label in zip(
            axes, keys, ["Bs  [fT/√Hz]", "Fs  [µΦ₀/√Hz]", "|VΦ|  [µV/Φ₀]", "BmaxA  [µT]"]
        ):
            yy = [r["values"][key] for r in rows]
            ax.set_title(label, fontsize=10, loc="left")
            if any(q is None for q in yy):
                ax.text(0.5, 0.5, "N/A", ha="center")
                continue
            ax.grid(axis="y", alpha=0.2)
            if len(yy) > 1:
                ax.scatter(range(1, len(yy) + 1), yy, s=17, color="#087e82")
            else:
                ax.barh([0], yy, color="#087e82")
                ax.set_yticks([])
                ax.text(yy[0] * 0.5, 0, f"{yy[0]:.7g}", ha="center", va="center", color="white")
        fig.suptitle(
            "Ketchen   /   4.2 K   /   "
            + state.get("status", "single")
            + "   /   "
            + rows[0]["config"]["lock"]
        )
        fig.savefig(folder / "metrics.png")
        if len(rows) == 1 and "V-Phi" in rows[0]["series"]:
            fig.clear()
            ax = fig.subplots()
            points = rows[0]["series"]["V-Phi"][1]
            ax.plot(*zip(*points), marker="o", color="#087e82")
            ax.axvline(rows[0]["solver"]["flux"], color="#bc6136", ls="--")
            ax.set(xlabel="Φ / Φ₀", ylabel="V (µV)", title="Ketchen   /   4.2 K   /   Langevin")
            ax.grid(alpha=0.2)
            fig.savefig(folder / "response.png")
    return folder
