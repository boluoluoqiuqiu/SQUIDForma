"""Separate Ketchen library. Import JSON in memory without rewriting the original."""
import sqlite3, json
from pathlib import Path
from .parameters import BASE, Config, OPTIONS, independent_inputs
from .model import Solver, result_inputs
from .fields import METHODS, QUALITY, step, MODES


import os
_root = Path(os.environ["LOCALAPPDATA"])
if not _root.is_absolute():
    raise RuntimeError("Invalid LOCALAPPDATA")
DATA_DIR = _root / "SQUIDForma" / __package__



def caption(choices, code):
    return next(k for k, v in choices.items() if v == code)


def configuration(c, sol):
    return dict(
        **{k: options[getattr(c, k)] for k, (_, options) in OPTIONS.items()},
        method=caption(METHODS, sol.method),
        quality=caption(QUALITY, sol.quality),
        seed=str(sol.seed),
        bias=str(sol.fixed_bias or ""),
        flux=str(sol.flux),
        source=c.source,
        rdyn="" if c.rdyn_ohm is None else str(c.rdyn_ohm),
        ports=json.dumps(c.ports, ensure_ascii=False),
        budget="512",
        search_seed="2026",
        keep_steps=False,
        pivots="{}",
        order="",
        extra="{}"
    )


def defaults(mode):
    """New editors contain no numeric input, including search settings."""
    config = configuration(Config(), Solver())
    for key, value in config.items():
        if isinstance(value, str):
            try:
                float(value)
            except ValueError:
                continue
            config[key] = ""
    if mode == "sim":
        return dict(config=config, locks=[], values={}, priority=[])
    config["quality"] = "预览"
    config["keep_steps"] = False
    return dict(config=config, rows={})


def candidate_preset(result):
    c = result.config
    inputs = result_inputs(result)
    data = defaults("sim")
    data["config"] = configuration(c, result.solver)
    data["values"].update({k: "" if x is None else str(x) for k, x in inputs.items()})
    data["locks"] = [k for k, x in inputs.items() if x is not None]
    return data


def from_file(path, mode):
    doc = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if doc.get("kind") != "Ketchen" or doc.get("version") not in (
        "1.0.0",
        "1.1.0",
        "1.2.0",
        "1.3.0",
        "1.4.0",
        "1.4.1",
        "1.5.0",
        "1.5.1",
        "1.5.2",
    ):
        raise ValueError("预设类型或版本不匹配")
    e = doc["editor"]
    if "inputs" not in e:
        if ("rows" in e) != (mode == "opt"):
            raise ValueError("请在对应的仿真或优化页面导入。")
        return e
    d = defaults(mode)
    cfg = d["config"] = configuration(Config(**e["config"]), Solver(**e["solver"]))
    if mode == "sim":
        d["values"] = {k: row[0] for k, row in e["inputs"].items()}
        return d
    rows = d["rows"] = {}
    for k, (x, a, b, s) in e["inputs"].items():
        rows[k] = ["范围约束", a, b, s] if a or b or s else ["范围约束", x, x, step(k)]
    goals = []
    extra = {}
    for k, (a, b, g, n, tol, prec) in e["criteria"].items():
        if a or b:
            if k in rows or g:
                extra.setdefault("constraints", {})[k] = [float(x) if x else None for x in (a, b)]
            else:
                rows[k] = ["范围约束", a, b, prec]
        if prec:
            extra.setdefault("precision", {})[k] = float(prec)
        if g:
            goals.append((int(n or 1), k))
            if k in BASE:
                extra.setdefault("goals", {})[k] = [g, float(tol or 0)]
            else:
                rows[k] = [caption(MODES, g), "", "", tol]
    cfg.update(
        order=",".join(k for _, k in sorted(goals, key=lambda x: x[0])),
        budget=e["budget"],
        search_seed=e["seed"],
        keep_steps=e["keep"],
        pivots=e["pivots"],
        extra=json.dumps(extra),
    )
    return d


class Library:
    def __init__(self, directory=DATA_DIR):
        directory.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(directory / "workspace.sqlite3", timeout=4)
        with self.db:
            self.db.execute("CREATE TABLE IF NOT EXISTS settings (key TEXT PRIMARY KEY, value TEXT)")
            self.db.execute(
                """CREATE TABLE IF NOT EXISTS presets
                (id INTEGER PRIMARY KEY AUTOINCREMENT, mode TEXT, name TEXT COLLATE NOCASE,
                 body TEXT, UNIQUE(mode,name))"""
            )

    def setting(self, key):
        row = self.db.execute("SELECT value FROM settings WHERE key=?", (key,)).fetchone()
        return row[0] if row else ""

    def remember(self, key, value):
        with self.db:
            self.db.execute("INSERT OR REPLACE INTO settings VALUES(?,?)", (key, str(value)))

    def entries(self, mode):
        names = self.db.execute(
            "SELECT id,name FROM presets WHERE mode=? ORDER BY id", (mode,)
        ).fetchall()
        return names

    def load(self, item):
        row = self.db.execute("SELECT body FROM presets WHERE id=?", (item,)).fetchone()
        if not row:
            raise ValueError("该预设已删除，请选择其他预设。")
        data = json.loads(row[0])
        return data

    def save(self, mode, name, data, item=None):
        name = name.strip()
        if not name:
            raise ValueError("请输入预设名称。")
        with self.db:
            body = json.dumps(data, ensure_ascii=False)
            if item is None:
                return self.db.execute(
                    "INSERT INTO presets(mode,name,body) VALUES(?,?,?)", (mode, name, body)
                ).lastrowid
            if not self.db.execute(
                "UPDATE presets SET name=?,body=? WHERE mode=? AND id=?", (name, body, mode, item)
            ).rowcount:
                raise ValueError("预设已删除，请另存为新预设。")
            return item

    def delete(self, item):
        with self.db:
            self.db.execute("DELETE FROM presets WHERE id=?", (item,))
