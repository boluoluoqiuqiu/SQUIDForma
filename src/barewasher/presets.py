"""Local presets and appearance. SQLite transactions keep edits atomic."""
import json
import sqlite3
from pathlib import Path
from math import inf
from .fields import MODEL_DEFAULTS, METHODS, QUALITY, SHAPES
from .parameters import BASE, PHI0, DESIGN, OUTPUT, independent_inputs
from .precision import DEFAULT_PRECISION
from .fll import FLL_DEFAULTS

import os
_root = Path(os.environ["LOCALAPPDATA"])
if not _root.is_absolute():
    raise RuntimeError("Invalid LOCALAPPDATA")
DATA_DIR = _root / "SQUIDForma" / __package__



def defaults(mode):
    """New editors contain no numeric input, including search settings."""
    config = MODEL_DEFAULTS.copy()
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


def paper_draft():
    """Vettoliere & Granata, Sensors 24 (2024) 3998, Table 1 and Fig. 4."""
    cfg = dict(method="Langevin 仿真", quality="核验", seed="5489", flux="0.25",
               bias=repr(19 / 9.1), override_L=True, area="2.5")
    # Only the feedback winding, dielectric and FLL use example settings.
    values = {k: BASE[k] for k in ("Nf", "wf", "sf", "gap", "reserve", "h", "er", "fringe")}
    values.update(FLL_DEFAULTS)
    values.update(T=4.2, d=300, D=5000, a=8, Lj=0, L=472 + 705, jw=4,
                  Jc=56.875, cs=62.5, R=9.4, Rd=9.4, en=0.7)
    values["in"] = 2
    return dict(config=cfg, values={k: str(v) for k, v in values.items()},
                locks=list(values), priority=[])


def candidate_preset(result):
    """Freeze one computed design and its actual solver, independent of editor state."""
    cfg, solver = result.config, result.solver

    def caption(choices, code):
        return next(label for label, value in choices.items() if value == code)

    def decimal(value):
        if value is None:
            return ""
        number = float(value)
        return str(int(number)) if number.is_integer() else repr(number)

    config = dict(
        shape=caption(SHAPES, cfg.shape),
        square=cfg.square,
        grounded=cfg.grounded,
        full_plane=cfg.full_plane,
        override_L=cfg.override_L,
        override_Mf=cfg.override_Mf,
        ground=cfg.ground_slit_ph is not None,
        penetration=cfg.london_nm is not None,
        film=cfg.thickness_nm is not None,
        kinetic=bool(cfg.kinetic),
        area=decimal(cfg.area_mm2),
        rdyn=decimal(cfg.rdyn_ohm),
        method=caption(METHODS, solver.method),
        quality=caption(QUALITY, solver.quality),
        seed=str(solver.seed),
        bias=decimal(solver.fixed_bias),
        flux=decimal(solver.flux),
    )
    from .fields import DEPENDENCIES

    config.update({k: decimal(getattr(cfg, k)) for k in DEPENDENCIES})
    values = {key: decimal(result.design[key]) for key in DESIGN}
    return dict(config=config, values=values, locks=independent_inputs(cfg), priority=[])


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
        # Display the current example titles without rewriting users' databases.
        captions = {
            "MATLAB · d 67 / D 366 µm 对照": "方形 · 留边 6 µm",
            "MATLAB · 本征 B ≤ 100 fT/√Hz": "方形 · 本征 B ≤ 100 fT/√Hz",
        }
        used = {n for _, n in names}
        return [(i, captions[n] if n in captions and captions[n] not in used else n) for i, n in names]

    def load(self, item):
        row = self.db.execute("SELECT body FROM presets WHERE id=?", (item,)).fetchone()
        if not row:
            raise ValueError("该预设已删除，请选择其他预设。")
        data = json.loads(row[0])
        # Only load fields used by the current model; preserve user input values.
        if "config" in data:
            data["config"] = {k: v for k, v in data["config"].items() if k in MODEL_DEFAULTS}
        if "rows" in data:
            data["rows"] = {k: v for k, v in data["rows"].items() if k in DESIGN or k in OUTPUT}
        # 1.0.0 stored the display caption. Keep any supplied area unchanged.
        if data.get("config", {}).get("shape") == "正八边形 · 需 Aeff":
            data["config"]["shape"] = "正八边形"
        # Backfill only absent fields in memory. "任意" in a new preset is intentional.
        for key, default in FLL_DEFAULTS.items():
            if "values" in data:
                data["values"].setdefault(key, str(default))
            elif "rows" in data:
                data["rows"].setdefault(
                    key, ["范围约束", str(default), str(default), str(DEFAULT_PRECISION[key])]
                )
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
