"""Desktop application for the Directly-Coupled magnetometer model."""
import os
import sqlite3
import threading
from html import escape
from math import inf, isfinite
from pathlib import Path

from PySide6 import QtCore as C, QtWidgets as W
import qtawesome as qta
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

from .fields import (
    METHODS,
    DC_FIELDS,
    OPTIONS,
    DEPENDENCIES,
    QUALITY,
    GROUPS,
    MODES,
    MODEL_EMPTY_DEFAULTS,
    MODEL_FIELD_HELP,
    fmt,
    number,
)
from .model import Solver, evaluate, settings
from .fll import FLL_DEFAULTS, FLL_KEYS, range_status, static_limits
from .parameters import Config, DESIGN, OUTPUT, PHI0, resolve, COIL_KEYS, COIL_VALUES, BASE
from .precision import DEFAULT_PRECISION, PARAMETERS, conflict_text, NoCommonDomain
from .optimize import Bound, Goal, Problem, SearchResult, prepare_optimization, run_optimization, value
from .presets import Library, defaults, candidate_preset, DATA_DIR
from .report import build_figure, export, layout_spec
from .simulation_inputs import link_simulation, parse_sim_value, PREFERRED_ORDER
from .theme import apply_theme, set_icon, style_plot, DARK, LIGHT

Qt = C.Qt


def application():
    app = W.QApplication.instance() or W.QApplication([])
    app.setApplicationName("Directly-Coupled SQUID")
    app.setStyle("Fusion")
    translator = C.QTranslator(app)
    if translator.load("qtbase_zh_CN", C.QLibraryInfo.path(C.QLibraryInfo.TranslationsPath)):
        app.installTranslator(translator)
        app.translator = translator
    return app


def box(vertical=True, name="", padding=0, spacing=10):
    frame = W.QFrame()
    frame.setObjectName(name)
    layout = (W.QVBoxLayout if vertical else W.QHBoxLayout)(frame)
    layout.setContentsMargins(padding, padding, padding, padding)
    layout.setSpacing(spacing)
    return frame


def label(text, style="", wrap=False):
    widget = W.QLabel(text)
    widget.setObjectName(style)
    widget.setWordWrap(wrap)
    widget.setTextFormat(Qt.PlainText)
    return widget


def button(text, callback, glyph="", style="", tip=""):
    widget = W.QPushButton(text)
    widget.setObjectName(style)
    widget.setCursor(Qt.PointingHandCursor)
    widget.setToolTip(tip or text)
    if glyph:
        widget.setProperty("glyph", glyph)
        set_icon(widget, W.QApplication.instance().property("dark"))
    widget.clicked.connect(lambda checked=False: callback())
    return widget


class Choice(W.QComboBox):
    def __init__(self, choices=()):
        super().__init__()
        self.addItems(list(choices))
        self.setFocusPolicy(Qt.StrongFocus)
        self.setSizeAdjustPolicy(W.QComboBox.AdjustToMinimumContentsLengthWithIcon)

    def wheelEvent(self, event):
        event.ignore()


class Entry(W.QLineEdit):
    focused = C.Signal()

    def focusInEvent(self, event):
        super().focusInEvent(event)
        self.focused.emit()


def read(widget):
    if isinstance(widget, W.QCheckBox):
        return widget.isChecked()
    if isinstance(widget, Choice):
        return widget.currentText()
    return widget.text()


def assign(widget, v):
    if isinstance(widget, W.QCheckBox):
        widget.setChecked(v)
    elif isinstance(widget, Choice):
        widget.setCurrentText(v)
    else:
        widget.setText(v)


def table(headers=()):
    t = W.QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(headers)
    t.verticalHeader().hide()
    t.verticalHeader().setDefaultSectionSize(36)
    t.horizontalHeader().setStretchLastSection(True)
    t.horizontalHeader().setDefaultAlignment(Qt.AlignLeft | Qt.AlignVCenter)
    t.setAlternatingRowColors(True)
    t.setShowGrid(False)
    t.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
    t.setSelectionMode(W.QAbstractItemView.SingleSelection)
    t.setSelectionBehavior(W.QAbstractItemView.SelectRows)
    t.setHorizontalScrollMode(W.QAbstractItemView.ScrollPerPixel)
    return t


def fill(t, headers, rows):
    with C.QSignalBlocker(t):
        t.clearContents()
        t.setColumnCount(len(headers))
        t.setHorizontalHeaderLabels(headers)
        t.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, v in enumerate(row):
                cell = W.QTableWidgetItem(fmt(v))
                cell.setToolTip(fmt(v))
                t.setItem(i, j, cell)
        t.horizontalHeader().setStretchLastSection(False)
        t.resizeColumnsToContents()
        for j in range(len(headers)):
            t.setColumnWidth(j, max(t.columnWidth(j) + 12, 75))
        t.horizontalHeader().setStretchLastSection(True)


class Events(C.QObject):
    completed = C.Signal(str, object)
    progress = C.Signal(str)


class App(W.QMainWindow):
    def __init__(self, directory=DATA_DIR):
        super().__init__()
        self.lib = Library(directory)
        self.dark = self.lib.setting("theme") == "dark"
        self.set_theme()
        from . import __version__

        self.setWindowTitle(f"Directly-Coupled SQUID  ·  低温直耦磁强计设计  v{__version__}")
        self.setWindowIcon(qta.icon("fa5s.wave-square", color="#2479d7"))
        self.resize(1370, 885)
        self.setMinimumSize(910, 610)
        self.busy = self.loading = False
        self.cancel = threading.Event()
        self.events = Events()
        self.events.completed.connect(self.completed)
        self.events.progress.connect(self.status)
        self.timer = C.QTimer(self, singleShot=True, interval=410)
        self.timer.timeout.connect(self.refresh)
        self.sim = self.search = None
        self.candidate_index = 0
        self.draft_name = ""
        self.plots = []
        self.fields, self.locks, self.estimates, self.rows = {}, {}, {}, {}
        self.configs, self.pickers, self.input_tabs, self.fll_editor = {}, {}, {}, {}
        self.dirty = dict(sim=False, opt=False)
        self.last_conflict = None
        self.priority = []
        self.active = {}
        self.nav = []
        root = box(name="workspace", spacing=0)
        self.setCentralWidget(root)
        top = box(False, "top", 12, 7)
        top.layout().setContentsMargins(23, 11, 20, 11)
        logo = label("")
        logo.setPixmap(self.windowIcon().pixmap(31, 31))
        top.layout().addWidget(logo)
        top.layout().addWidget(label("Directly-Coupled SQUID", "brand"))
        top.layout().addSpacing(24)
        for i, (caption, glyph) in enumerate(
            [("数值仿真", "wave-square"), ("多目标优化", "sliders-h"), ("结果查看", "chart-line")]
        ):
            nav = button(caption, lambda n=i: self.navigate(n), glyph, "nav")
            nav.setCheckable(True)
            self.nav.append(nav)
            top.layout().addWidget(nav)
        top.layout().addStretch()
        self.appearance = button("", self.toggle_theme, tip="切换浅色与深色主题")
        top.layout().addWidget(self.appearance)
        self.theme_caption()
        root.layout().addWidget(top)
        area = box(False, "workspace", 16)
        root.layout().addWidget(area, 1)
        self.split = W.QSplitter()
        self.split.setHandleWidth(14)
        self.split.setChildrenCollapsible(False)
        area.layout().addWidget(self.split)
        self.pages = W.QStackedWidget()
        self.split.addWidget(self.pages)
        side = box(True, "card", 17, 11)
        side.setMinimumWidth(235)
        side.setMaximumWidth(445)
        side.layout().addWidget(label("参数与参考", "title"))
        self.info = W.QTextBrowser()
        self.info.setMinimumWidth(160)
        side.layout().addWidget(self.info)
        self.split.addWidget(side)
        self.split.setStretchFactor(0, 1)
        self.split.setStretchFactor(1, 0)
        self.split.setSizes([1030, 300])
        footer = box(False, "status", 8)
        footer.layout().setContentsMargins(20, 7, 18, 7)
        self.status_label = label("就绪")
        self.status_label.setSizePolicy(W.QSizePolicy.Ignored, W.QSizePolicy.Preferred)
        footer.layout().addWidget(self.status_label, 1)
        self.progress = W.QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setFixedWidth(130)
        self.progress.hide()
        footer.layout().addWidget(self.progress)
        self.stop = button("取消运行", self.cancel.set, "stop")
        footer.layout().addWidget(self.stop)
        self.stop.hide()
        footer.layout().addWidget(label("Directly-Coupled  ·  对称 dc SQUID", "muted"))
        root.layout().addWidget(footer)
        self.loading = True
        for mode in ("sim", "opt"):
            self.pages.addWidget(self.editor(mode))
            self.populate(mode, self.lib.setting(mode))
            item = self.pickers[mode].currentData()
            self.restore(mode, self.lib.load(item) if item else defaults(mode))
        self.pages.addWidget(self.results_page())
        self.loading = False
        self.navigate(0)
        self.refresh()

    def set_theme(self):
        W.QApplication.instance().setProperty("dark", self.dark)
        apply_theme(self.dark)

    def theme_caption(self):
        self.appearance.setText("浅色模式" if self.dark else "深色模式")
        self.appearance.setProperty("glyph", "sun" if self.dark else "moon")
        set_icon(self.appearance, self.dark)

    def toggle_theme(self):
        self.dark = not self.dark
        self.setUpdatesEnabled(False)
        try:
            self.set_theme()
        finally:
            self.setUpdatesEnabled(True)
        self.theme_caption()
        self.lib.remember("theme", "dark" if self.dark else "light")
        self.describe(*self.help_content)
        current = self.plot_choice.currentIndex()
        self.render_design()
        self.plot_choice.setCurrentIndex(current)

    def navigate(self, index):
        self.pages.setCurrentIndex(index)
        for i, b in enumerate(self.nav):
            b.setChecked(i == index)
        self.last_conflict = None
        if index < 2:
            mode = ("sim", "opt")[index]
            self.tab_help(mode)
            self.timer.start()
        else:
            self.parameter("B")
            self.draw_plot()

    def status(self, text, warning=False):
        headline = text.splitlines()[0] if text else "就绪"
        self.status_label.setText(
            self.status_label.fontMetrics().elidedText(
                headline, Qt.ElideRight, max(230, self.status_label.width() - 10)
            )
        )
        self.status_label.setToolTip(text)
        self.status_label.setObjectName("warning" if warning else "")
        self.status_label.style().unpolish(self.status_label)
        self.status_label.style().polish(self.status_label)

    def describe(self, title, sections):
        self.help_content = title, sections
        colors = DARK if self.dark else LIGHT
        html = f'<h3 style="color:{colors["primary"]}">{escape(title)}</h3>'
        for heading, content in sections:
            if content:
                html += f'<p style="margin-top:18px;color:{colors["muted"]}"><b>{escape(heading)}</b></p>'
                html += (
                    '<p style="margin-top:5px;line-height:135%">'
                    + escape(str(content)).replace("\n", "<br>")
                    + "</p>"
                )
        self.info.setHtml(html)
        self.info.verticalScrollBar().setValue(0)

    def parameter(self, key, optimized=False):
        spec = PARAMETERS[key]
        self.describe(
            spec.label,
            [
                ("符号与单位", spec.symbol + "   ·   " + spec.unit),
                ("含义", spec.meaning),
                ("本行默认步长 / 容差", str(DEFAULT_PRECISION[key]) if optimized else ""),
                ("计算关系", spec.formula),
                ("参考来源", spec.source),
            ],
        )

    def model_help(self, mode, key, caption):
        desc, unit, scope = MODEL_FIELD_HELP[key]
        default = defaults(mode)["config"][key]
        if isinstance(default, bool):
            default = "勾选" if default else "未勾选"
        self.describe(
            caption,
            [
                ("含义", desc),
                ("单位", unit),
                ("默认值", default or MODEL_EMPTY_DEFAULTS.get(key, "留空")),
                ("生效条件", scope),
            ],
        )

    def editor(self, mode):
        page = box(name="workspace", spacing=10)
        bar = box(False, "card", 10, 7)
        preset_title = label("  参数预设", "muted")
        preset_title.setSizePolicy(W.QSizePolicy.Maximum, W.QSizePolicy.Preferred)
        bar.layout().addWidget(preset_title)
        picker = Choice()
        picker.setMinimumWidth(166)
        picker.setMaximumWidth(330)
        picker.currentTextChanged.connect(picker.setToolTip)
        self.pickers[mode] = picker
        bar.layout().addWidget(picker, 1)
        picker.activated.connect(lambda i: self.load_preset(mode, i))
        bar.layout().addWidget(
            button(
                "加载",
                lambda: self.load_preset(mode, picker.currentIndex()),
                "folder-open",
                tip="重新加载选中的预设",
            )
        )
        bar.layout().addWidget(
            button("保存", lambda: self.manage(mode, "save"), "save", tip="保存当前参数、模型设置和输入状态")
        )
        more = button("", lambda: None, "ellipsis-h", tip="另存为、重命名或删除预设")
        menu = W.QMenu(more)
        for action, caption in [
            ("new", "新建 · 空白输入"),
            ("copy", "另存为新预设"),
            ("rename", "重命名"),
            ("delete", "删除预设"),
        ]:
            menu.addAction(caption, lambda checked=False, a=action: self.manage(mode, a))
        more.setMenu(menu)
        bar.layout().addWidget(more)
        bar.layout().addStretch()
        bar.layout().addWidget(
            button("运行仿真" if mode == "sim" else "核对并优化", lambda: self.run(mode), "play", "primary")
        )
        page.layout().addWidget(bar)
        tabs = W.QTabWidget()
        self.input_tabs[mode] = tabs
        page.layout().addWidget(tabs, 1)
        groups = [
            ("垫圈与 Pickup", GROUPS[0][1]),
            ("反馈绕组", GROUPS[1][1]),
            ("结与读出", GROUPS[2][1] + GROUPS[3][1]),
        ]
        if mode == "opt":
            groups.append(("性能参数", [k for k in OUTPUT if k not in FLL_KEYS]))
        for title, keys in groups:
            tabs.addTab(self.parameters_table(mode, keys), title)
        self.fll_editor[mode] = self.fll_tab(mode)
        tabs.addTab(self.fll_editor[mode], "FLL 量程")
        tabs.addTab(self.model_tab(mode), "模型与工作点" if mode == "sim" else "模型与预算")
        tabs.currentChanged.connect(lambda _: self.tab_help(mode))
        return page

    def fll_tab(self, mode):
        panel = box(name="workspace", spacing=7)
        panel.keys = list(FLL_DEFAULTS) + (list(FLL_KEYS) if mode == "opt" else [])
        hint = "采集卡填写乘三前的电压噪声（nV/√Hz）。±1.25 V 输出填 1.25。" "反馈电阻噪声请计入读出等效噪声。"
        if mode == "opt":
            hint = "要扩大实际量程并保留系统灵敏度，可设闭环增益比 ≥ 1，同时限制系统磁场白噪声。固定硬件请填相同上下界。"
        panel.layout().setContentsMargins(9, 8, 9, 8)
        panel.layout().addWidget(label(hint, "muted", True))
        inputs = self.parameters_table(mode, panel.keys)
        panel.layout().addWidget(inputs, 1)
        if mode == "sim":
            inputs.setMaximumHeight(189)
            self.live_fll = label("", "value", True)
            panel.layout().addWidget(self.live_fll)
            self.live_values = self.fll_table()
            panel.layout().addWidget(self.live_values, 2)
        return panel

    def fll_table(self):
        t = table()
        t.currentCellChanged.connect(lambda row, *_: self.parameter(FLL_KEYS[row]) if row >= 0 else None)
        return t

    def show_fll(self, t, summary, values=None, message=""):
        values = values or {}
        rows = [[OUTPUT[k].label, OUTPUT[k].symbol, values.get(k), OUTPUT[k].unit] for k in FLL_KEYS]
        fill(t, ["量程参数", "符号", "数值", "单位"], rows)
        t.horizontalHeader().setStretchLastSection(False)
        t.horizontalHeader().setSectionResizeMode(0, W.QHeaderView.Stretch)
        t.horizontalHeader().setMinimumSectionSize(114)
        t.setColumnWidth(2, 155)
        if "match" in values:
            message = (
                f"{range_status(values)}    ·    增益比 {values['match']:.5g}    ·    "
                f"匹配电阻 {values['Rmatch']:.6g} Ω"
            )
            if values["span"] < 1:
                message += "    ·    1 Hz 带宽下门槛超过满量程"
        summary.setText(message)
        warn = values.get("match", 1.0) < 1.0 - 1e-14 or values.get("span", 1.0) < 1.0
        summary.setObjectName("warning" if warn else "value")
        summary.style().polish(summary)

    def preview_fll(self, state, cfg, solver):
        if self.input_tabs["sim"].currentWidget() is not self.fll_editor["sim"]:
            return
        if state.message:
            self.show_fll(self.live_values, self.live_fll, message="请先核对输入参数。")
            return
        try:
            if solver.method == "fit":
                values = evaluate(state.values, cfg, solver, include_series=False).values
                message = ""
            else:
                d, g = resolve(state.values, cfg)
                values = static_limits(d, {"If": 1e18 * PHI0 / d["Mf"], "BF": 1e15 * PHI0 / g["A"]})
                message = "已按反馈回路更新。运行 Langevin 仿真后可查看其余结果。"
            self.show_fll(self.live_values, self.live_fll, values, message)
        except (ValueError, ArithmeticError) as exc:
            self.show_fll(self.live_values, self.live_fll, message=str(exc))

    def tab_help(self, mode):
        tabs = self.input_tabs[mode]
        if tabs.currentIndex() == tabs.count() - 1:
            self.model_help(mode, "method", "计算方式")
        else:
            self.parameter(tabs.currentWidget().keys[0], mode == "opt")
            if tabs.currentWidget() is self.fll_editor[mode]:
                self.timer.start()

    def parameters_table(self, mode, keys):
        sim = mode == "sim"
        headers = ["参数", "单位"] + (["输入值", "锁定", "本次取值"] if sim else ["角色", "下界 / 目标", "上界", "步长 / 容差"])
        t = table(headers)
        t.keys = keys
        t.setAlternatingRowColors(False)
        t.setSelectionMode(W.QAbstractItemView.NoSelection)
        t.setRowCount(len(keys))
        t.verticalHeader().setDefaultSectionSize(44)
        widths = [238, 92, 196, 68, 150] if sim else [220, 91, 150, 124, 112, 118]
        for col, width in enumerate(widths):
            t.setColumnWidth(col, width)
        for i, key in enumerate(keys):
            spec = PARAMETERS[key]
            show = lambda k=key: self.parameter(k, not sim)
            link = button(spec.heading, show, style="link", tip=spec.heading + " · 查看含义和文献")
            t.setColumnWidth(0, max(t.columnWidth(0), link.sizeHint().width() + 15))
            t.setCellWidget(i, 0, link)
            t.setCellWidget(i, 1, label(spec.unit, "unit"))
            if sim:
                edit = Entry()
                self.fields[key] = edit
                edit.focused.connect(show)
                edit.textEdited.connect(lambda _, k=key: self.edit_sim(k))
                edit.editingFinished.connect(lambda: self.changed("sim", False))
                lock = W.QCheckBox()
                lock.setToolTip("锁定后只使用该输入值")
                lock.toggled.connect(lambda _: self.changed("sim"))
                self.locks[key] = lock
                self.estimates[key] = label("", "value")
                widgets = [edit, lock, self.estimates[key]]
            else:
                role = Choice(MODES)
                role.setToolTip("任意表示不指定约束和步长。范围包含上下端点。")
                widgets = [role, Entry(), Entry(), Entry()]
                self.rows[key] = widgets
                role.currentTextChanged.connect(lambda _, k=key: self.role_changed(k))
                for edit in widgets[1:]:
                    edit.focused.connect(show)
                    edit.textEdited.connect(lambda _: self.changed("opt"))
            for col, widget in enumerate(widgets, 2):
                cell = box(False, "cell", padding=5)
                cell.layout().setContentsMargins(5, 2, 5, 2)
                if isinstance(widget, W.QCheckBox):
                    cell.layout().setAlignment(Qt.AlignCenter)
                cell.layout().addWidget(widget)
                t.setCellWidget(i, col, cell)
        return t

    def model_tab(self, mode):
        scroll = W.QScrollArea()
        scroll.setWidgetResizable(True)
        panel = box(padding=16)
        scroll.setWidget(panel)
        grid = W.QGridLayout()
        grid.setHorizontalSpacing(22)
        grid.setVerticalSpacing(8)
        panel.layout().addLayout(grid)
        fields = [
            ("method", "计算方式", METHODS),
            ("quality", "数值档位", QUALITY),
            ("seed", "随机种子 · 1", None),
            ("area", "系统 Aeff 覆盖 · mm²", None),
            ("rdyn", "经验实测 R_dyn · Ω", None),
            ("bias", "指定偏置 I_b/I₀", None),
            ("flux", "工作磁通 Φa/Φ₀", None),
        ]
        if mode == "opt":
            fields.extend([("budget", "搜索采样预算", None), ("keep_steps", "保持独立量指定步长", True)])
        fields += [
            (k, title, True)
            for k, title in (
                ("square", "正方形结"),
                ("override_L", "用输入 L"),
                ("override_Mf", "手动系统 |Mf| · 停用标准绕组"),
            )
        ]
        fields.extend(OPTIONS)
        self.configs[mode] = {}
        for i, (key, title, options) in enumerate(fields):
            row, col = divmod(i, 2)
            show = lambda k=key, t=title: self.model_help(mode, k, t)
            link = button(title, show, style="link")
            if options is True:
                widget = W.QCheckBox()
                widget.toggled.connect(lambda _: self.changed(mode))
            elif options:
                widget = Choice(options)
                widget.currentTextChanged.connect(lambda _: self.changed(mode))
            else:
                widget = Entry()
                widget.focused.connect(show)
                widget.textEdited.connect(lambda _: self.changed(mode))
            self.configs[mode][key] = widget
            widget.setMinimumWidth(180)
            grid.addWidget(link, 2 * row, col)
            grid.addWidget(widget, 2 * row + 1, col)
        panel.layout().addStretch()
        return scroll

    def populate(self, mode, select):
        picker = self.pickers[mode]
        if mode == "sim":
            self.draft_name = ""
        picker.clear()
        for item, name in self.lib.entries(mode):
            picker.addItem(name, item)
        index = picker.findData(int(select)) if select else -1
        picker.setCurrentIndex(index if index >= 0 else (0 if picker.count() else -1))
        picker.setPlaceholderText("新建预设")
        picker.setToolTip(picker.currentText())
        self.active[mode] = picker.currentData()

    def snapshot(self, mode):
        data = dict(config={k: read(w) for k, w in self.configs[mode].items()})
        if mode == "sim":
            data.update(
                values={k: e.text() for k, e in self.fields.items()},
                locks=[k for k, w in self.locks.items() if w.isChecked()],
                priority=self.priority,
            )
        else:
            data["rows"] = {k: [read(w) for w in row] for k, row in self.rows.items()}
        return data

    def restore(self, mode, data):
        previous = self.loading
        self.loading = True
        try:
            cfg = defaults(mode)["config"] | data["config"]
            for key, w in self.configs[mode].items():
                assign(w, cfg[key])
            if mode == "sim":
                self.priority = list(data["priority"])
                for key, e in self.fields.items():
                    e.setText(data["values"].get(key, ""))
                    self.locks[key].setChecked(key in data["locks"])
            else:
                for key, widgets in self.rows.items():
                    values = data["rows"].get(key, ["任意", "", "", ""])
                    for w, v in zip(widgets, values):
                        assign(w, v)
                    self.role_changed(key)
            self.dirty[mode] = False
            self.last_conflict = None
        finally:
            self.loading = previous
        self.timer.start()

    def load_preset(self, mode, index):
        picker = self.pickers[mode]
        item = picker.itemData(index)
        if item is None:
            self.status("请先保存一份预设。", True)
            return
        if (
            self.dirty[mode]
            and W.QMessageBox.question(self, "加载预设", "加载后会替换当前尚未保存的输入，继续加载吗？") != W.QMessageBox.Yes
        ):
            picker.setCurrentIndex(picker.findData(self.active[mode]))
            return
        try:
            self.restore(mode, self.lib.load(item))
            if mode == "sim":
                self.draft_name = ""
                picker.setPlaceholderText("新建预设")
            picker.setCurrentIndex(index)
            self.active[mode] = item
            self.lib.remember(mode, item)
            self.status("已加载 " + picker.currentText())
        except (ValueError, sqlite3.Error) as exc:
            self.error(exc)

    def suggested_name(self, title):
        picker = self.pickers["sim"]
        name = title
        number = 1
        while name and picker.findText(name) >= 0:
            number += 1
            name = f"{title} ({number})"
        return name

    def manage(self, mode, action):
        picker = self.pickers[mode]
        item, name = picker.currentData(), picker.currentText()
        try:
            if action == "new":
                if (
                    self.dirty[mode]
                    and W.QMessageBox.question(self, "新建预设", "放弃当前未保存的修改并新建吗？") != W.QMessageBox.Yes
                ):
                    return
                self.restore(mode, defaults(mode))
                self.active[mode] = None
                self.dirty[mode] = True
                if mode == "sim":
                    self.draft_name = ""
                picker.setCurrentIndex(-1)
                picker.setPlaceholderText("新建预设 · 未保存")
                self.refresh()
                self.status("已新建草稿，点击保存可命名。")
                return
            if action == "delete":
                if item is None:
                    return
                if W.QMessageBox.question(self, "删除预设", f"确定删除「{name}」吗？当前输入仍可另存。") != W.QMessageBox.Yes:
                    return
                self.lib.delete(item)
                self.populate(mode, None)
                picker.setCurrentIndex(-1)
                self.active[mode] = None
                self.dirty[mode] = True
                self.lib.remember(mode, "")
                self.status("已删除 " + name)
                return
            if action == "rename" and item is None:
                return
            if item is None or action in {"copy", "rename"}:
                suggestion = (
                    self.suggested_name(self.draft_name) if mode == "sim" and item is None else ""
                )
                name, ok = W.QInputDialog.getText(
                    self,
                    "重命名" if action == "rename" else "另存为新预设",
                    "预设名称",
                    text=name if action == "rename" else suggestion,
                )
                if not ok:
                    return
            if action == "copy":
                item = None
            data = self.lib.load(item) if action == "rename" else self.snapshot(mode)
            item = self.lib.save(mode, name, data, item)
            self.lib.remember(mode, item)
            self.populate(mode, item)
            if action != "rename":
                self.dirty[mode] = False
            self.status(("已重命名为 " if action == "rename" else "已保存 ") + name)
        except sqlite3.IntegrityError:
            self.error("该名称已使用，请换一个名称。")
        except (ValueError, sqlite3.Error) as exc:
            self.error(exc)

    def changed(self, mode, dirty=True):
        if not self.loading:
            self.dirty[mode] |= dirty
            self.timer.start()

    def edit_sim(self, key):
        if key in self.priority:
            self.priority.remove(key)
        self.priority.append(key)
        self.changed("sim")

    def role_changed(self, key):
        role, lo, hi, precision = self.rows[key]
        mode = MODES[role.currentText()]
        for widget, enabled in (
            (lo, mode in {"bound", "near"}),
            (hi, mode == "bound"),
            (precision, mode != "ignore"),
        ):
            widget.setEnabled(enabled)
            if not enabled:
                widget.clear()
            widget.setPlaceholderText("任意" if mode == "ignore" else "" if enabled else "—")
        if mode != "ignore" and not precision.text():
            precision.setText(str(DEFAULT_PRECISION[key]))
        self.changed("opt")

    def configuration(self, mode):
        v = {k: read(w) for k, w in self.configs[mode].items()}
        numeric = METHODS[v["method"]] == "langevin"

        def optional(key):
            return number(v[key]) if v[key].strip() else None

        layers = {key: optional(key) if v[flag] else None for key, flag in DEPENDENCIES.items()}
        for flag, key, caption in (
            ("ground", "ground_slit_ph", "局部地平面的缝电感"),
            ("film", "thickness_nm", "垫圈金属厚度"),
            ("penetration", "london_nm", "垫圈穿透深度"),
        ):
            if v[flag] and layers[key] is None:
                raise ValueError("请填写" + caption + "，或关闭对应选项。")
        if v["kinetic"] and not (layers["kinetic_ph"] or layers["squares"]):
            raise ValueError("请填写提取 Lk 或薄膜等效方块数。")
        cfg = Config(
            reverse=v["reverse"],
            source=v["source"].strip(),
            **{
                k: (
                    0.0
                    if k == "mfp_ph" and v["override_Mf"]
                    else (optional(k) or 0.0)
                    if k in ("mutual_ph", "mfp_ph")
                    else optional(k)
                )
                for k in DC_FIELDS
            },
            square=v["square"],
            grounded=v["grounded"],
            full_plane=v["full_plane"],
            override_L=v["override_L"],
            override_Mf=v["override_Mf"],
            **layers,
            area_mm2=optional("area"),
            rdyn_ohm=None if numeric else optional("rdyn"),
        )
        solver = Solver(
            METHODS[v["method"]],
            QUALITY[v["quality"]],
            int(v["seed"]) if numeric else 5489,
            optional("bias") if numeric else None,
            number(v["flux"]) if numeric else 0.25,
        )
        return cfg, solver

    def linked(self, cfg, solver):
        locked, hints = {}, {}
        for key, manual in (("Mf", cfg.override_Mf), ("L", cfg.override_L)):
            if manual and not self.locks[key].isChecked():
                raise ValueError(f"已选择外部 {key}，请在参数表填写系统值并锁定该行。")
        order = dict.fromkeys((*reversed(self.priority), *PREFERRED_ORDER, *self.fields))
        for k in order:
            if cfg.override_Mf and k in COIL_KEYS:
                continue
            raw = self.fields[k].text()
            try:
                v = parse_sim_value(raw)
            except ValueError:
                raise ValueError(f"{DESIGN[k].symbol} 需要一个具体数值。") from None
            if k in FLL_DEFAULTS and (v is None or not isfinite(v) or v <= 0):
                raise ValueError(f"{DESIGN[k].heading} 须填正有限数，单位 {DESIGN[k].unit}。")
            if k == "Rd" and solver.method == "fit" and v is not None and v != inf:
                raise ValueError("有限 Rd 请切换至 Langevin，经验法需留空或填 inf。")
            if k == "Rd" and v is None:
                v = inf
            if self.locks[k].isChecked():
                if v is None:
                    raise ValueError(f"{DESIGN[k].symbol} 已锁定，请填写数值。")
                locked[k] = v
            elif v is not None and (k in PREFERRED_ORDER or k in self.priority):
                hints[k] = v
        state = link_simulation(locked, hints, cfg, solver)
        conflicts = set().union(*(c.inputs for c in state.conflicts.values()))
        for key, edit in self.fields.items():
            v = state.values.get(key)
            self.estimates[key].setText(fmt(v))
            if edit.property("conflict") != (key in conflicts) or edit.property("locked") != (
                key in locked
            ):
                edit.setProperty("conflict", key in conflicts)
                edit.setProperty("locked", key in locked)
                edit.style().unpolish(edit)
                edit.style().polish(edit)
            if (
                v is not None
                and not state.conflicts
                and key not in locked
                and not edit.hasFocus()
                and (key != "Rd" or edit.text().strip() or v != inf)
            ):
                short = f"{v:.16g}"
                edit.setText(short if float(short) == v else repr(float(v)))
                edit.setCursorPosition(0)
                edit.setToolTip(edit.text())
        return state

    def opt_inputs(self, preview=False):
        constraints, goals = {}, []
        for key, (role, lo, hi, precision) in self.rows.items():
            if self.configs["opt"]["override_Mf"].isChecked() and key in (*COIL_KEYS, *COIL_VALUES):
                continue
            mode = MODES[role.currentText()]
            if (
                key in ("Mf", "L")
                and self.configs["opt"]["override_" + key].isChecked()
                and (
                    mode == "ignore" or (mode == "bound" and not (lo.text().strip() or hi.text().strip()))
                )
            ):
                raise ValueError(f"已选择外部 {key}，请明确指定范围、固定值或优化目标。")
            if mode == "ignore":
                continue
            try:
                step = number(precision.text()) if precision.text().strip() else DEFAULT_PRECISION[key]
                if mode == "bound":
                    if key == "Rd" and not (lo.text().strip() or hi.text().strip()):
                        lower = upper = inf
                    else:
                        lower = number(lo.text()) if lo.text().strip() else -inf
                        upper = number(hi.text()) if hi.text().strip() else inf
                    constraints[key] = Bound(lower, upper, step=step)
                else:
                    target = number(lo.text()) if mode == "near" and lo.text().strip() else None
                    if mode == "near" and target is None and not preview:
                        raise ValueError("请填写目标值。")
                    goals.append(Goal(key, mode, target, step))
            except NoCommonDomain as exc:
                raise NoCommonDomain(f"{PARAMETERS[key].symbol} 的上下界没有公共域。") from exc
            except ValueError as exc:
                raise ValueError(f"{PARAMETERS[key].symbol} 输入无效。{exc}") from exc
        return constraints, goals

    def refresh(self):
        index = self.pages.currentIndex()
        if self.busy or self.loading or index > 1:
            return
        mode = ("sim", "opt")[index]
        fields = self.configs[mode]
        numeric = METHODS[read(fields["method"])] == "langevin"
        for k in ("quality", "seed", "bias", "flux"):
            fields[k].setEnabled(numeric)
        fields["rdyn"].setEnabled(not numeric)
        manual = fields["override_Mf"].isChecked()
        fields["mfp_ph"].setEnabled(not manual)
        if mode == "sim":
            for key in COIL_KEYS:
                self.fields[key].setEnabled(not manual)
                self.locks[key].setEnabled(not manual)
        else:
            for key in (*COIL_KEYS, *COIL_VALUES):
                role, lo, hi, prec = self.rows[key]
                role.setEnabled(not manual)
                code = MODES[role.currentText()]
                lo.setEnabled(not manual and code in ("bound", "near"))
                hi.setEnabled(not manual and code == "bound")
                prec.setEnabled(not manual and code != "ignore")
        for k, flag in DEPENDENCIES.items():
            fields[k].setEnabled(fields[flag].isChecked())
        try:
            cfg, solver = self.configuration(mode)
            if mode == "sim":
                state = self.linked(cfg, solver)
                self.preview_fll(state, cfg, solver)
                message = state.message
                if not state.conflicts:
                    self.last_conflict = None
                    self.status(message or "参数联动就绪", bool(message))
                    return
            else:
                bounds, goals = self.opt_inputs(True)
                _, conflicts = Problem(bounds, goals, cfg, solver, free_unset=True).preview()
                message = (
                    conflict_text(conflicts, {k: (b.lo, b.hi) for k, b in bounds.items()})
                    if conflicts
                    else ""
                )
                if not message:
                    self.last_conflict = None
                    self.status("区间核对就绪")
                    return
        except NoCommonDomain as exc:
            message = str(exc)
        except (ValueError, ArithmeticError) as exc:
            if mode == "sim":
                self.show_fll(self.live_values, self.live_fll, message=str(exc))
            self.status(str(exc), True)
            return
        self.status(message, True)
        if self.last_conflict != message:
            self.last_conflict = message
            W.QMessageBox.warning(self, "关联参数没有公共域", message)

    def error(self, exc):
        self.status(str(exc), True)
        W.QMessageBox.warning(self, "检查输入或运行设置", str(exc))

    def run(self, mode):
        if self.busy:
            return
        if mode == "sim" and not any(w.text().strip() for w in self.fields.values()):
            self.error(ValueError("请先填写仿真参数或加载个人预设。"))
            return
        if mode == "opt" and not any(row[0].currentText() != "任意" for row in self.rows.values()):
            self.error(ValueError("请先设置搜索范围或优化目标。"))
            return
        for key, title in (("budget", "搜索预算"), ("search_seed", "搜索种子")):
            if mode == "opt" and key in self.configs[mode] and not self.configs[mode][key].text().strip():
                self.error(ValueError("请填写" + title))
                return
        self.timer.stop()
        self.cancel.clear()
        try:
            cfg, solver = self.configuration(mode)
            if mode == "sim":
                state = self.linked(cfg, solver)
                if state.message:
                    raise ValueError(state.message)
                self.spawn("sim", lambda: evaluate(state.values, cfg, solver, cancel=self.cancel.is_set))
            else:
                bounds, goals = self.opt_inputs()
                budget = int(self.configs[mode]["budget"].text())
                if not 4 <= budget <= 8192:
                    raise ValueError("搜索采样预算须在 4–8192 之间。")
                keep = self.configs["opt"]["keep_steps"].isChecked()
                self.spawn(
                    "review",
                    lambda: prepare_optimization(
                        bounds,
                        goals,
                        cfg,
                        solver,
                        budget=budget,
                        cancel=self.cancel.is_set,
                        keep_steps=keep,
                        free_unset=True,
                        precision=DEFAULT_PRECISION,
                        progress=self.events.progress.emit,
                    ),
                )
        except (ValueError, ArithmeticError) as exc:
            self.error(exc)

    def set_busy(self, active, cancellable=True):
        self.busy = active
        self.stop.setVisible(active and cancellable)
        self.progress.setVisible(active)
        self.appearance.setEnabled(not active)
        self.pages.setEnabled(not active)
        for nav in self.nav:
            nav.setEnabled(not active)

    def spawn(self, kind, work):
        self.set_busy(True, kind != "export")
        self.status(
            {
                "sim": "正在仿真…",
                "review": "正在核对实际搜索范围…",
                "opt": "正在优化…",
                "export": "正在导出…",
            }[kind]
        )

        def task():
            try:
                result = work()
            except Exception as exc:
                result = exc
            self.events.completed.emit(kind, result)

        threading.Thread(target=task, daemon=True).start()

    def review(self, plan):
        dialog = W.QDialog(self)
        dialog.setWindowTitle("核对实际搜索区间")
        available = self.screen().availableGeometry()
        dialog.resize(min(1090, available.width() - 40), min(690, available.height() - 65))
        layout = W.QVBoxLayout(dialog)
        policy = "保持独立量指定步长" if plan.problem.keep_steps else "自动折算步长（复合量按局部变化估算）"
        layout.addWidget(label(policy + "。步长后括号内为来源。等式反算量不强制落格。", "muted", True))
        warning = plan.problem.review_warning
        if warning:
            text = W.QPlainTextEdit(warning + "\n可返回修改，或按下表范围搜索参考设计。所有原约束均用于核对偏差。")
            text.setReadOnly(True)
            text.setMaximumHeight(125)
            layout.addWidget(text)
        if plan.settings.get("slit_note"):
            layout.addWidget(label(plan.settings["slit_note"], "muted", True))
        if plan.settings.get("external_note"):
            layout.addWidget(label(plan.settings["external_note"], "warning", True))
        t = table()
        fill(
            t,
            ["参数", "符号", "单位", "原输入 / 目标", "实际区间 / 取值", "使用方式"],
            [row[1:] for row in plan.review_rows()],
        )
        layout.addWidget(t, 1)
        actions = W.QHBoxLayout()
        actions.addStretch()
        actions.addWidget(button("返回修改", dialog.reject))
        actions.addWidget(button("搜索参考设计" if warning else "开始优化", dialog.accept, "play", "primary"))
        layout.addLayout(actions)
        return dialog.exec() == W.QDialog.Accepted

    def completed(self, kind, result):
        self.set_busy(False)
        if isinstance(result, InterruptedError) or (kind != "export" and self.cancel.is_set()):
            self.status("已取消运行。")
        elif isinstance(result, Exception):
            self.error(result)
        elif kind == "review":
            if isinstance(result, SearchResult):
                self.error(result.message)
            elif self.review(result):
                self.spawn("opt", lambda: run_optimization(result, progress=self.events.progress.emit))
            else:
                self.status("已返回参数设置。")
        elif kind == "export":
            self.status("已保存至 " + str(result))
            if (
                os.name == "nt"
                and W.QMessageBox.question(self, "导出完成", f"{result}\n\n打开导出目录？") == W.QMessageBox.Yes
            ):
                os.startfile(result)
        else:
            if kind == "sim":
                self.sim = result
            else:
                self.search = result
                self.candidate_index = 0
            show_range = (
                kind == "sim" and self.input_tabs["sim"].currentWidget() is self.fll_editor["sim"]
            )
            self.navigate(2)
            self.result_mode.setCurrentIndex(0 if kind == "sim" else 1)
            self.render()
            if show_range:
                self.out_tabs.setCurrentIndex(self.fll_index)
                self.parameter("BmaxA")
            self.status(
                "仿真完成。" if kind == "sim" else result.message,
                kind == "opt" and result.status != "feasible",
            )

    def use_candidate(self, save_only):
        index = self.candidates.currentIndex()
        search = self.search
        if (
            self.busy
            or self.result_mode.currentIndex() != 1
            or not search
            or not 0 <= index < len(search.designs)
        ):
            return
        result = search.designs[index]
        reference = search.status != "feasible"
        title = ("参考设计" if reference else "优化候选") + f" {index+1}"
        if reference:
            title += "（未通过约束）"
        data = candidate_preset(result)
        picker = self.pickers["sim"]
        if save_only:
            name, ok = W.QInputDialog.getText(
                self, "存为仿真预设", title + " · 预设名称", text=self.suggested_name(title)
            )
            if not ok:
                return
            try:
                item = self.lib.save("sim", name, data)
            except sqlite3.IntegrityError:
                self.error("该仿真预设名称已使用，请换一个名称。")
                return
            except (ValueError, sqlite3.Error) as exc:
                self.error(exc)
                return
            with C.QSignalBlocker(picker):
                previous = picker.currentIndex()
                picker.addItem(name.strip(), item)
                picker.setCurrentIndex(previous)
            self.status(f"已将{title}保存为仿真预设「{name.strip()}」。", reference)
            return
        if (
            self.dirty["sim"]
            and W.QMessageBox.question(
                self,
                "导入数值仿真",
                f"导入{title}将替换尚未保存的仿真输入，继续吗？",
                W.QMessageBox.Yes | W.QMessageBox.No,
                W.QMessageBox.No,
            )
            != W.QMessageBox.Yes
        ):
            return

        # Detach the draft before saving so the previously active preset is safe.
        self.restore("sim", data)
        self.active["sim"] = None
        self.dirty["sim"] = True
        self.draft_name = title
        picker.setCurrentIndex(-1)
        picker.setPlaceholderText(title + " · 未保存")
        picker.setToolTip(title + " · 点击保存可新建仿真预设")
        self.input_tabs["sim"].setCurrentIndex(0)
        self.navigate(0)
        self.timer.stop()
        self.refresh()
        self.status(f"已导入{title}，独立输入已锁定。可运行仿真或点击保存新建预设。", reference)

    def results_page(self):
        page = box(name="workspace")
        bar = box(False, "card", 10)
        self.result_mode = Choice(["仿真", "优化"])
        self.result_mode.setMinimumWidth(100)
        self.candidates = Choice()
        self.candidates.setMinimumWidth(90)
        bar.layout().addWidget(self.result_mode)
        bar.layout().addWidget(label("候选"))
        bar.layout().addWidget(self.candidates)
        bar.layout().addStretch()
        self.import_candidate = button(
            "导入仿真", lambda: self.use_candidate(False), "file-import", tip="将选中设计与计算设置导入数值仿真，保留优化结果"
        )
        self.save_candidate = button(
            "存为仿真预设", lambda: self.use_candidate(True), "save", tip="将选中设计另存为数值仿真预设，保留当前仿真输入"
        )
        for action in (self.import_candidate, self.save_candidate):
            action.hide()
            bar.layout().addWidget(action)
        self.export_button = button("选择目录并导出", self.export_result, "file-export", "primary")
        bar.layout().addWidget(self.export_button)
        page.layout().addWidget(bar)
        self.summary = label("运行仿真或优化后可在此查看结果。", "muted", True)
        page.layout().addWidget(self.summary)
        self.out_tabs = W.QTabWidget()
        page.layout().addWidget(self.out_tabs, 1)
        rank = W.QSplitter(Qt.Vertical)
        self.ranks = table()
        panel = W.QWidget()
        stack = W.QVBoxLayout(panel)
        stack.setContentsMargins(0, 0, 0, 0)
        line = W.QHBoxLayout()
        self.rank_note = W.QLabel()
        self.rank_note.setWordWrap(True)
        line.addWidget(self.rank_note, 1)
        self.copy_rank = W.QPushButton("复制当前行")
        self.copy_rank.setToolTip("复制排名表的表头和当前行（显示精度，制表符分隔）")
        self.copy_rank.clicked.connect(self.copy_rank_row)
        self.copy_rank.setEnabled(False)
        line.addWidget(self.copy_rank)
        stack.addLayout(line)
        stack.addWidget(self.ranks)
        rank.addWidget(panel)
        self.checks = W.QTextBrowser()
        rank.addWidget(self.checks)
        rank.setSizes([385, 200])
        self.out_tabs.addTab(rank, "候选排序")
        self.result_tables = []
        for title, specs in [("性能", OUTPUT), ("全部设计参数", DESIGN)]:
            t = table()
            t.currentCellChanged.connect(
                lambda i, _, old, j, keys=list(specs): self.parameter(keys[i]) if i >= 0 else None
            )
            self.result_tables.append(t)
            self.out_tabs.addTab(t, title)
        panel = box(name="workspace", spacing=6)
        panel.layout().setContentsMargins(9, 8, 9, 8)
        self.fll_summary = label("", "value", True)
        self.fll_results = self.fll_table()
        panel.layout().addWidget(self.fll_summary)
        panel.layout().addWidget(self.fll_results, 1)
        self.fll_index = self.out_tabs.insertTab(2, panel, "FLL 量程")
        self.detail = W.QPlainTextEdit()
        self.detail.setReadOnly(True)
        self.out_tabs.addTab(self.detail, "模型与约束")
        plot = box(padding=10)
        self.plot_choice = Choice()
        plot.layout().addWidget(self.plot_choice)
        self.canvas = FigureCanvasQTAgg(Figure(figsize=(7, 4), layout="constrained"))
        self.canvas.setMinimumSize(180, 155)
        plot.layout().addWidget(self.canvas, 1)
        self.plot_index = self.out_tabs.addTab(plot, "图与采样核查")
        self.plot_dirty = False
        self.out_tabs.currentChanged.connect(self.draw_plot)
        self.plot_choice.currentIndexChanged.connect(self.plot_changed)
        self.result_mode.currentIndexChanged.connect(self.render)
        self.candidates.currentIndexChanged.connect(self.render_design)
        self.ranks.currentCellChanged.connect(
            lambda row, *_: self.candidates.setCurrentIndex(row) if row >= 0 else None
        )
        self.ranks.cellDoubleClicked.connect(lambda *_: self.out_tabs.setCurrentIndex(1))
        self.export_button.setEnabled(False)
        return page

    def render(self):
        opt = self.result_mode.currentIndex() == 1
        search = self.search if opt else None
        designs = (search.designs if search else []) if opt else ([self.sim] if self.sim else [])
        with C.QSignalBlocker(self.candidates):
            self.candidates.clear()
            self.candidates.addItems([str(i + 1) for i in range(len(designs))])
            if opt and designs:
                self.candidates.setCurrentIndex(min(self.candidate_index, len(designs) - 1))
            self.candidates.setEnabled(opt and bool(designs))
        for action in (self.import_candidate, self.save_candidate):
            action.setVisible(opt)
        self.export_button.setText("导出" if opt else "选择目录并导出")
        self.export_button.setEnabled(bool(designs or search))
        self.out_tabs.setTabEnabled(0, opt)
        self.out_tabs.setCurrentIndex(0 if opt else 1)
        summary = "运行仿真或优化后可在此查看结果。"
        warning = False
        if search:
            summary = search.message
            reference = search.status != "feasible"
            warning = reference or bool(
                search.goals and search.ranking and not all(search.ranking[0]["within"])
            )
            goals = [g.key for g in search.goals] or ["Bs"]
            headers = ["参考" if reference else "候选", "违反程度" if reference else "分数", "容差内 / 目标数"]
            columns = list(dict.fromkeys([*goals, "dp", "Dp", "d", "D", "Bs", "Fs", "Vphi", "BmaxA"]))
            headers += [f"{k} ({PARAMETERS[k].unit})" for k in columns]
            rows = []
            for i, (r, rank) in enumerate(zip(designs, search.ranking), 1):
                count = f"{sum(rank['within'])}/{len(goals)}" if search.goals else "—"
                rows.append(
                    [i, rank.get("violation", rank["score"]), count, *[value(r, k) for k in columns]]
                )
            fill(self.ranks, headers, rows)
        else:
            self.ranks.setRowCount(0)
            if designs:
                v = designs[0].values
                summary = (
                    f"本征 {v['B']:.5g} fT/√Hz     系统 {v['Bs']:.5g} fT/√Hz     "
                    f"Fs {v['Fs']:.5g} µΦ₀/√Hz     |VΦ| {v['Vphi']:.5g} µV/Φ₀     Bmax {v['BmaxA']:.5g} µT"
                )
        self.summary.setWordWrap(True)
        self.summary.setText(summary)
        self.summary.setObjectName("warning" if warning else "value")
        self.summary.style().polish(self.summary)
        self.render_design()

    def copy_rank_row(self):
        table = self.ranks
        row = self.candidates.currentIndex()
        if 0 <= row < table.rowCount():
            cols = range(table.columnCount())
            header = "\t".join(table.horizontalHeaderItem(c).text() for c in cols)
            cells = "\t".join(table.item(row, c).text() for c in cols)
            W.QApplication.clipboard().setText(header + "\n" + cells)
            self.statusBar().showMessage("已复制表头和当前行（显示精度）", 2400)

    def rank_caption(self, row, data):
        t = self.ranks
        active = data is not None and 0 <= row < t.rowCount()
        self.copy_rank.setEnabled(active)
        if not active:
            self.rank_note.clear()
            return
        label = t.horizontalHeaderItem(0).text() + " " + t.item(row, 0).text()
        note = label + "    双击查看性能 · 手动 Mf 时几何缺值不代表零"
        keys = (("有向面积", "Asigned"), ("系统 Bs", "Bs"), ("系统 Fs", "Fs"), ("|VΦ|", "Vphi"),
                ("低频单侧电子学量程 BmaxA", "BmaxA"))
        note += "\n" + "    ".join(
            f"{title} {fmt(data.get(k))} {PARAMETERS[k].unit}" for title, k in keys
        )
        self.rank_note.setText(note)

    def render_design(self):
        index = self.candidates.currentIndex()
        opt = self.result_mode.currentIndex() == 1
        search = self.search if opt else None
        selected = bool(search and 0 <= index < len(search.designs))
        if selected:
            self.candidate_index = index
        for action in (self.import_candidate, self.save_candidate):
            action.setEnabled(selected)
        result = (search.designs[index] if selected else None) if opt else self.sim
        self.rank_caption(index, result.values if selected else None)
        self.show_fll(self.fll_results, self.fll_summary, result.values if result else None)
        self.out_tabs.setTabEnabled(self.fll_index, bool(result))
        for t, specs in zip(self.result_tables, (OUTPUT, DESIGN)):
            rows = (
                [
                    [result.parameter_label(k, p), p.symbol, value(result, k), p.unit]
                    for k, p in specs.items()
                ]
                if result
                else []
            )
            fill(t, ["参数", "符号", "数值", "单位"], rows)
        detail, checks = [], []
        if search:
            detail += [search.message, *[f"{k}    {v}" for k, v in search.settings.items()], "\n实际搜索边界"]
            for k, b in search.limits.items():
                grid = search.grids.get(k)
                step = f"步长 {fmt(grid.step)}" if grid else ""
                detail.append(f"{DESIGN[k].symbol}    [{b.lo:g}, {b.hi:g}] {DESIGN[k].unit}    {step}")
            detail += [
                f"{PARAMETERS[k].symbol} 反算 {PARAMETERS[x].symbol}" for k, x in search.pivots.items()
            ]
        if result:
            detail += [
                "\n模型提示",
                *result.warnings,
                "\n运行设置与诊断",
                *[f"{k}    {fmt(v)}" for k, v in settings(result).items()],
            ]
            if search:
                with C.QSignalBlocker(self.ranks):
                    self.ranks.selectRow(index)
                rank = search.ranking[index]
                v = result.values
                checks.append(
                    (
                        f"FLL 单侧上限 {v['BmaxA']:.6g} µT    下限 {v['BminA']:.6g} fT/√Hz    "
                        + range_status(v),
                        v["match"] < 1.0 - 1e-14,
                    )
                )
                detail.append("\n当前候选的约束核对")
                for k, b in search.constraints.items():
                    actual = value(result, k)
                    p = PARAMETERS[k]
                    ok = b.accepts(actual)
                    status = (
                        "通过" if ok else "超出 " + fmt(max(b.lo - actual, actual - b.hi, 0.0)) + " " + p.unit
                    )
                    text = f"{p.label}  {fmt(actual)} {p.unit}    [{fmt(b.lo)}, {fmt(b.hi)}]    {status}"
                    detail.append(text)
                    if not ok:
                        checks.append((text, True))
                if not search.goals:
                    checks.append(("仅设置了约束。", False))
                for goal, dev, excess in zip(search.goals, rank["deviations"], rank["excesses"]):
                    p = PARAMETERS[goal.key]
                    state = f"超出容差 {fmt(excess)} {p.unit}" if excess else "容差内"
                    ref = (
                        "设定目标"
                        if goal.mode == "near"
                        else ("参考组最佳值" if search.status != "feasible" else "可行样本最佳值")
                    )
                    checks.append((f"{p.label}（{p.symbol}）    {state}", excess > 0))
                    checks.append(
                        (
                            f"实际值 {fmt(value(result,goal.key))}    {ref} {fmt(rank['baseline'][goal.key])}    "
                            f"偏差 {fmt(dev)}    容差 {fmt(goal.tolerance)}    单位 {p.unit}",
                            False,
                        )
                    )
                detail += ["\n当前候选的目标与容差", *[line for line, _ in checks]]
        colors = DARK if self.dark else LIGHT
        self.checks.setHtml(
            "".join(
                f'<p style="color:{colors["warn" if warn else "text"]}; margin:7px">{escape(text)}</p>'
                for text, warn in checks
            )
        )
        self.detail.setPlainText("\n".join(detail))
        self.plots = list(search.plots) if search else []
        if result:
            self.plots.append(layout_spec(result, bool(search and search.status != "feasible")))
        if result and result.series.get("V-Phi"):
            self.plots.append(dict(kind="curve", rows=result.series["V-Phi"][1], work=result.solver.flux))
        titles = dict(
            layout="Pickup 与垫圈 · 尺寸核对",
            curve="数值 V–Φ 曲线",
            slice="设计切片等高线",
            tradeoff="采样与候选",
            margins="约束余量",
            ranking="候选推荐度",
        )
        with C.QSignalBlocker(self.plot_choice):
            self.plot_choice.clear()
            for plot in self.plots:
                name = titles[plot["kind"]]
                if "x" in plot:
                    name += (
                        "   ·   " + PARAMETERS[plot["x"]].symbol + " / " + PARAMETERS[plot["y"]].symbol
                    )
                self.plot_choice.addItem(name)
        self.out_tabs.setTabEnabled(self.plot_index, bool(self.plots))
        self.plot_changed()

    def plot_changed(self):
        self.plot_dirty = True
        self.draw_plot()

    def draw_plot(self):
        if (
            self.plot_dirty
            and self.plots
            and self.out_tabs.currentIndex() == self.plot_index
            and self.pages.currentIndex() == 2
        ):
            fig = build_figure(self.plots[self.plot_choice.currentIndex()], self.canvas.figure)
            style_plot(fig, self.dark)
            self.canvas.draw_idle()
            self.plot_dirty = False

    def export_result(self):
        folder = W.QFileDialog.getExistingDirectory(
            self,
            "选择导出目录",
            self.lib.setting("export"),
            W.QFileDialog.ShowDirsOnly | W.QFileDialog.DontUseNativeDialog,
        )
        if folder:
            self.lib.remember("export", folder)
            params = (
                {"search": self.search} if self.result_mode.currentIndex() == 1 else {"sim": self.sim}
            )
            self.spawn("export", lambda: export(Path(folder), **params))

    def closeEvent(self, event):
        if self.busy:
            self.status("请等待当前任务完成，或先取消计算。", True)
            event.ignore()
            return
        if any(self.dirty.values()):
            if (
                W.QMessageBox.question(
                    self,
                    "尚有未保存的输入",
                    "放弃未保存的修改并退出吗？",
                    W.QMessageBox.Yes | W.QMessageBox.No,
                    W.QMessageBox.No,
                )
                != W.QMessageBox.Yes
            ):
                event.ignore()
                return
        self.timer.stop()
        self.lib.db.close()
        event.accept()


def start():
    app = application()
    window = App()
    available = window.screen().availableGeometry()
    window.resize(min(1370, available.width() - 28), min(885, available.height() - 55))
    window.show()
    app.exec()
