"""Desktop application for the Ketchen magnetometer model."""
import math
import sqlite3
import threading
from html import escape
from math import inf, isfinite
from pathlib import Path

from PySide6 import QtCore as C, QtWidgets as W
from PySide6.QtGui import QColor
from .highlights import PANELS, MARKED, NOTES, key_value
from .feasibility import draw_map, map_spec, map_choices, supplemental_slice
from .applicability import COMMON, inactive
import qtawesome as qta
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

import json
from .fields import (
    METHODS,
    QUALITY,
    MODES,
    DESIGN,
    OUTPUT,
    PERFORMANCE,
    LINKED,
    META,
    groups,
    heading,
    help_for,
    panel_help,
    SETTING_DETAILS,
    title,
    symbol,
    unit,
    fmt,
    step,
)
from .parameters import Config, BASE, SPEC, OPTIONS, independent_inputs
from .model import Solver, evaluate
from .fll import FLL_DEFAULTS, FLL_KEYS, range_status
from .optimize import FIELD, optimize, values
from .presets import Library, defaults, candidate_preset, from_file, DATA_DIR
from .records import export, save_preset, clean
from .controls import HELP, TITLES, explain, EDITOR_OPTIONS, check_editor_config
from .theme import apply_theme, set_icon, style_plot, DARK, LIGHT

Qt = C.Qt


def application():
    app = W.QApplication.instance() or W.QApplication([])
    app.setApplicationName("Ketchen SQUID")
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

        self.setWindowTitle(f"Ketchen SQUID  ·  低温磁通变压器磁强计设计  v{__version__}")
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
        self.new_plot = True
        self.fields, self.locks, self.estimates, self.rows = {}, {}, {}, {}
        self.advanced = {"sim": {}, "opt": {}}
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
        top.layout().addWidget(label("Ketchen SQUID", "brand"))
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
        footer.layout().addWidget(label("4.2 K  ·  Ketchen dc SQUID", "muted"))
        root.layout().addWidget(footer)
        self.tables = {"sim": [], "opt": []}
        self.more_fields = {}
        self.model_cells = {}
        startup_errors = []
        self.loading = True
        for mode in ("sim", "opt"):
            self.pages.addWidget(self.editor(mode))
            self.populate(mode, self.lib.setting(mode))
            item = self.pickers[mode].currentData()
            try:
                self.restore(mode, self.lib.load(item) if item else defaults(mode))
            except (ValueError, TypeError, KeyError) as exc:
                startup_errors.append(self.pickers[mode].currentText() + "  " + str(exc))
                self.active[mode] = None
                self.pickers[mode].setCurrentIndex(-1)
                self.pickers[mode].setPlaceholderText("空白输入 · 未保存")
                self.restore(mode, defaults(mode))
        self.pages.addWidget(self.results_page())
        self.split.splitterMoved.connect(self.fit_focus)
        self.loading = False
        self.navigate(0)
        self.refresh()
        if startup_errors:
            W.QMessageBox.warning(self, "预设未加载", "受影响的页面已打开空白输入，原预设保留。\n" + "\n".join(startup_errors))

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
        self.plot_changed()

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
            self.result_help(self.out_tabs.currentIndex())
            self.draw_plot()

    def result_help(self, index):
        if index == self.focus_index:
            self.focus_help(0, 2)
        elif index == 0 and self.search:
            if self.search.best:
                self.describe(
                    "候选排序",
                    [
                        ("容差内 / 目标数", "1/2 表示两个目标中有一个在容差内。范围约束不计入目标数。"),
                        ("比较基准", "尽量小或尽量大以本次可行设计中的最优值为基准。尽量接近以填写的目标值为基准。"),
                        ("综合得分", "分数越低，整体偏差越小。双击行查看该设计的重点参数。"),
                    ],
                )
            else:
                self.describe("参考设计", [("筛选结果", "本次搜索没有找到满足全部条件的设计。请查看未满足的范围或排除原因。")])
        elif index == self.plot_index and self.is_map():
            self.describe(
                "可行域",
                [
                    ("颜色与标记", "颜色对应所选指标的数值。橙色星号标出当前设计，叉号表示超出范围，红方块表示无法求值。"),
                    ("如何判断", "可行性按实际搜索点的范围约束判定。颜色深浅不表示是否合格。完整网格的虚线仅示意可行边界。"),
                    (
                        "切换设计",
                        "切换候选编号可移动星号。多维完整网格会把其余自由量固定在该候选值。抽样搜索默认显示实际试算点。经验公式可单独计算切片，切换候选或坐标会返回原始采样。",
                    ),
                ],
            )
        elif index > 0:
            self.parameter("B")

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

    def parameter(self, key, optimized=None):
        desc, formula, ref = panel_help(key)
        sections = [
            ("符号与单位", symbol(key) + "   ·   " + unit(key)),
            ("含义", desc),
            ("计算与使用", formula),
            ("参考来源", ref),
        ]
        if optimized:
            sections.append(("本行默认步长 / 容差", step(key) + " " + unit(key)))
            operation = (
                "范围约束包含端点，可只填一端。目标的最后一格是绝对容差，用于排序。"
                if key in BASE
                else "选任意时不限制此结果。范围约束含端点，目标容差只用于排序。"
            )
            if key in LINKED:
                operation += "上下界相等时，可在有可调关联量的条件下尝试反算。"
            sections.append(("优化设置", operation))
        elif optimized is False and (key in BASE or key in LINKED):
            operation = "已锁定的数值优先，其次采用最近输入。"
            if key in LINKED:
                operation += "反算需保留可调的关联参数。"
            if key in ("Lp", "Ap"):
                operation += "外接时若要留空，请先解除本行锁定。"
            sections.append(("填写提示", operation))
        self.describe(title(key), sections)

    def model_help(self, mode, key, caption):
        details, ref = SETTING_DETAILS[key]
        self.describe(
            caption,
            [("含义与填写方法", HELP[key]), ("使用提示", details), ("参考来源", ref)],
        )

    def clear_rules(self):
        if W.QMessageBox.question(self, "清除附加设置", "清除从旧预设导入的附加规则和手动反算指定？参数表保留。") == W.QMessageBox.Yes:
            self.advanced["opt"].update(extra="{}", pivots="{}")
            self.update_rows("opt")
            self.changed("opt")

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
        menu.addSeparator()
        menu.addAction("导入参数预设", lambda: self.json_file(mode, False))
        menu.addAction("导出参数预设", lambda: self.json_file(mode, True))
        more.setMenu(menu)
        bar.layout().addWidget(more)
        bar.layout().addStretch()
        expanded = W.QCheckBox("更多参数")
        expanded.setToolTip("默认只显示常用量和已修改项。勾选可查看此模型全部适用参数，包括寄生量、工艺细节和反算项。")
        expanded.toggled.connect(lambda _: self.update_rows(mode))
        self.more_fields[mode] = expanded
        bar.layout().addWidget(expanded)
        bar.layout().addWidget(
            button("运行仿真" if mode == "sim" else "核对并优化", lambda: self.run(mode), "play", "primary")
        )
        page.layout().addWidget(bar)
        tabs = W.QTabWidget()
        self.input_tabs[mode] = tabs
        page.layout().addWidget(tabs, 1)
        sets = groups(mode)
        if mode == "opt":
            sets.append(("性能参数", PERFORMANCE))
        for title, keys in sets:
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
        rows = [[title(k), symbol(k), values.get(k), unit(k)] for k in FLL_KEYS]
        fill(t, ["量程参数", "符号", "数值", "单位"], rows)
        t.horizontalHeader().setStretchLastSection(False)
        t.horizontalHeader().setSectionResizeMode(0, W.QHeaderView.Stretch)
        t.horizontalHeader().setMinimumSectionSize(114)
        t.setColumnWidth(2, 155)
        if values.get("match") is not None:
            message = (
                f"{range_status(values)}    ·    增益比 {values['match']:.5g}    ·    "
                f"匹配电阻 {values['Rmatch']:.6g} Ω"
            )
            if values["BmaxA"] is None:
                message += "    ·    缺少 Ap，保留磁通量程"
            if values["span"] is not None and values["span"] < 1:
                message += "    ·    1 Hz 带宽下门槛超过满量程"
        summary.setText(message)
        warn = values.get("match") is not None and (
            values["match"] < 1.0 - 1e-14 or values["span"] is not None and values["span"] < 1.0
        )
        summary.setObjectName("warning" if warn else "value")
        summary.style().polish(summary)

    def tab_help(self, mode):
        tabs = self.input_tabs[mode]
        if tabs.currentIndex() == tabs.count() - 1:
            self.model_help(mode, "method", "计算方式")
        else:
            panel = tabs.currentWidget()
            key = next(
                (
                    k
                    for i, k in enumerate(panel.keys)
                    if not hasattr(panel, "isRowHidden") or not panel.isRowHidden(i)
                ),
                panel.keys[0],
            )
            self.parameter(key, mode == "opt")
            if tabs.currentWidget() is self.fll_editor[mode]:
                self.timer.start()

    def parameters_table(self, mode, keys):
        sim = mode == "sim"
        headers = ["参数", "单位"] + (["输入值", "锁定", "本次取值"] if sim else ["角色", "下界 / 目标", "上界", "步长 / 容差"])
        t = table(headers)
        t.keys = keys
        self.tables[mode].append(t)
        t.setAlternatingRowColors(False)
        t.setSelectionMode(W.QAbstractItemView.NoSelection)
        t.setRowCount(len(keys))
        t.verticalHeader().setDefaultSectionSize(44)
        widths = [238, 92, 196, 68, 150] if sim else [220, 91, 150, 124, 112, 118]
        for col, width in enumerate(widths):
            t.setColumnWidth(col, width)
        for i, key in enumerate(keys):
            show = lambda k=key: self.parameter(k, not sim)
            link = button(heading(key), show, style="link", tip=heading(key) + " · 查看含义和文献")
            t.setColumnWidth(0, max(t.columnWidth(0), link.sizeHint().width() + 15))
            t.setCellWidget(i, 0, link)
            t.setCellWidget(i, 1, label(unit(key), "unit"))
            if sim:
                edit = Entry()
                self.fields[key] = edit
                edit.focused.connect(show)
                edit.textEdited.connect(lambda _, k=key: self.edit_sim(k))
                edit.editingFinished.connect(lambda: self.changed("sim", False))
                lock = W.QCheckBox()
                lock.setToolTip("锁定后只使用该输入值")
                if key not in BASE and key not in LINKED:
                    lock.setEnabled(False)
                    edit.setReadOnly(True)
                    edit.setToolTip("根据当前结构自动计算。")
                lock.toggled.connect(lambda on, k=key: self.lock_changed(k, on))
                self.locks[key] = lock
                self.estimates[key] = label("", "value")
                widgets = [edit, lock, self.estimates[key]]
            else:
                role = Choice(MODES)
                role.setToolTip("范围约束含端点，两端相等时固定。允许只填一端。任意让独立量自由搜索，派生量不加约束。")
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
        keys = ["method", "quality", "seed", "rdyn", "bias", "flux"]
        if mode == "opt":
            keys += ["budget", "keep_steps", "search_seed"]
        keys += list(EDITOR_OPTIONS)
        choices = {"method": METHODS, "quality": QUALITY, "keep_steps": True}
        choices.update({k: opts.values() for k, opts in EDITOR_OPTIONS.items()})
        fields = [(k, TITLES[k], choices.get(k)) for k in keys]
        self.configs[mode] = {}
        self.model_cells[mode] = (grid, {})
        for i, (key, title, options) in enumerate(fields):
            row, col = divmod(i, 2)
            show = lambda k=key, t=title: self.model_help(mode, k, t)
            link = button(title, show, style="link")
            if options is True:
                widget = W.QCheckBox()
                widget.toggled.connect(lambda _: self.changed(mode))
            elif options:
                widget = Choice(options)
                widget.currentTextChanged.connect(lambda _: self.changed(mode, model_choice=True))
            else:
                widget = Entry()
                widget.focused.connect(show)
                widget.textEdited.connect(lambda _: self.changed(mode))
            self.configs[mode][key] = widget
            widget.setToolTip(HELP[key])
            link.setToolTip(HELP[key])
            if isinstance(widget, Choice):
                widget.activated.connect(lambda _, cb=show: cb())
            if isinstance(widget, Entry):
                widget.setPlaceholderText(dict(bias="留空自动扫描", rdyn="留空使用单结 R").get(key, ""))
            widget.setMinimumWidth(180)
            self.model_cells[mode][1][key] = (link, widget)
            grid.addWidget(link, 2 * row, col)
            grid.addWidget(widget, 2 * row + 1, col)
        if mode == "opt":
            self.old_rules = label("", "muted", True)
            panel.layout().addWidget(self.old_rules)
            self.reset_rules = button("清除旧预设附加规则", self.clear_rules)
            panel.layout().addWidget(self.reset_rules)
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
        data = dict(
            expanded=self.more_fields[mode].isChecked(),
            config=self.advanced[mode] | {k: read(w) for k, w in self.configs[mode].items()},
        )
        if mode == "sim":
            if self.origin:
                data["origin"] = self.origin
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
            if cfg["geometry"] == "MATLAB THESIS 方形":
                cfg["geometry"] = OPTIONS["geometry"][1]["legacy"]
            if cfg["pickup"] == "外接 · 必填 Lp 与 Ap":
                cfg["pickup"] = OPTIONS["pickup"][1]["external"]
            check_editor_config(cfg)
            with C.QSignalBlocker(self.more_fields[mode]):
                self.more_fields[mode].setChecked(bool(data.get("expanded", False)))
            self.advanced[mode] = {k: cfg[k] for k in ("extra", "pivots", "order")}
            for key, w in self.configs[mode].items():
                assign(w, cfg[key])
            if mode == "sim":
                self.origin = data.get("origin")
                self.pickup_cache = {}
                self.priority = list(data["priority"])
                for key, e in self.fields.items():
                    e.setText(data["values"].get(key, ""))
                    self.locks[key].setChecked(key in data["locks"])
            else:
                self.opt_pickup_cache = {}
                for key, widgets in self.rows.items():
                    values = data["rows"].get(key, ["任意", "", "", ""])
                    for w, v in zip(widgets, values):
                        assign(w, v)
                    self.role_changed(key)
            self.update_rows(mode)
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
        except (ValueError, TypeError, KeyError, sqlite3.Error) as exc:
            picker.setCurrentIndex(
                picker.findData(self.active[mode]) if self.active[mode] is not None else -1
            )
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

    def changed(self, mode, dirty=True, model_choice=False):
        if not self.loading:
            self.dirty[mode] |= dirty
            if model_choice:
                self.update_rows(mode)
            self.timer.start()

    def edit_sim(self, key):
        if key in self.priority:
            self.priority.remove(key)
        self.priority.append(key)
        self.changed("sim")

    def json_file(self, mode, save):
        pick = W.QFileDialog.getSaveFileName if save else W.QFileDialog.getOpenFileName
        path = pick(self, "Ketchen 参数预设", str(Path.home()), "参数预设 (*.json)")[0]
        if not path:
            return
        try:
            if save:
                save_preset(path, self.snapshot(mode))
            else:
                data = from_file(path, mode)
                if (
                    self.dirty[mode]
                    and W.QMessageBox.question(self, "导入预设", "替换本页未保存的输入？") != W.QMessageBox.Yes
                ):
                    return
                self.restore(mode, data)
                self.active[mode] = None
                self.pickers[mode].setCurrentIndex(-1)
                self.dirty[mode] = True
            self.status("已导出预设" if save else "已导入草稿，可点击保存加入本地预设库")
        except Exception as e:
            self.error(e)

    def role_changed(self, key):
        role, lo, hi, precision = self.rows[key]
        mode = MODES[role.currentText()]
        for widget, enabled in [
            (lo, mode in ("bound", "near")),
            (hi, mode == "bound"),
            (precision, mode != "ignore"),
        ]:
            widget.setEnabled(enabled)
            if not enabled:
                widget.clear()
            widget.setPlaceholderText("任意" if mode == "ignore" else "" if enabled else "—")
        if mode != "ignore" and not precision.text() and not self.loading:
            precision.setText(step(key))
        self.changed("opt")

    def configuration(self, mode):
        v = {k: read(w) for k, w in self.configs[mode].items()}
        args = {
            k: next(code for code, text in opts.items() if text == v[k])
            for k, (_, opts) in OPTIONS.items()
        }
        dynamic = METHODS[v["method"]] == "langevin"
        cfg = Config(**args, rdyn_ohm=float(v["rdyn"]) if not dynamic and v["rdyn"] else None)
        sol = Solver(
            METHODS[v["method"]],
            QUALITY[v["quality"]],
            int(v["seed"]) if dynamic else 5489,
            float(v["bias"]) if dynamic and v["bias"] else None,
            float(v["flux"]) if dynamic else 0.25,
        )
        return cfg, sol

    def single_count(self, mode, key):
        try:
            if mode == "sim":
                return float(self.fields[key].text()) == 1
            role, a, b, _ = self.rows[key]
            return role.currentText() == "范围约束" and float(a.text()) == float(b.text()) == 1
        except ValueError:
            return False

    def inactive(self, mode, cfg):
        dynamic = METHODS[read(self.configs[mode]["method"])] == "langevin"
        return inactive(cfg, dynamic, lambda k: self.single_count(mode, k))

    def show_field(self, mode, k, cfg, active):
        if mode == "opt" and cfg.pickup == "external" and k in FIELD and k != "Ap":
            area, lo, hi, _ = self.rows["Ap"]
            if area.currentText() == "范围约束" and not (lo.text().strip() or hi.text().strip()):
                return self.rows[k][0].currentText() != "任意"
        if self.more_fields[mode].isChecked() or k in COMMON:
            return True
        if k in ("Ap", "Lp", "Llead") and cfg.pickup == "external":
            return True
        # Custom settings stay visible even in the compact view.
        try:
            if mode == "sim":
                if (
                    k in self.priority
                    or self.locks[k].isChecked()
                    and not self.origin
                    or self.fields[k].property("conflict")
                ):
                    return True
                if k not in active:
                    return False
                return float(self.fields[k].text()) != BASE[k]
            role, a, b, _ = self.rows[k]
            if role.currentText() == "任意":
                return k in active
            if role.currentText() != "范围约束":
                return True
            if k not in active:
                return bool(a.text() or b.text())
            return not float(a.text()) == float(b.text()) == BASE[k]
        except ValueError:
            return True

    def update_rows(self, mode):
        if not self.tables[mode]:
            return
        v = self.configs[mode]
        dynamic = METHODS[read(v["method"])] == "langevin"
        args = {
            k: next(code for code, name in opts.items() if name == read(v[k]))
            for k, (_, opts) in OPTIONS.items()
        }
        legacy = OPTIONS["geometry"][1]["legacy"]
        square = args["shape"] == "square"
        v["geometry"].model().item(v["geometry"].findText(legacy)).setEnabled(square)
        if not square and args["geometry"] == "legacy" and not self.loading:
            args["geometry"] = "film"
            with C.QSignalBlocker(v["geometry"]):
                assign(v["geometry"], OPTIONS["geometry"][1]["film"])
        for lock in ("FL", "CL"):
            absent = args[lock.lower()] == "off"
            v["lock"].model().item(v["lock"].findText(OPTIONS["lock"][1][lock])).setEnabled(not absent)
            if absent and args["lock"] == lock and not self.loading:
                args["lock"] = "none"
                with C.QSignalBlocker(v["lock"]):
                    assign(v["lock"], OPTIONS["lock"][1]["none"])
        try:
            cfg = Config(**args)
        except ValueError:
            return
        skip = {"rdyn"} if dynamic else {"quality", "seed", "bias", "flux"}
        if cfg.fl == "off" or cfg.topology == "single":
            skip.add("fl_scope")
        if (
            cfg.cl == "off"
            or cfg.cl == "direct"
            and cfg.topology == "single"
            or cfg.cl == "transformer"
            and self.single_count(mode, "nPath")
        ):
            skip.add("cl_scope")
        grid, cells = self.model_cells[mode]
        shown = tuple(k for k in cells if k not in skip)
        if getattr(grid, "visible_fields", None) != shown:
            grid.visible_fields = shown
            for k, pair in cells.items():
                for j, widget in enumerate(pair):
                    grid.removeWidget(widget)
                    widget.setVisible(k not in skip)
                    widget.setEnabled(k not in skip)
                    if k in shown:
                        i = shown.index(k)
                        grid.addWidget(widget, 2 * (i // 2) + j, i % 2)
        if mode == "opt":
            rules = {k: json.loads(self.advanced[mode].get(k) or "{}") for k in ("extra", "pivots")}
            has = any(rules.values())
            self.old_rules.setVisible(has)
            self.reset_rules.setVisible(has)
            if has:
                self.old_rules.setText("旧预设附加规则仍生效\n" + explain(rules))
        active = set(independent_inputs(cfg))
        external = cfg.pickup == "external"
        if mode == "sim":
            if not self.loading and getattr(self, "external", external) != external:
                self.pickup_cache[self.external] = {
                    k: (self.fields[k].text(), self.locks[k].isChecked(), k in self.priority)
                    for k in ("Lp", "Ap")
                }
                for k in ("Lp", "Ap"):
                    v, on, edited = self.pickup_cache.get(external, {}).get(k, ("", False, False))
                    if k in self.priority:
                        self.priority.remove(k)
                    if edited:
                        self.priority.append(k)
                    with C.QSignalBlocker(self.locks[k]):
                        self.locks[k].setChecked(on)
                    self.fields[k].setText(v)
                    self.fields[k].setProperty("locked", on)
                    self.fields[k].style().polish(self.fields[k])
            self.external = external
            self.fields["Lp"].setPlaceholderText("留空跟随 Li" if external else "由几何计算")
            self.fields["Ap"].setPlaceholderText("留空不计算场量" if external else "由几何计算")
        else:
            if not self.loading and getattr(self, "opt_external", external) != external:
                self.opt_pickup_cache[self.opt_external] = {
                    k: [read(w) for w in self.rows[k]] for k in ("Lp", "Ap")
                }
                self.loading = True
                try:
                    for k in ("Lp", "Ap"):
                        row = self.opt_pickup_cache.get(external, {}).get(k, ["范围约束", "", "", step(k)])
                        for w, val in zip(self.rows[k], row):
                            assign(w, val)
                        self.role_changed(k)
                finally:
                    self.loading = False
            self.opt_external = external
            for key, text in [("Lp", "跟随 Li" if external else "不限"), ("Ap", "无面积" if external else "不限")]:
                if self.rows[key][0].currentText() == "范围约束":
                    for w in self.rows[key][1:3]:
                        w.setPlaceholderText(text)
        off = self.inactive(mode, cfg)
        tabs = self.input_tabs[mode]
        for t in self.tables[mode]:
            any_row = False
            for i, k in enumerate(t.keys):
                show = k not in off and self.show_field(mode, k, cfg, active)
                if t.isRowHidden(i) == show:
                    t.setRowHidden(i, not show)
                any_row |= show
            panel = t if tabs.indexOf(t) >= 0 else self.fll_editor[mode]
            idx = tabs.indexOf(panel)
            if idx >= 0 and tabs.isTabVisible(idx) != any_row:
                tabs.setTabVisible(idx, any_row)

    def lock_changed(self, key, on):
        field = self.fields[key]
        field.setProperty("locked", on)
        field.style().polish(field)
        if not self.loading and key in LINKED and on:
            self.edit_sim(key)
        else:
            self.changed("sim")

    def linked(self, cfg):
        from .linkage import link

        active = set(independent_inputs(cfg))
        off = self.inactive("sim", cfg)
        entries = {k: BASE[k] for k in active & off}
        locks = set(entries)
        for k, w in self.fields.items():
            if w.property("conflict"):
                w.setProperty("conflict", False)
                w.style().polish(w)
            if k in off or k not in active and k not in LINKED:
                continue
            raw = w.text().strip()
            if self.locks[k].isChecked():
                locks.add(k)
            try:
                entries[k] = float(raw) if raw else inf if k == "Rd" else None
                if k in locks and entries[k] is None:
                    raise ValueError()
            except ValueError:
                w.setProperty("conflict", True)
                w.style().polish(w)
                raise ValueError(heading(k) + (" 已锁定，请填写数值或解除锁定" if not raw else " 需要具体数值")) from None
        d, state, meta, conflict = link(entries, locks, [k for k in self.priority if k not in off], cfg)
        for k, w in self.fields.items():
            if k in off:
                continue
            val = state.get(k)
            self.estimates[k].setText(fmt(val))
            if k in conflict:
                w.setProperty("conflict", True)
                w.style().polish(w)
            if (
                conflict
                or k in locks
                or w.hasFocus()
                or k in BASE
                and k not in active
                and k not in ("Lp", "Ap")
            ):
                continue
            if (k == "Rd" or k in ("Lp", "Ap") and cfg.pickup == "external") and not w.text().strip():
                continue
            if val is None:
                w.clear()
            elif entries.get(k) != val:
                short = f"{val:.16g}"
                w.setText(short if float(short) == val else repr(float(val)))
                w.setCursorPosition(0)
        if conflict:
            self.last_conflict = conflict
            self.update_rows("sim")
            raise ValueError("反算有冲突，请检查锁定值或几何范围 " + "、".join(sorted(conflict)))
        self.update_rows("sim")
        return d, state, meta

    def opt_inputs(self):
        cfg, solver = self.configuration("opt")
        active = independent_inputs(cfg)
        raw = self.advanced["opt"] | {k: read(w) for k, w in self.configs["opt"].items()}
        extra = json.loads(raw["extra"] or "{}")
        if not isinstance(extra, dict) or set(extra) - {"constraints", "precision", "goals"}:
            raise ValueError("旧预设附加设置未识别")
        off = self.inactive("opt", cfg)
        fixed = {k: BASE[k] for k in active if k in off}
        ranges = {}
        bounds, goals, precision = (
            {k: v for k, v in extra.get(t, {}).items() if k not in off}
            for t in ("constraints", "goals", "precision")
        )
        for k, (role, lo, hi, tol) in self.rows.items():
            if k in off:
                continue
            mode = MODES[role.currentText()]
            a, b, s = [w.text().strip() for w in (lo, hi, tol)]
            if mode == "ignore":
                if k in active and k in ("Lp", "Ap"):
                    ranges[k] = (None, None, None)
                continue
            try:
                lower = float(a) if a else None
                upper = float(b) if b else None
                increment = float(s or step(k))
            except ValueError:
                raise ValueError(heading(k) + " 请填写数值") from None
            if mode == "bound":
                if lower is upper is None:
                    if k in ("Lp", "Ap", "Rd") and k in active:
                        fixed[k] = BASE[k]
                        continue
                    if k not in active:
                        continue
                if lower is not None and upper is not None and lower > upper:
                    raise ValueError(heading(k) + " 下界大于上界")
                if k in active:
                    if lower is not None and lower == upper:
                        fixed[k] = lower
                    else:
                        ranges[k] = (lower, upper, increment)
                else:
                    bounds[k] = (lower, upper)
                    if lower != upper and increment:
                        precision[k] = increment
            else:
                goals[k] = [mode, increment]
                if mode == "near":
                    if lower is None:
                        raise ValueError(heading(k) + " 请填写目标值")
                    goals[k].append(lower)
                if k in active:
                    ranges[k] = (None, None, None)
        return dict(
            fixed=fixed,
            ranges=ranges,
            constraints=bounds,
            objectives=[(k, *g) for k, g in goals.items()],
            precision=precision,
            config=cfg,
            solver=solver,
            pivots={
                k: v
                for k, v in json.loads(raw["pivots"] or "{}").items()
                if k not in off and v not in off
            },
            budget=int(raw["budget"]),
            seed=int(raw["search_seed"]),
            keep_steps=raw["keep_steps"],
            free_unset=True,
        )

    def refresh(self):
        if self.loading or self.busy or self.pages.currentIndex() > 1:
            return
        sim = self.pages.currentIndex() == 0
        self.last_conflict = None
        try:
            self.update_rows("sim" if sim else "opt")
            if sim:
                cfg, sol = self.configuration("sim")
                d, _, _ = self.linked(cfg)
                vals = {}
                msg = "运行 Langevin 仿真后查看量程。"
                if sol.method == "fit":
                    try:
                        vals = evaluate(d, cfg, sol).values
                        msg = "工作反馈未校准。"
                    except (ValueError, ArithmeticError) as exc:
                        self.show_fll(self.live_values, self.live_fll, message=str(exc))
                        self.status(str(exc), True)
                        return
                self.show_fll(self.live_values, self.live_fll, vals, msg)
                note = "参数联动就绪"
                if cfg.pickup == "external":
                    if d["Lp"] is None:
                        note += "    ·    Lp = Li 自动匹配"
                    if d["Ap"] is None:
                        note += "    ·    缺 Ap，仅场相关量留空"
                self.status(note)
            else:
                plan = self.opt_inputs()
                if plan["config"].pickup == "external" and plan["fixed"].get("Ap", 0) is None:
                    if FIELD.intersection(set(plan["constraints"]) | {g[0] for g in plan["objectives"]}):
                        self.status("磁场目标或约束需要外接 Ap。请填写有效面积，或取消场量约束并改用 Fs 等目标。", True)
                    else:
                        self.status("未给 Ap，已隐藏未使用的场量。填写有效面积后可选择磁场目标。")
                else:
                    self.status("区间核对就绪")
        except (ValueError, ArithmeticError, TypeError, KeyError, AttributeError) as e:
            if sim:
                if not self.last_conflict:
                    for k, w in self.estimates.items():
                        w.setText(self.fields[k].text() if k in BASE else "—")
                self.show_fll(self.live_values, self.live_fll, message=str(e))
            self.status(str(e), True)

    def error(self, exc):
        self.status(str(exc), True)
        W.QMessageBox.warning(self, "检查输入或运行设置", str(exc))

    def run(self, mode):
        if self.busy:
            return
        if mode not in ("sim", "opt"):
            raise ValueError("未识别的运行模式")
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
            if mode == "opt":
                self.plan = self.opt_inputs()
                self.spawn(
                    "review", lambda: optimize(**self.plan, preview_only=True, cancel=self.cancel.is_set)
                )
            else:
                cfg, sol = self.configuration("sim")
                d, _, _ = self.linked(cfg)
                self.spawn("sim", lambda: evaluate(d, cfg, sol, cancel=self.cancel.is_set))
        except Exception as exc:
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
                "slice": "正在单独计算设计切片，不改变优化结果…",
            }[kind]
        )

        def task():
            try:
                result = work()
            except Exception as exc:
                result = exc
            self.events.completed.emit(kind, result)

        threading.Thread(target=task, daemon=True).start()

    def review(self, result):
        request, grids, total = result
        dialog = W.QDialog(self)
        dialog.setWindowTitle("核对实际搜索区间")
        available = self.screen().availableGeometry()
        dialog.resize(min(1090, available.width() - 40), min(690, available.height() - 65))
        layout = W.QVBoxLayout(dialog)
        policy = "保持独立量指定步长" if request["keep_steps"] else "自动折算步长"
        layout.addWidget(
            label(
                policy
                + "    ·    "
                + ("含连续变量" if total is None else f"网格 {total} 点")
                + f"    ·    预算 {request['budget']}    ·    "
                + ("完整枚举" if total is not None and total <= request["budget"] else "抽样搜索"),
                "value",
                True,
            )
        )
        rows = []

        def add(k, original, actual, usage):
            rows.append([title(k), symbol(k), unit(k), original, actual, usage])

        for k, r in grids.items():
            end = r["max"]
            a, b, st = request["ranges"][k]
            add(
                k,
                f"{fmt(a)} – {fmt(b)} / {fmt(st)}",
                f"{r['min']} – {fmt(end)} / {fmt(r['actual'])}",
                r["source"],
            )
        for k, b in request["constraints"].items():
            add(k, "范围约束", f"{fmt(b[0])} – {fmt(b[1])}", "必须满足")
        for idx, (k, m, t, *target) in enumerate(request["objectives"], 1):
            add(
                k,
                next(n for n, v in MODES.items() if v == m),
                fmt(target[0]) if target else "—",
                f"目标 {idx} · 容差 {t}",
            )
        for k, x in request["fixed"].items():
            add(k, fmt(x), fmt(x), "固定" if x is not None else "逐点跟随 Li" if k == "Lp" else "不计算场量")
        t = table()
        fill(t, ["参数", "符号", "单位", "原输入 / 目标", "实际区间 / 取值", "使用方式"], rows)
        layout.addWidget(t, 1)
        actions = W.QHBoxLayout()
        actions.addStretch()
        actions.addWidget(button("返回修改", dialog.reject))
        actions.addWidget(button("开始优化", dialog.accept, "play", "primary"))
        layout.addLayout(actions)
        return dialog.exec() == W.QDialog.Accepted

    def completed(self, kind, result):
        self.set_busy(False)
        if isinstance(result, InterruptedError) or self.cancel.is_set() and kind != "export":
            self.status("已取消运行")
            return
        if isinstance(result, Exception):
            self.error(result)
            return
        if kind == "review":
            if self.review(result):
                self.spawn(
                    "opt",
                    lambda: optimize(
                        **self.plan,
                        cancel=self.cancel.is_set,
                        progress=lambda i, n, g: self.events.progress.emit(
                            f"正在优化    {i} / {n}    ·    可行 {g}"
                        ),
                    ),
                )
            else:
                self.status("已返回修改")
            return
        if kind == "slice":
            self.extra_map = result
            self.plot_changed()
            self.status("已单独计算设计切片，原优化点数与排序保持不变。")
            return
        if kind == "export":
            self.status("已导出至 " + str(result))
            return
        if kind == "sim":
            self.sim = result
            if self.origin:
                result.diagnostics["candidate_origin"] = self.origin
        else:
            self.candidate_index = 0
            self.search = result
        with C.QSignalBlocker(self.result_mode):
            self.result_mode.setCurrentIndex(int(kind == "opt"))
        self.render()
        self.navigate(2)
        self.status(
            "仿真完成。" if kind == "sim" else "双击行查看重点参数" if result.candidates else "没有可显示的设计，请查看排除原因。",
            kind == "opt" and not result.best,
        )

    def use_candidate(self, save_only):
        index = self.candidates.currentIndex()
        search = self.search
        if (
            self.busy
            or self.result_mode.currentIndex() != 1
            or not search
            or not 0 <= index < len(search.candidates)
        ):
            return
        result = search.candidates[index].result
        reference = search.status != "feasible"
        title = ("参考设计" if reference else "优化候选") + f" {index+1}"
        if reference:
            title += "（未通过约束）"
        data = candidate_preset(result)
        item = search.candidates[index]
        data["origin"] = clean(
            dict(
                number=index + 1,
                status=search.status,
                request=search.request,
                grids=search.grids,
                checks=item.checks,
                passed=item.passed,
                rank=item.rank,
                inputs=item.inputs(),
            )
        )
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

    def focus_help(self, panel, row):
        if row < 0:
            return
        k, name, sym, u = PANELS[panel][1][row]
        desc, formula, ref = panel_help(k)
        self.describe(
            name,
            [
                ("符号与单位", sym + "   ·   " + u),
                ("含义", desc),
                ("计算与使用", formula),
                ("参考来源", ref),
                ("查看结果", "重点参数显示当前选中的同一个设计。横线表示未启用或无法计算。"),
            ],
        )

    def emphasize(self, cell):
        font = cell.font()
        font.setBold(True)
        cell.setFont(font)
        cell.setForeground(QColor((DARK if self.dark else LIGHT)["primary"]))

    def focus_page(self):
        page = box(spacing=6)
        self.focus_tables = []
        self.focus_layout = W.QBoxLayout(
            W.QBoxLayout.LeftToRight if self.width() >= 1210 else W.QBoxLayout.TopToBottom
        )
        self.focus_layout.setSpacing(10)
        page.layout().addLayout(self.focus_layout, 1)
        for j, (caption, items) in enumerate(PANELS):
            side = box(padding=6, spacing=5)
            side.layout().addWidget(label(caption, "value"))
            t = table(["参数与符号", "数值", "单位"])
            t.verticalHeader().setDefaultSectionSize(32)
            t.setRowCount(len(items))
            t.horizontalHeader().setStretchLastSection(False)
            t.horizontalHeader().setMinimumSectionSize(66)
            t.horizontalHeader().setSectionResizeMode(0, W.QHeaderView.Stretch)
            t.setColumnWidth(1, 120)
            t.setColumnWidth(2, 95)
            t.currentCellChanged.connect(lambda row, *_, idx=j: self.focus_help(idx, row))
            side.layout().addWidget(t, 1)
            self.focus_layout.addWidget(side, 1)
            self.focus_tables.append(t)
        self.focus_note = label("", "muted", True)
        page.layout().addWidget(self.focus_note)
        return page

    def show_focus(self, r):
        v = values(r)
        for t, (_, rows) in zip(self.focus_tables, PANELS):
            with C.QSignalBlocker(t):
                t.setRowCount(len(rows))
                for i, (k, name, sym, u) in enumerate(rows):
                    value = key_value(v, k)
                    display = f"{value:.6g}" if isinstance(value, float) else fmt(value)
                    for j, txt in enumerate((f"{name}  {sym}", display, u)):
                        cell = W.QTableWidgetItem(txt)
                        cell.setToolTip(
                            f"{name}  {sym}    {fmt(value) if value is None else value}  {u}\n"
                            + (NOTES.get(k) or help_for(k)[0])
                        )
                        if j == 1:
                            cell.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                            if value is not None:
                                self.emphasize(cell)
                        t.setItem(i, j, cell)
        msg = "ε = SΦ / (2kᵢ²Lₛ)    ·    互感倒数按绝对值换算"
        if r.solver.method == "fit":
            msg += "    ·    ΔVpp 为正弦估计"
        if r.diagnostics.get("ap_missing"):
            msg += "    ·    未给 Ap，场量留空"
        if any(v.get(k) is None for k in ("LFL", "LCL", "Rx", "Rh")):
            msg += "    ·    未启用项显示横线"
        self.focus_note.setText(msg)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.fit_focus()

    def fit_focus(self):
        if hasattr(self, "focus_layout"):
            self.focus_layout.setDirection(
                W.QBoxLayout.TopToBottom if self.pages.width() < 885 else W.QBoxLayout.LeftToRight
            )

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
        rank.setSizes([455, 125])
        self.out_tabs.addTab(rank, "候选排序")
        self.focus_index = self.out_tabs.addTab(self.focus_page(), "重点参数")
        self.result_tables = []
        for title, specs in [("性能", OUTPUT), ("全部设计参数", DESIGN)]:
            t = table()
            t.currentCellChanged.connect(
                lambda i, _, old, j, target=t: self.parameter(target.keys[i])
                if i >= 0 and i < len(target.keys)
                else None
            )
            t.keys = []
            self.result_tables.append(t)
            self.out_tabs.addTab(t, title)
        panel = box(name="workspace", spacing=6)
        panel.layout().setContentsMargins(9, 8, 9, 8)
        self.fll_summary = label("", "value", True)
        self.fll_results = self.fll_table()
        panel.layout().addWidget(self.fll_summary)
        panel.layout().addWidget(self.fll_results, 1)
        self.fll_index = self.out_tabs.insertTab(3, panel, "FLL 量程")
        self.detail = W.QPlainTextEdit()
        self.detail.setReadOnly(True)
        self.out_tabs.addTab(self.detail, "模型与约束")
        plot = box(padding=10)
        plot_bar = box(False, spacing=8)
        plot.layout().addWidget(plot_bar)
        self.plot_choice = Choice()
        plot_bar.layout().addWidget(self.plot_choice, 1)
        self.map_controls = {}
        for key, caption in [("x", "横轴"), ("y", "纵轴"), ("metric", "着色")]:
            tag = label(caption, "muted")
            choice = Choice()
            choice.setMinimumWidth(85)
            plot_bar.layout().addWidget(tag)
            plot_bar.layout().addWidget(choice)
            self.map_controls[key] = (tag, choice)
            choice.currentIndexChanged.connect(lambda _, k=key: self.map_changed(k))
            tag.hide()
            choice.hide()
        self.map_name = ""
        self.extra_map = None
        self.slice_button = button(
            "计算切片", self.toggle_slice, tip="按当前候选固定其余自由量，单独计算最多 18 × 18 点。不会加入优化或改变排名。"
        )
        plot_bar.layout().addWidget(self.slice_button)
        self.slice_button.hide()
        self.map_note = label("", "muted", True)
        self.map_note.hide()
        plot.layout().addWidget(self.map_note)
        self.canvas = FigureCanvasQTAgg(Figure(figsize=(7, 4), layout="constrained"))
        self.canvas.setMinimumSize(180, 155)
        plot.layout().addWidget(self.canvas, 1)
        self.plot_index = self.out_tabs.addTab(plot, "图与采样核查")
        self.plot_dirty = False
        self.out_tabs.currentChanged.connect(self.draw_plot)
        self.out_tabs.currentChanged.connect(self.result_help)
        self.plot_choice.currentIndexChanged.connect(self.plot_changed)
        self.result_mode.currentIndexChanged.connect(self.render)
        self.candidates.currentIndexChanged.connect(self.change_candidate)
        self.ranks.currentCellChanged.connect(
            lambda row, *_: self.candidates.setCurrentIndex(row) if row >= 0 else None
        )
        self.ranks.cellDoubleClicked.connect(lambda *_: self.out_tabs.setCurrentIndex(self.focus_index))
        self.export_button.setEnabled(False)
        return page

    def search_text(self):
        s = self.search
        state = {"feasible": "优化完成", "infeasible": "当前网格无解", "not_found": "预算内未找到"}[s.status]
        return (
            f"{state}    ·    已检查 {s.tried} / {s.total if s.total is not None else s.request['budget']}    ·    可行 {s.feasible}    ·    显示 {len(s.candidates)} "
            + ("个候选" if s.best else "个参考设计（未通过约束）")
        )

    def current(self):
        if not self.result_mode.currentIndex():
            return self.sim
        idx = self.candidates.currentIndex()
        if self.search and 0 <= idx < len(self.search.candidates):
            return self.search.candidates[idx].result

    def render(self):
        opt = bool(self.result_mode.currentIndex())
        s = self.search if opt else None
        choices = s.candidates if s else []
        self.setup_map(s)
        available = bool(choices) if opt else bool(self.sim)
        with C.QSignalBlocker(self.candidates):
            self.candidates.clear()
            self.candidates.addItems([str(i + 1) for i in range(len(choices))] if opt else ["1"])
            if s and choices:
                self.candidates.setCurrentIndex(min(self.candidate_index, len(choices) - 1))
        self.candidates.setEnabled(opt and available)
        for a in (self.import_candidate, self.save_candidate):
            a.setVisible(opt)
            a.setEnabled(available)
        self.export_button.setEnabled(bool(s) if opt else available)
        self.export_button.setText("导出" if opt else "选择目录并导出")
        self.out_tabs.setTabEnabled(0, opt)
        if s:
            keys = list(
                dict.fromkeys(
                    [
                        *[x[0] for x in s.request["objectives"]],
                        *s.grids,
                        "Bs",
                        "Fs",
                        "Vphi",
                        "BmaxA",
                        "match",
                    ]
                )
            )
            from .highlights import tolerance_count

            ranked = s.status == "feasible"
            headers = ["候选", "综合得分 ↓", "容差内 / 目标数"] if ranked else ["参考设计"]
            rows = []
            for i, item in enumerate(choices, 1):
                row = [i]
                if ranked:
                    row.extend([item.rank["score"], tolerance_count(item.rank)])
                v = values(item.result)
                rows.append(row + [v.get(k) for k in keys])
            fill(self.ranks, headers + [f"{k} ({unit(k)})" for k in keys], rows)
            if ranked:
                self.ranks.horizontalHeaderItem(2).setToolTip("满足容差的目标数 / 本次优化的目标总数。范围约束不计入目标。")
                for i, item in enumerate(choices):
                    self.ranks.item(i, 2).setToolTip(
                        "\n".join(
                            f"{title(goal[0])}    " + ("容差内" if ok else "超出容差")
                            for goal, ok in zip(s.request["objectives"], item.rank["within"])
                        )
                    )
        else:
            self.ranks.setRowCount(0)
        self.out_tabs.setCurrentIndex(0 if opt else self.focus_index)
        self.result_help(self.out_tabs.currentIndex())
        self.render_design()

    def change_candidate(self):
        self.extra_map = None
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
        note = label + "    双击查看重点参数 · 参考设计未通过全部硬约束"
        self.rank_note.setText(note)

    def render_design(self):
        opt = self.result_mode.currentIndex() == 1
        s = self.search if opt else None
        r = self.current()
        self.rank_caption(self.candidates.currentIndex(), r if opt else None)
        self.summary.setObjectName("warning" if s and not s.best else "value")
        self.summary.style().polish(self.summary)
        if not r:
            self.summary.setText(self.search_text() if s else "运行仿真或优化后可在此查看结果。")
            self.checks.setPlainText(explain(s.failures) if s else "")
            self.detail.setPlainText(explain(s.request) if s else "")
            for t in [*self.result_tables, *self.focus_tables]:
                t.setRowCount(0)
            self.focus_note.clear()
            self.show_fll(self.fll_results, self.fll_summary)
            self.plots = [self.map_name] if self.map_name else []
            with C.QSignalBlocker(self.plot_choice):
                self.plot_choice.clear()
                self.plot_choice.addItems(self.plots)
            self.canvas.figure.clear()
            self.canvas.draw_idle()
            self.plot_changed()
            return
        v = values(r)
        self.show_focus(r)
        label_values = "    ".join(
            f"{name} {fmt(v[k])} {unit(k)}"
            for name, k in [
                ("本征 B", "B"),
                ("系统 Bs", "Bs"),
                ("系统 Fs", "Fs"),
                ("|VΦ|", "Vphi"),
                ("低频单侧电子学量程 BmaxA", "BmaxA"),
            ]
        )
        self.summary.setText((self.search_text() + "\n" if opt else "") + label_values)
        self.show_fll(self.fll_results, self.fll_summary, v, "未指定反馈或未校准")
        detail = [
            "模型设置",
            explain({k: v for k, v in r.config.__dict__.items() if k not in ("source", "ports")}),
            "求解设置",
            explain(r.solver.__dict__),
            "模型提示",
            *r.warnings,
        ]
        if opt:
            i = self.candidates.currentIndex()
            self.candidate_index = i
            item = s.candidates[i]
            with C.QSignalBlocker(self.ranks):
                self.ranks.selectRow(i)
            lines = []
            conditions = []
            for k, ok in item.checks.items():
                a, b = s.request["constraints"][k]
                bound = (
                    f"≤ {fmt(b)}"
                    if a is None
                    else f"≥ {fmt(a)}"
                    if b is None
                    else f"= {fmt(a)}"
                    if a == b
                    else f"{fmt(a)} 至 {fmt(b)}"
                )
                u = "" if unit(k) == "1" else unit(k)
                rule = f"{title(k)}    {fmt(v.get(k))} {u}    要求 {bound} {u}"
                conditions.append(("满足    " if ok else "未满足    ") + rule)
                if not ok:
                    lines.append("未满足    " + rule)
            if item.rank:
                for j, (k, way, tol, *target) in enumerate(s.request["objectives"]):
                    goal = next(t for t, m in MODES.items() if m == way)
                    excess = item.rank["excesses"][j]
                    state = "容差内" if item.rank["within"][j] else f"超出容差 {fmt(excess)} {unit(k)}"
                    base = "目标值" if way == "near" else "样本最优值"
                    lines.append(
                        f"{title(k)}（{goal}）    {fmt(v[k])} {unit(k)}    {base} {fmt(item.rank['baseline'][k])}    容差 {fmt(tol)}    {state}"
                    )
            if r.warnings:
                if v.get("Iload") is not None and v["Iload"] > v["Itrace"]:
                    lines.append("满量程输入电流超过走线降额值，BmaxA 仅为电子学上限。")
                lines.append(f"另有 {len(r.warnings)} 条模型提示，详见「模型与约束」。")
            self.checks.setPlainText("\n".join(lines))
            self.checks.verticalScrollBar().setValue(0)
            detail += [
                *(["范围约束", *conditions] if conditions else []),
                "实际网格",
                explain(s.grids),
                "搜索设置",
                f"预算 {s.request['budget']}    抽样种子 {s.request['seed']}    检查 {s.tried} 点    通过 {s.feasible} 点",
                "排除原因",
                explain(s.failures),
            ]
        self.detail.setPlainText("\n".join(detail))
        for t, keys in zip(self.result_tables, (OUTPUT, DESIGN)):
            t.keys = [k for k in keys if k in v]
            fill(t, ["参数", "符号", "数值", "单位"], [[title(k), symbol(k), v[k], unit(k)] for k in t.keys])
            for i, k in enumerate(t.keys):
                if k in MARKED and v[k] is not None:
                    self.emphasize(t.item(i, 2))
        self.plots = ["白噪声分量", "变压器电感", "输入与反馈互感"]
        if self.map_name:
            self.plots.insert(0, self.map_name)
        if s:
            self.plots += ["候选排序"]
            if v.get("BmaxA") is not None:
                self.plots.append("灵敏度与量程")
        if r.series:
            self.plots += [k for k, (_, points) in r.series.items() if points]
        prev = self.plot_choice.currentText() if not self.new_plot else ""
        self.new_plot = False
        with C.QSignalBlocker(self.plot_choice):
            self.plot_choice.clear()
            self.plot_choice.addItems(self.plots)
            if prev in self.plots:
                self.plot_choice.setCurrentText(prev)
        self.plot_changed()

    def setup_map(self, search):
        self.extra_map = None
        self.new_plot = True
        self.map_name = ""
        if not search:
            return
        axes, metrics = map_choices(search)
        if not axes or not metrics:
            return
        self.map_name = (
            (
                "可行域 · 设计切片等高线"
                if search.exhaustive
                else "可行域 · 采样与切片"
                if search.request["solver"]["method"] == "fit" and search.candidates
                else "可行域 · 彩色采样点"
            )
            if len(axes) > 1
            else "可行域 · 单变量采样"
        )
        for key, (_, choice) in self.map_controls.items():
            items = metrics if key == "metric" else axes
            with C.QSignalBlocker(choice):
                choice.clear()
                for k in items:
                    choice.addItem(k, k)
                    choice.setItemData(choice.count() - 1, heading(k) + " · " + unit(k), Qt.ToolTipRole)
                widest = max(choice.fontMetrics().horizontalAdvance(k) for k in items)
                choice.setMinimumWidth(max(96, widest + 62))
                choice.setCurrentIndex(1 if key == "y" else 0)

    def map_changed(self, key):
        if key in ("x", "y"):
            self.extra_map = None
            current = self.map_controls[key][1]
            other = self.map_controls["y" if key == "x" else "x"][1]
            if current.currentIndex() == other.currentIndex() and current.count() > 1:
                with C.QSignalBlocker(other):
                    other.setCurrentIndex((current.currentIndex() + 1) % current.count())
        self.plot_changed()

    def is_map(self):
        return bool(self.map_name and self.plot_choice.currentText() == self.map_name)

    def current_map(self):
        if not self.map_name:
            return None
        view = map_spec(
            self.search,
            self.candidates.currentIndex(),
            **{k: w.currentData() for k, (_, w) in self.map_controls.items()},
        )

        return view | (self.extra_map or {})

    def toggle_slice(self):
        if self.extra_map:
            self.extra_map = None
            self.plot_changed()
            self.status("正在显示原始搜索采样。")
            return
        spec = self.current_map()
        self.cancel.clear()
        self.spawn("slice", lambda: supplemental_slice(self.search, spec, self.cancel.is_set))

    def plot_changed(self):
        active = self.is_map()
        self.slice_button.setVisible(
            active
            and not self.search.exhaustive
            and self.map_controls["x"][1].count() > 1
            and bool(self.search.candidates)
            and self.search.request["solver"]["method"] == "fit"
        )
        self.slice_button.setText("返回采样" if self.extra_map else "计算切片")
        self.slice_button.setToolTip(
            "显示原搜索点" if self.extra_map else "按当前候选固定其余自由量，单独计算最多 18 × 18 点。不会加入优化或改变排名。"
        )
        for k, (tag, w) in self.map_controls.items():
            show = active and (w.count() > 1 if k == "metric" else w.count() > 2)
            tag.setVisible(show)
            w.setVisible(show)
        self.map_note.setVisible(active)
        if self.out_tabs.currentIndex() == self.plot_index:
            self.result_help(self.plot_index)
        self.plot_dirty = True
        self.draw_plot()

    def draw_plot(self):
        if not self.plot_dirty or self.out_tabs.currentIndex() != self.plot_index:
            return
        if self.is_map():
            spec = self.current_map()
            caption = {
                "profile": "单变量采样",
                "slice": "完整网格切片",
                "scatter": "实际采样点",
                "projection": "多维采样投影，同一坐标可能对应不同设计",
            }[spec["mode"]]
            if self.extra_map:
                caption = "单独补算的等高线，未计入优化"
            if spec["fixed"]:
                caption += "   ·   其余自由量固定为当前设计值"
            self.map_note.setText(
                f"{caption}    ·    可行 {spec['feasible']} / {spec['count']}    ·    无法求值 {spec['failed']}    ·    着色 {title(spec['metric'])} ({unit(spec['metric'])})"
            )
            self.map_note.setToolTip(
                "    ".join(f"{k} = {fmt(v)} {unit(k)}" for k, v in spec["fixed"].items())
            )
            fig = self.canvas.figure
            draw_map(fig, self.search, spec)
            style_plot(fig, self.dark)
            self.plot_dirty = False
            self.canvas.draw_idle()
            return
        r = self.current()
        if r is None:
            return
        self.plot_dirty = False
        fig = self.canvas.figure
        fig.clear()
        ax = fig.subplots()
        v = values(r)
        kind = self.plot_choice.currentText()
        choices = {
            "白噪声分量": ("F", "fV", "fI", "Fs"),
            "变压器电感": ("Li", "Lp", "Lt"),
            "输入与反馈互感": ("Mi", "MFL", "MCL"),
        }
        if kind in choices:
            keys = [k for k in choices[kind] if v[k] is not None]
            bars = ax.barh(keys, [v[k] for k in keys], color="#087e8b", height=0.56)
            ax.bar_label(bars, fmt="%.5g", padding=5)
            ax.set_xlabel(unit(keys[0]))
            ax.margins(x=0.22)
        elif kind in r.series:
            labels, pts = r.series[kind]
            ax.plot([p[0] for p in pts], [p[1] for p in pts], ".-", color="#087e8b")
            ax.set(xlabel=labels[0], ylabel=labels[1])
        elif self.search:
            rows = [values(x.result) for x in self.search.candidates]
            if kind == "候选排序":
                k = self.search.request["objectives"][0][0]
                ax.plot(range(1, len(rows) + 1), [x[k] for x in rows], "o-", color="#087e8b")
                ax.set(xlabel="Rank", ylabel=k + " (" + unit(k) + ")")
            else:
                ax.scatter([x["Bs"] for x in rows], [x["BmaxA"] for x in rows], color="#087e8b")
                ax.set(xlabel="Bs (fT/√Hz)", ylabel="BmaxA (µT)")
        ax.grid(alpha=0.18)
        style_plot(fig, self.dark)
        self.canvas.draw_idle()

    def export_result(self):
        obj = self.search if self.result_mode.currentIndex() == 1 else self.sim
        if not obj:
            return
        folder = W.QFileDialog.getExistingDirectory(self, "选择导出目录", str(Path.home()))
        if folder:
            self.cancel.clear()
            view = self.current_map() if obj is self.search else None
            self.spawn("export", lambda: export(obj, folder, view=view))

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


def start(directory=DATA_DIR):
    app = application()
    window = App(directory)
    available = window.screen().availableGeometry()
    window.resize(min(1370, available.width() - 28), min(885, available.height() - 55))
    window.show()
    app.exec()
