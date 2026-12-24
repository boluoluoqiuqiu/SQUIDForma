"""Qt Material base, compact desktop controls and on-screen Matplotlib colors."""
from tempfile import TemporaryDirectory
from PySide6.QtGui import QFont
from PySide6.QtWidgets import QApplication, QPushButton
from qt_material import build_stylesheet
import qtawesome as qta

LIGHT = dict(
    bg="#f0f4f9",
    surface="#ffffff",
    text="#162b42",
    muted="#52677e",
    border="#d6e0ec",
    primary="#1765c0",
    soft="#e6f0fd",
    field="#f8fafd",
    warn="#a74620",
    on="#ffffff",
)
DARK = dict(
    bg="#111b24",
    surface="#1a2834",
    text="#e3edf7",
    muted="#acbfd0",
    border="#354959",
    primary="#59d6c0",
    soft="#203e42",
    field="#15212c",
    warn="#ffad82",
    on="#102826",
)


# Qt Material replaces its icon folders on each rebuild. Never share them across processes.
_icons = TemporaryDirectory(prefix="SQUIDForma-icons-", ignore_cleanup_errors=True)


def apply_theme(dark):
    app = QApplication.instance()
    colors = DARK if dark else LIGHT
    material = build_stylesheet(
        parent=_icons.name,
        theme="dark_teal.xml" if dark else "light_blue.xml",
        invert_secondary=not dark,
        extra={"font_family": "Microsoft YaHei UI", "density_scale": "-2"},
    )
    if app.font().family() != "Microsoft YaHei UI":
        app.setFont(QFont("Microsoft YaHei UI", 10))
    css = (
        """
    QWidget {font-family:"Microsoft YaHei UI","Segoe UI","Segoe UI Symbol"; font-size:10pt;
      letter-spacing:0px; color:%(text)s; background:%(surface)s; selection-background-color:%(primary)s;
      selection-color:%(on)s;}
    QFrame {border:none; border-radius:0;}
    QWidget#workspace, QStackedWidget, QSplitter {background:%(bg)s;}
    QLabel {background:transparent; padding:0; border:0; color:%(text)s;}
    QLabel#brand {font: bold 15pt "Segoe UI"; color:%(text)s;}
    QLabel#title {font-size:12pt; font-weight:600;}
    QLabel#muted, QLabel#unit {color:%(muted)s;}
    QLabel#warning {color:%(warn)s; font-weight:bold;}
    QLabel#value {color:%(primary)s; font-weight:600;}
    QFrame#card, QTabWidget::pane {background:%(surface)s; border:1px solid %(border)s; border-radius:9px;}
    QFrame#top {border:0; border-bottom:1px solid %(border)s;}
    QFrame#status {border:0; border-top:1px solid %(border)s;}
    QPushButton,QToolButton {background:%(surface)s; color:%(text)s; border:1px solid %(border)s;
      padding:5px 11px; min-height:21px; border-radius:6px; text-transform:none; font-weight:500;}
    QPushButton:hover,QToolButton:hover {background:%(soft)s; color:%(primary)s; border-color:%(primary)s;}
    QPushButton#primary {background:%(primary)s; color:%(on)s; border-color:%(primary)s; font-weight:bold; padding:6px 17px;}
    QPushButton#primary:hover {border-color:%(text)s;}
    QPushButton#nav {background:transparent; border:0; padding:8px 16px; color:%(muted)s; font-weight:600;}
    QPushButton#nav:checked,QPushButton#nav:hover {background:%(soft)s; color:%(primary)s;}
    QPushButton#link {padding:3px 5px; border:0; text-align:left; color:%(primary)s; background:transparent;}
    QPushButton#link:hover,QPushButton#link:focus {background:%(soft)s;}
    QPushButton:disabled,QComboBox:disabled,QLineEdit:disabled {color:%(muted)s; background:%(bg)s; border-color:%(bg)s;}
    QTableView QLineEdit, QLineEdit,QComboBox {padding:4px 8px; min-height:21px; border:1px solid %(border)s;
      border-radius:5px; color:%(text)s; background:%(field)s;}
    QComboBox {padding-right:22px;}
    QTableView QLineEdit:disabled {background:%(bg)s; border-color:%(bg)s;}
    QTableView QLineEdit:focus {border:1px solid %(primary)s;}
    QTabBar::tab:top {padding:7px 15px; min-height:21px;}
    QTabBar::tab:top:selected {color:%(primary)s; border-bottom:3px solid %(primary)s;}
    QComboBox::drop-down {width:24px; border:0;}
    QComboBox QAbstractItemView {background:%(surface)s; color:%(text)s; padding:4px; border:1px solid %(border)s;}
    QComboBox QAbstractItemView::item {min-height:28px;}
    QLineEdit:focus, QComboBox:focus {border:1px solid %(primary)s; background:%(surface)s;}
    QTableView QLineEdit[locked="true"] {background:%(soft)s;}
    QTableView QLineEdit[conflict="true"] {border:1px solid %(warn)s; color:%(warn)s;}
    QTabBar {background:transparent;}
    QTabBar::tab {background:transparent; border:0; color:%(muted)s; padding:10px 15px;
      min-height:20px; border-bottom:3px solid transparent; text-transform:none;}
    QTabBar::tab:selected {color:%(primary)s; border-bottom:3px solid %(primary)s; font-weight:bold;}
    QTabBar::tab:hover {background:%(soft)s;}
    QCheckBox {background:transparent; padding:3px; spacing:6px;}
    QCheckBox::indicator {width:18px; height:18px;}
    QScrollArea,QTextBrowser,QPlainTextEdit,QTableWidget,QTableView {border:0; background:%(surface)s; padding:0;}
    QHeaderView, QHeaderView::section {text-transform:none;}
    QHeaderView::section {background:%(field)s; color:%(muted)s; font-weight:600; padding:8px 9px;
      border:0; border-bottom:1px solid %(border)s;}
    QTableView {alternate-background-color:%(field)s; gridline-color:%(border)s;}
    QTableView::item {padding:1px 4px; border:0;}
    QTableView QFrame#cell {margin:0; padding:0; border:0;}
    QTableView::item:selected {background:%(soft)s; color:%(text)s;}
    QScrollBar:vertical {width:11px; background:%(field)s;}
    QScrollBar:horizontal {height:11px; background:%(field)s;}
    QScrollBar::handle {background:%(border)s; border-radius:4px; min-height:25px; min-width:25px;}
    QSplitter::handle {background:%(bg)s;}
    QMenu {padding:6px; border:1px solid %(border)s;}
    QMenu::item {padding:7px 20px 7px 28px;}
    QMenu::item:selected {background:%(soft)s; color:%(primary)s;}
    QFileDialog QToolButton {padding:2px; min-width:25px; min-height:25px;}
    QFileDialog QTreeView {border:0; background:%(field)s;}
    QToolTip {background:%(text)s; color:%(surface)s; border:0; padding:6px;}
    QProgressBar {background:%(soft)s; border:0; max-height:5px;}
    QProgressBar::chunk {background:%(primary)s;}
    """
        % colors
    )
    app.setStyleSheet(material + css)
    for widget in app.allWidgets():
        if isinstance(widget, QPushButton) and widget.property("glyph"):
            set_icon(widget, dark)


def set_icon(button, dark):
    palette = DARK if dark else LIGHT
    color = palette["on" if button.objectName() == "primary" else "primary"]
    button.setIcon(qta.icon("fa5s." + button.property("glyph"), color=color))


def style_plot(fig, dark):
    colors = DARK if dark else LIGHT
    fig.set_facecolor(colors["surface"])
    for ax in fig.axes:
        ax.set_facecolor(colors["surface"])
        ax.tick_params(colors=colors["muted"])
        for item in (ax.xaxis.label, ax.yaxis.label, ax.title):
            item.set_color(colors["text"])
        for spine in ax.spines.values():
            spine.set_color(colors["border"])
        for grid in ax.get_xgridlines() + ax.get_ygridlines():
            grid.set_color(colors["border"])
        if dark:
            for line in ax.lines:
                line.set_color(
                    {
                        "#087e8b": "#59d6c0",
                        "#486a80": "#97bce4",
                        "#233948": "#b4c8de",
                        "#ac3855": "#ff9da7",
                        "#8e476d": "#d9a3ed",
                    }.get(line.get_color(), line.get_color())
                )
            for artist in ax.texts:
                artist.set_color("#ffbd80")
            for bar in ax.patches:
                if hasattr(bar, "get_width") and bar.get_height() == 0.8:
                    bar.set_facecolor(colors["primary"])
        legend = ax.get_legend()
        if legend:
            legend.get_frame().set_facecolor(colors["surface"])
            for label in legend.get_texts():
                label.set_color(colors["text"])
            for key, line in zip(legend.get_lines(), ax.lines):
                key.set_color(line.get_color())
