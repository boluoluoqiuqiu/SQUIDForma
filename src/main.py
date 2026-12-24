import os
import sys
from pathlib import Path
from importlib import import_module
from PySide6 import QtCore as C, QtWidgets as W

MODELS = {
    "drung": "Drung",
    "barewasher": "Bare Washer",
    "directly_coupled": "Directly-Coupled",
    "ketchen": "Ketchen",
}


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--verify" and sys.argv[2] in MODELS:
        from diagnostic import verify
        verify(sys.argv[2])
        return
    if len(sys.argv) == 2 and sys.argv[1] in MODELS:
        key = sys.argv[1]
        os.environ["NUMBA_CACHE_DIR"] = str(Path(os.environ["LOCALAPPDATA"]) / "SQUIDForma" / key / "cache")
        import_module(key + ".ui").start()
        return
    app = W.QApplication([])
    home = W.QWidget()
    home.setWindowTitle("SQUIDForma")
    home.setStyleSheet("""
        QWidget { background:#11293c; color:white; font: 11pt 'Microsoft YaHei UI'; }
        QPushButton { text-align:left; padding:14px; background:#20435b; border-radius:7px; }
        QPushButton:hover, QPushButton:focus { background:#116e73; }
    """)
    layout = W.QVBoxLayout(home)
    layout.setContentsMargins(32,30,32,30)
    layout.setSpacing(12)
    layout.addWidget(W.QLabel("<span style='font-size:24pt;color:#78e2cf'>SQUIDForma</span>"))
    layout.addWidget(W.QLabel("四构型 SQUID 磁强计设计工具"))
    child = C.QProcess(home)

    def launch(key):
        args = [] if getattr(sys, "frozen", False) else [str(Path(__file__).resolve())]
        home.hide()
        child.start(sys.executable, args + [key])

    def finished(code, *_):
        home.show()
        if code:
            W.QMessageBox.warning(home, "SQUIDForma", "设计窗口异常退出，请检查本地数据目录与运行环境。")

    child.finished.connect(finished)
    child.errorOccurred.connect(lambda err: finished(1) if err == C.QProcess.FailedToStart else None)
    for key, label in MODELS.items():
        button = W.QPushButton(label)
        button.clicked.connect(lambda checked=False, k=key: launch(k))
        layout.addWidget(button)
    layout.addWidget(W.QLabel("关闭设计窗口即可返回此处切换构型。"))
    home.resize(440,460)
    home.show()
    app.exec()


if __name__ == "__main__":
    main()

