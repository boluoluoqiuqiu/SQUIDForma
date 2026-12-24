"""Offline GUI check in a disposable user profile."""
import os
import sys
from importlib import import_module
from pathlib import Path
import tempfile


def verify(key):
    with tempfile.TemporaryDirectory() as temp:
        os.environ.update(LOCALAPPDATA=temp, NUMBA_CACHE_DIR=str(Path(temp) / "cache"),
                          QT_QPA_PLATFORM="offscreen")
        ui = import_module(key + ".ui")
        app = ui.application()
        errors = []
        def reject(*args):
            raise AssertionError(str(args[1:]))
        ui.W.QMessageBox.warning = ui.W.QMessageBox.critical = reject
        window = ui.App()
        window.error = lambda exc: errors.append(str(exc))
        window.spawn = reject
        window.show()
        for page, mode in enumerate(("sim", "opt")):
            window.navigate(page)
            app.processEvents()
            window.refresh()
            data = window.snapshot(mode)
            assert not window.lib.entries(mode)
            values = data["values"] if page == 0 else {k: "".join(row[1:]) for k, row in data["rows"].items()}
            assert not any(values.values()), {k:v for k,v in values.items() if v}
            for name, widget in window.configs[mode].items():
                if isinstance(widget, ui.W.QLineEdit):
                    assert not widget.text(), (name, widget.text())
            window.run(mode)
            assert len(errors) == page + 1 and not window.busy
            ui.W.QMessageBox.question = lambda *args: ui.W.QMessageBox.Yes
            window.manage(mode, "new")
            assert window.snapshot(mode) == data
            window.dirty[mode] = False
        assert window.close()
        if not getattr(sys, "frozen", False):
            print(key, "PASS")
