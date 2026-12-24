"""Offline diagnostic for the installed GUI and numerical runtime."""
import hashlib
import json
import os
import sys
import tempfile
import time
import traceback
from importlib import import_module
from pathlib import Path


def canonical(x):
    if x is None or isinstance(x, (str, int, bool)):
        return x
    if isinstance(x, float):
        return {"f64": x.hex()}
    if callable(x):
        return "@callback"
    if isinstance(x, dict):
        return {str(k): canonical(v) for k, v in x.items()}
    if isinstance(x, (set, frozenset)):
        return sorted(map(canonical, x), key=str)
    if isinstance(x, (tuple, list)):
        return list(map(canonical, x))
    if hasattr(x, "tolist"):
        return canonical(x.tolist())
    return {"class": type(x).__qualname__, "fields": canonical(vars(x))}


def digest(obj):
    raw = json.dumps(canonical(obj), sort_keys=True, ensure_ascii=False, allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def verify(key):
    root = Path(tempfile.mkdtemp(prefix="SQUIDForma-"))
    os.environ.update(LOCALAPPDATA=str(root), NUMBA_CACHE_DIR=str(root / "cache"),
                      QT_QPA_PLATFORM="offscreen")
    log = (root / "run.log").open("w", encoding="utf8", buffering=1)
    sys.stdout = sys.stderr = log
    try:
        test(key, root)
    except Exception:
        traceback.print_exc()
        sys.exit(1)


def test(key, root):
    from openpyxl import load_workbook
    ui = import_module(key + ".ui")
    app = ui.application()
    win = ui.App()
    win.show()
    app.processEvents()
    win.review = lambda *args: True
    results = {"calls": []}

    def monitor(name, func):
        def call(*args, **kwargs):
            results["calls"].append([name, "input", digest([args, kwargs])])
            out = func(*args, **kwargs)
            results["calls"].append([name, "output", digest(out)])
            return out
        return call

    for name in ("evaluate", "prepare_optimization", "run_optimization", "optimize"):
        if hasattr(ui, name):
            setattr(ui, name, monitor(name, getattr(ui, name)))

    def run(mode):
        win.run(mode)
        deadline = time.monotonic() + 300
        while win.busy:
            app.processEvents()
            time.sleep(.01)
            if time.monotonic() > deadline:
                raise TimeoutError(mode)
        app.processEvents()
        print(mode, "done")

    for page, mode in enumerate(("sim", "opt")):
        assert not win.lib.entries(mode)
        win.navigate(page)
        win.restore(mode, ui.defaults(mode))
        run(mode)
        if not page:
            results["sim"] = digest(win.sim)
    search = win.search
    ket = key == "ketchen"
    rows = [c.result for c in search.candidates] if ket else search.designs
    results["default"] = [search.status, len(rows), digest(search)]
    win.ranks.setCurrentCell(1, 1)
    app.processEvents()
    win.import_candidate.click()
    app.processEvents()
    results["refill"] = digest(win.snapshot("sim"))
    run("sim")
    assert win.sim.values == rows[1].values
    results["recomputed"] = digest(win.sim)
    if ket:
        from ketchen.records import export, replay
        folder = export(search, root)
        assert [r.values for r in replay(folder / "records.json")] == [r.values for r in rows]
    else:
        folder = ui.export(root, search=search)
    record = folder / "records.json"
    if record.exists():
        results["records"] = hashlib.sha256(record.read_bytes()).hexdigest()
    book = load_workbook(next(folder.glob("*.xlsx")), read_only=True)
    results["workbook"] = {sheet.title: digest([row for row in sheet.values if row[0] != "导出时间"])
                           for sheet in book}
    book.close()
    win.dirty = dict(sim=False, opt=False)
    win.close()
    (root / (key + ".json")).write_text(json.dumps(results), encoding="utf8")
    print("PASS")
