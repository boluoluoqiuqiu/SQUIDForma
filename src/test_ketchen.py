"""Synthetic dimensions for regression only. No GUI presets or user files."""
from math import isclose
import unittest
import os
import tempfile
from pathlib import Path

from ketchen import Config, evaluate, optimize
from ketchen.linkage import link
from ketchen.parameters import BASE, independent_inputs


def design(cfg):
    values = {key: BASE[key] for key in independent_inputs(cfg)}
    synthetic = dict(d=64, D=800, Ni=32, Nc=12, dc=72, Dc=360, Rx=25, Cx=150, lh=400, wh=10)
    values.update({k: v for k, v in synthetic.items() if k in values})
    return values


class NoPreset(unittest.TestCase):
    def test_inverses(self):
        cfg = Config()
        p = design(cfg)
        reference = evaluate(p, cfg).values
        for key, measured in (("D", "wp"), ("d", "wp"), ("lh", "Rh"), ("wh", "Rh"), ("d", "Mi")):
            with self.subTest(key=key, measured=measured):
                inputs = p.copy()
                del inputs[key]
                locks = set(inputs)
                inputs[measured] = reference[measured]
                solved, values, _, conflicts = link(inputs, locks, [measured], cfg)
                self.assertFalse(conflicts)
                self.assertTrue(isclose(solved[key], p[key], rel_tol=1e-8))
                self.assertTrue(isclose(values[measured], reference[measured], rel_tol=1e-9))

    def test_unconstrained_missing_inputs(self):
        cfg = Config()
        p = design(cfg)
        for key in ("d", "D", "Ni", "lh", "wh", "Rx", "dc"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                link({**p, key: None}, set(), [], cfg)
        with self.assertRaisesRegex(ValueError, "D"):
            link({**p, "d": None, "D": None, "wp": 25}, set(), ["wp"], cfg)

    def test_blank_editor_to_result(self):
        from ketchen import ui
        os.environ["QT_QPA_PLATFORM"] = "offscreen"
        app = ui.application()
        with tempfile.TemporaryDirectory() as tmp:
            win = ui.App(Path(tmp))
            try:
                self.assertFalse(win.lib.entries("sim"))
                self.assertFalse(win.lib.entries("opt"))
                self.assertFalse(any(w.text() for w in win.fields.values()))
                cfg, solver = win.configuration("sim")
                p = design(cfg)
                for k, v in p.items():
                    if k != "D" and v is not None:
                        win.fields[k].setText(str(v))
                win.fields["wp"].setText(str((p["D"] - p["d"]) / 2))
                win.edit_sim("wp")
                result, _, _ = win.linked(cfg)
                self.assertEqual(result["D"], p["D"])
                self.assertEqual(evaluate(result, cfg, solver).values, evaluate(p, cfg, solver).values)
                self.assertEqual(float(win.fields["D"].text()), p["D"])
                win.navigate(1)
                for k, v in p.items():
                    if k not in win.rows or v is None or k == "Rd":
                        continue
                    role, low, high, step = win.rows[k]
                    role.setCurrentText("范围约束")
                    low.setText("30" if k == "Ni" else str(v))
                    high.setText("34" if k == "Ni" else str(v))
                    if k == "Ni":
                        step.setText("1")
                win.configs["opt"]["budget"].setText("32")
                win.configs["opt"]["search_seed"].setText("42")
                search = optimize(**win.opt_inputs())
                self.assertEqual(search.tried, 5)
                self.assertTrue(search.candidates)
                self.assertFalse(win.lib.entries("opt"))
            finally:
                win.dirty = dict(sim=False, opt=False)
                win.close()
                app.processEvents()

    def test_search(self):
        cfg = Config()
        fixed = design(cfg)
        del fixed["Ni"]
        for lo, hi in ((31, 33), (29, None), (None, 35), (None, None)):
            with self.subTest(lo=lo, hi=hi):
                r = optimize(fixed, {"Ni": (lo, hi, 1)}, config=cfg, budget=32)
                self.assertTrue(r.candidates)
                for c in r.candidates:
                    turns = c.result.design["Ni"]
                    self.assertEqual(turns, int(turns))
                    self.assertTrue((lo or 1) <= turns <= (hi or 300))
                    self.assertEqual(c.result.values, evaluate({**fixed, "Ni": turns}, cfg).values)


if __name__ == "__main__":
    unittest.main()
