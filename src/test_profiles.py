"""Exercise each user profile twice without touching real preferences."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from main import MODELS, import_module


def check(stage, profile):
    for key in MODELS:
        module = import_module(key + ".presets")
        assert module.DATA_DIR == Path(os.environ["LOCALAPPDATA"]) / "SQUIDForma" / key
        lib = module.Library()
        for mode in ("sim", "opt"):
            rows = lib.entries(mode)
            value = module.defaults(mode)
            value["marker"] = [profile, key, 1.2345678901234567]
            if stage == "write":
                assert rows == []
                lib.save(mode, "同名", value)
            else:
                [(item, name)] = rows
                assert name == "同名" and lib.load(item)["marker"] == value["marker"]
                lib.save(mode, "更新", value, item)
                assert lib.entries(mode) == [(item, "更新")]
                lib.delete(item)
                assert not lib.entries(mode)
        lib.db.close()


if __name__ == "__main__":
    if len(sys.argv) > 1:
        check(*sys.argv[1:])
    else:
        with tempfile.TemporaryDirectory() as tmp:
            for stage in ("write", "read"):
                for profile in ("A", "B"):
                    subprocess.run([sys.executable, __file__, stage, profile], check=True,
                                   env=dict(os.environ, LOCALAPPDATA=str(Path(tmp) / profile)))
        print("PASS")
