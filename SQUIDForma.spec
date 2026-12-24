# -*- mode: python ; coding: utf-8 -*-
from PyInstaller.utils.hooks import collect_data_files
from PyInstaller.utils.hooks import collect_all

datas = [('src/directly_coupled/pickup_mesh.csv', 'directly_coupled'), ('src/ketchen/pickup_mesh.csv', 'ketchen')]
binaries = []
hiddenimports = ['drung.ui', 'barewasher.ui', 'directly_coupled.ui', 'ketchen.ui']
datas += collect_data_files('qtawesome')
tmp_ret = collect_all('qt_material')
datas += tmp_ret[0]; binaries += tmp_ret[1]; hiddenimports += tmp_ret[2]


a = Analysis(
    ['src/main.py'],
    pathex=['src'],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[],
    noarchive=False,
    optimize=0,
)
# Qt uses the Windows ICU API. Anaconda ICU exports versioned symbols.
a.binaries = [b for b in a.binaries if b[0].lower() not in {"icuuc.dll", "icudt73.dll"}]
from pathlib import Path
import scipy
sobol = Path(scipy.__file__).parent / 'stats' / '_sobol_direction_numbers.npz'
assert sobol.is_file()
a.datas = [d for d in a.datas if 'sample_data' not in d[0] and not d[0].endswith(sobol.name)]
a.datas.append((str(Path('scipy/stats') / sobol.name), str(sobol), 'DATA'))
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name='SQUIDForma',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)
