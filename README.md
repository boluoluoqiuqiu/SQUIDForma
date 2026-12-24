# SQUIDForma

四构型 SQUID 磁强计设计工具。用于单点仿真、约束优化、查看候选设计和导出计算结果。

![构型选择窗口](home.png)

## 在 Windows x64 上使用

[下载 v0.1.0 源码 ZIP](https://github.com/boluoluoqiuqiu/SQUIDForma/archive/refs/tags/v0.1.0.zip) 并解压。本版仅发布源码，不提供 EXE。安装 Python 3.11 后，在包含 requirements.txt 的目录打开 PowerShell，运行以下命令。

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe src/main.py
~~~

选择构型进入独立设计窗口，关闭后返回首页。正在求解时请先取消或等待结束。

|入口|计算基线|
|---|---|
|Drung|1.7.0|
|Bare Washer|1.3.1|
|Directly-Coupled|1.1.0|
|Ketchen|1.5.2|

## 第一次计算

选择 Drung，按你的设计填写单点仿真输入。新建页面的数值框为空，模型选项和单位保留。缺少必填值时根据提示补齐。运行后检查系统磁场白噪声 Bs（fT/√Hz）和系统磁通白噪声 Fs（µΦ₀/√Hz）。在优化页选择范围约束或优化目标，输入预算，并按当前模型填写种子等设置。先核对实际搜索区间、网格和硬约束，再运行。选中可行候选并导入单点页复算，导出时选择自己的目录。

有已保存预设时可以恢复个人输入。要从空白开始，请在预设菜单选择“新建 · 空白输入”。可选输入仍按字段帮助处理，例如外接拾取环的面积可留空。任意、单边界和自动反算保留各模型的搜索含义，留空并不等于零。

Ketchen 的部分器件几何与电路参数没有内置参考值。调用 Python 接口时应显式传入所启用的独立量，优化时明确给定范围和步长。开放区间按模型的搜索边界处理。没有历史参考值时以区间中点起步，因此有限预算下采样顺序可能与旧版不同。两份拾取环网格是计算资源，请保留在各自包目录。

例如在 Ketchen 单点页填入孔尺寸 d 为 64 µm、垫圈宽度 wp 为 368 µm，外尺寸 D 留空且不锁定。补齐其余启用的独立输入后，程序可反算出 D 为 800 µm。若同时缺少内外尺寸，单凭宽度无法确定两者，需再填写其中一个。此例为合成几何，仅说明联动关系。

各构型参数与端口约定独立。查看字段帮助确认模型适用范围。缺值不能当作零，预算内未找到解不能推出物理上无解。外接拾取环缺少有效面积时，磁场指标可能为空。设计结果仍需通过实验核实。

## 数据和升级

个人预设初始为空。每个 Windows 用户在 %LOCALAPPDATA%\SQUIDForma 下按包名分目录保存 workspace.sqlite3。程序不自动导入旧库。退出后备份整个数据目录，再更新源码。导出文件另行备份。

## 自检与反馈

在已安装依赖的环境中运行以下命令。自检使用临时用户目录。

~~~powershell
.\.venv\Scripts\python.exe src/test_profiles.py
.\.venv\Scripts\python.exe src/test_ketchen.py
.\.venv\Scripts\python.exe src/main.py --verify ketchen
~~~

反馈请在 [Issues](https://github.com/boluoluoqiuqiu/SQUIDForma/issues) 提供版本、构型、可公开的最小输入及复现步骤。请勿上传个人数据库。引用请注明 SQUIDForma 版本、构型、计算基线和相应版本页面，模型文献见字段帮助。

## 使用许可

© 2026 boluoluoqiuqiu。按[非商业使用许可](LICENSE.md)公开源码。个人、企业、高校和科研机构等主体如需商用，均须事先取得单独书面授权。请通过 [GitHub Issues](https://github.com/boluoluoqiuqiu/SQUIDForma/issues/new) 联系，勿在公开问题中提交保密信息。第三方依赖遵循[各自许可](THIRD_PARTY.md)。
