# SQUIDForma

四构型 SQUID 磁强计设计工具。用于单点仿真、约束优化、查看候选设计和导出计算结果。

![构型选择窗口](home.png)

## 在 Windows x64 上使用

当前为本地候选版 0.1.0-rc.1，尚未公开发布。发布后从本仓库 Releases 下载 SQUIDForma.exe，对照 SHA256SUMS.txt 校验后双击运行，无需安装 Python。单文件首次解压和数值编译需要时间。

|入口|计算基线|
|---|---|
|Drung|1.7.0|
|Bare Washer|1.3.1|
|Directly-Coupled|1.1.0|
|Ketchen|1.5.2|

例如选择 Drung，保留默认输入运行单点仿真，检查系统磁场白噪声 Bs（fT/√Hz）和系统磁通白噪声 Fs（µΦ₀/√Hz）。切到优化页，核对搜索范围、步长和硬约束，确认后求解。选中可行候选并导入单点页复算。导出时选择自己的目录。关闭设计窗口返回首页，运行中请先取消或等待结束。

各构型参数与端口约定独立。查看字段帮助确认模型适用范围。缺值不能当作零，预算内未找到解不能推出物理上无解。外接拾取环缺少有效面积时，磁场指标可能为空。设计结果仍需通过实验核实。

## 数据和升级

个人预设初始为空。每个 Windows 用户在 %LOCALAPPDATA%\SQUIDForma 下按包名分目录保存 workspace.sqlite3。程序不自动导入旧库。退出后备份整个数据目录，再替换可执行文件。导出文件另行备份。

## 源码运行与反馈

在 Windows 独立 Python 环境执行以下命令。

~~~powershell
python -m pip install -r requirements.txt
python src/main.py
python src/test_profiles.py
~~~

反馈请在 Issues 提供版本、构型、可公开的最小输入及复现步骤。请勿上传个人数据库。引用请注明 SQUIDForma 版本、构型、计算基线和相应版本页面，模型文献见字段帮助。
