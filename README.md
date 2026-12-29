# SQUIDForma

四构型 SQUID 磁强计设计工具，支持单点仿真、多目标优化、候选设计复算和结果导出。

## [⬇ 下载 SQUIDForma.exe · Windows x64 · v0.1.2](https://github.com/boluoluoqiuqiu/SQUIDForma/releases/download/v0.1.2/SQUIDForma.exe)

适用于 **Windows 10 / 11（64 位）**。单文件约 149 MB，下载后双击运行，无需安装 Python。

[版本说明](https://github.com/boluoluoqiuqiu/SQUIDForma/releases/tag/v0.1.2) · [SHA-256 校验文件](https://github.com/boluoluoqiuqiu/SQUIDForma/releases/download/v0.1.2/SHA256SUMS.txt) · [许可与第三方声明](https://github.com/boluoluoqiuqiu/SQUIDForma/releases/download/v0.1.2/SQUIDForma-v0.1.2-Licenses.zip) · [下载源码 ZIP](https://github.com/boluoluoqiuqiu/SQUIDForma/archive/refs/tags/v0.1.2.zip)

## 快速开始

1. **启动程序**　双击 `SQUIDForma.exe`，选择 Drung、Bare Washer、Directly-Coupled 或 Ketchen。
2. **运行仿真**　进入「数值仿真」，按各字段标注的单位填写参数，点击「运行仿真」。首次使用时数值框为空，留空不代表零。
3. **保存参数**　在页面顶部点击「保存」并为预设命名。下次从「参数预设」下拉框选择即可加载。仿真和优化预设按构型分别保存。
4. **切换构型**　关闭当前设计窗口即可返回首页。若正在求解，请先取消或等待结束。

> **启动提示**
>
> 如果提示缺少 `VCRUNTIME140.dll` 或 `MSVCP140.dll`，请安装[微软官方 Visual C++ v14 x64 运行库](https://aka.ms/vc14/vc_redist.x64.exe)，然后重新打开程序。
>
> 当前 EXE 未做数字签名。请从本仓库下载，在下载目录打开 PowerShell，运行 `Get-FileHash .\SQUIDForma.exe -Algorithm SHA256`，将结果与上方校验文件中 `SQUIDForma.exe` 对应的值比对。

![SQUIDForma 四构型选择窗口](home.png)

## 构型与计算基线

|入口|计算基线|
|---|---|
|Drung|1.7.0|
|Bare Washer|1.3.1|
|Directly-Coupled|1.1.0|
|Ketchen|1.5.2|

## 仿真与优化

Bare Washer 可在「结与读出」中填写 SQUID 电感并联阻尼电阻 Rd（Ω）。留空或填 inf 表示开路。有限阻尼的经验估算采用 Drung 等（1995）式 (13)–(17)，噪声公式在 Rd = R 条件下校核，其他阻值属于外推。

「数值仿真」的「参数预设」下拉框提供 [5 mm 大垫圈论文示例](https://doi.org/10.3390/s24123998)。加载后可另存为个人预设。示例假设 Rd = R，反馈和量程参数仅作演示。该器件的 βc 较高，仿真电压摆幅和传递系数与论文实测值相差较大，请勿用作标定值。

以 Drung 为例，仿真完成后可查看系统磁场白噪声 Bs（fT/√Hz）和系统磁通白噪声 Fs（µΦ₀/√Hz）。

在「多目标优化」页设置范围约束和优化目标，填写预算及当前模型需要的种子等参数。点击「核对并优化」，检查实际搜索区间、网格和硬约束后再确认运行。选中可行候选后，可导入仿真页复算，或导出到指定目录。

要从空白开始，请在预设菜单选择「新建 · 空白输入」。可选输入按字段帮助处理，例如外接拾取环的面积可留空。

Ketchen 的部分器件几何与电路参数没有内置参考值。调用 Python 接口时应显式传入所启用的独立量，优化时明确给定范围和步长。开放区间按模型的搜索边界处理。没有历史参考值时以区间中点起步，因此有限预算下采样顺序可能与旧版不同。两份拾取环网格是计算资源，请保留在各自包目录。

例如在 Ketchen 单点页填入孔尺寸 d 为 64 µm、垫圈宽度 wp 为 368 µm，外尺寸 D 留空且不锁定。补齐其余启用的独立输入后，程序可反算出 D 为 800 µm。若同时缺少内外尺寸，单凭宽度无法确定两者，需再填写其中一个。此例为合成几何，仅说明联动关系。

各构型参数与端口约定独立。查看字段帮助确认模型适用范围。缺值不能当作零，预算内未找到解不能推出物理上无解。外接拾取环缺少有效面积时，磁场指标可能为空。设计结果仍需通过实验核实。

## 个人预设与升级

个人预设仅保存在本机。按 `Win + R`，输入 `%LOCALAPPDATA%\SQUIDForma` 并回车，即可打开当前 Windows 用户的数据目录。每个构型首次打开时，会在各自的子目录中创建 `workspace.sqlite3`。程序不会自动导入原四个独立程序的数据库。

更新前请退出程序并备份整个数据目录，导出文件另行备份。使用 EXE 时，下载新版后直接运行即可，同一 Windows 用户可继续使用原有的 SQUIDForma 预设。

## 从源码运行（可选）

使用 EXE 的用户可以跳过本节。[下载 v0.1.2 源码 ZIP](https://github.com/boluoluoqiuqiu/SQUIDForma/archive/refs/tags/v0.1.2.zip) 并解压。安装 Python 3.11 后，在包含 `requirements.txt` 的目录打开 PowerShell，运行以下命令。

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe src/main.py
~~~

### 源码自检

在已安装依赖的环境中运行以下命令。自检使用临时用户目录。

~~~powershell
.\.venv\Scripts\python.exe src/test_profiles.py
.\.venv\Scripts\python.exe src/test_ketchen.py
.\.venv\Scripts\python.exe src/main.py --verify ketchen
~~~

## 反馈与引用

反馈请在 [Issues](https://github.com/boluoluoqiuqiu/SQUIDForma/issues) 提供版本、构型、可公开的最小输入及复现步骤。请勿上传个人数据库。引用请注明 SQUIDForma 版本、构型、计算基线和相应版本页面，模型文献见字段帮助。

## 使用许可

© 2026 boluoluoqiuqiu。源码和 Windows 编译版适用[非商业使用许可](LICENSE.md)。个人、企业、高校和科研机构等主体如需商用，均须事先取得单独书面授权。请通过 [GitHub Issues](https://github.com/boluoluoqiuqiu/SQUIDForma/issues/new) 联系，勿在公开问题中提交保密信息。第三方依赖按各自许可使用，详见[源码依赖说明](THIRD_PARTY.md)和 [Windows 版许可附件](https://github.com/boluoluoqiuqiu/SQUIDForma/releases/download/v0.1.2/SQUIDForma-v0.1.2-Licenses.zip)。
