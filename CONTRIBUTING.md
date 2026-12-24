# 维护和发布

从 main 建分支，按构型和目的拆分提交。算法改动记录文献、单位、影响、误差及重验结果。保留旧版本标签。界面改动对照相同输入的实际请求、全精度结果、候选排序、回填及导出。

按 README 准备环境，安装 PyInstaller 6.22.3，在仓库根目录运行 build.ps1。产物在 dist。测试四个包名 drung、barewasher、directly_coupled、ketchen，例如运行下列命令。诊断会在临时目录创建 SQUIDForma- 前缀的独立文件夹，保留 run.log、导出及 JSON 摘要供比对。

~~~powershell
Start-Process .\dist\SQUIDForma.exe -ArgumentList '--verify','drung' -Wait
Get-FileHash .\dist\SQUIDForma.exe -Algorithm SHA256
~~~

检查全历史、资源授权、依赖许可证和包内文件。确认账号、源码许可和下载权限后才可发布。更新变更日志，复核 SHA-256，按版本打标签，创建 Release，重新下载验证哈希。
