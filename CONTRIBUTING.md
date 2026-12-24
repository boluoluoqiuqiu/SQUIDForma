# 维护和发布

从 main 建分支，按构型和目的拆分提交。算法改动记录文献、单位、影响和重验结果。保留旧版本标签。界面改动对照相同输入的实际请求、全精度结果、候选排序、回填及导出。不要把个人预设、原始数据和本地构建产物加入仓库。

按 README 准备环境。运行 python src/test_profiles.py 和 python src/test_ketchen.py，再分别用 drung、barewasher、directly_coupled 和 ketchen 执行 python src/main.py --verify 包名。该检查覆盖空白页面和空输入拦截。数值回归需另外提供明确输入。

本次仅准备源码。发布前核对全历史、资源、依赖和正式许可。通过审核后按版本打标签，对照下载的源码重新运行测试。仅供本地开发时，可安装 PyInstaller 6.22.3 后在根目录运行 build.ps1。打包结果不随源码发布。
