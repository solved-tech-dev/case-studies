# Chrono 源码

固定版本为 [10.0.0](https://github.com/projectchrono/chrono/tree/9faf13dd8f1128dd75ed233a9627027b0422c3f7)，提交号为 `9faf13dd8f1128dd75ed233a9627027b0422c3f7`。

轻量版通过 `scripts/prepare.sh` 从上游检出源码。附源码版包含 `chrono-10.0.0.tar.gz`，可离线准备 Chrono 和轮胎网格。两版都需另行安装编译工具、Eigen、NumPy、CUDA 和已授权的 PanguLU。

归档从该提交的根目录用下列命令生成，包含构建核心库所需的源码、CMake 文件、示例和指定网格。其余数据集和版本历史未收录。

```bash
git archive --format=tar.gz --prefix=chrono/ -o chrono-10.0.0.tar.gz 9faf13dd8f1128dd75ed233a9627027b0422c3f7 CMakeLists.txt CMakePresets.json CTestConfig.cmake LICENSE README.md cmake src template_project data/models/tractor_wheel/tractor_wheel_fine.INP
```

[SHA256SUMS](SHA256SUMS) 记录随包归档的校验值。准备脚本只在解压后的工作副本中将 CMake 的 Git 版本检测替换为固定提交号，以免误读上层仓库。
