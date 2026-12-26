# 源码来源与改动

上游为 [hpfem/hermes2d](https://github.com/hpfem/hermes2d/tree/b8c01ee64bb1c231e4cb7f7c9f3c39ea8549cc29)，固定提交为 `b8c01ee64bb1c231e4cb7f7c9f3c39ea8549cc29`。保留上游的版权声明及 [许可证文本](LICENSE)。上游归档中的独立第三方组件沿用各自的许可说明。

| 案例 | 上游目录 | 本目录的改动 |
| --- | --- | --- |
| 二维线弹性 | tutorial/08-system | P4 双分量空间，六次均匀细化，导出竖向位移 |
| 稳态传热 | tutorial/06-bc-newton | P5，均匀及凹角局部细化，导出温度 |
| Poisson 方程 | tutorial/04-bc-dirichlet | P5，七次均匀细化，导出标量解 |

2026 年 12 月 26 日整理。案例沿用原教程的网格和弱形式，替换求解与图形显示流程，增加文件交换和 VTK 输出。[兼容补丁](adapter/compiler.patch) 处理模板名称查找、常量表达式及无图形界面构建。[headless.cpp](adapter/headless.cpp) 用于无图形界面的案例构建，不启用上游 Python 求解路径。

PanguLU 求解程序是独立的可执行文件。SDK、授权和 CUDA 运行环境均由使用者单独配置。
