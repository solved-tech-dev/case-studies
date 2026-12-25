# 来源与许可

本目录的五个示例采用 FreeFEM 官方文档和示例库中的模型，改为在脚本中生成分区网格，由统一插件装配、施加边界条件并调用求解器。下表链接指向核对过的上游版本。

| 本地算例 | 上游来源 | 本目录的改动 |
| --- | --- | --- |
| [plates](examples/plates) | FreeFEM 文档贡献者，[三维电容器示例](https://github.com/FreeFem/FreeFem-doc/blob/4f1ea8027f048aeebe5b0d4a6c52e6fb770c0f65/source/tutorials/scripts/matlab_octave_3d_examples.edp) | 以规则四面体网格表示长方体和两块内嵌电极，装配后指定等势面并引入非齐次边界延拓。 |
| [waterhead](examples/waterhead) | FreeFEM 贡献者，[freeboundary.edp](https://github.com/FreeFem/FreeFem-sources/blob/754dae8ae8f858784ad46b2f46dfd7862829cb5a/examples/tutorial/freeboundary.edp) | 固定初始自由面，提取水头方程 Pu，使用梯形分区网格。 |
| [periodic](examples/periodic) | FreeFEM 贡献者，[cube-period.md](https://github.com/FreeFem/FreeFem-sources/blob/754dae8ae8f858784ad46b2f46dfd7862829cb5a/examples/3d/cube-period.md) | 用全局 P2 自由度编号实现三向周期条件，并固定一个参考点。 |
| [insulated](examples/insulated) | P. Jolivet、F. Nataf，[diffusion-hpddm-2d-PETSc.edp](https://github.com/FreeFem/FreeFem-sources/blob/754dae8ae8f858784ad46b2f46dfd7862829cb5a/examples/hpddm/diffusion-hpddm-2d-PETSc.edp) | 保留单位源和混合边界，改为按网格列划分子域，两端均使用 PCG 与 Jacobi。 |
| [flux](examples/flux) | FreeFEM 贡献者，[lapacienprecon.edp](https://github.com/FreeFem/FreeFem-sources/blob/754dae8ae8f858784ad46b2f46dfd7862829cb5a/examples/misc/lapacienprecon.edp) | 保留定温、定通量和 Robin 边界，将原例的内层 CG 预条件改为 Jacobi。 |

[FreeFEM 文档许可](https://github.com/FreeFem/FreeFem-doc/blob/4f1ea8027f048aeebe5b0d4a6c52e6fb770c0f65/LICENSE)和 [FreeFEM 源码许可](https://github.com/FreeFem/FreeFem-sources/blob/754dae8ae8f858784ad46b2f46dfd7862829cb5a/LICENSE.md)均采用 GNU LGPL 第 3 版。示例中源自上游的部分沿用其许可。随附 [LGPL v3](licenses/LGPL-3.0.txt) 和 [GPL v3](licenses/GPL-3.0.txt) 文本。

本目录新增的适配层和复现工具沿用同仓库 FEniCSx 示例的 [BSD 3-Clause 许可](licenses/Adapter-LICENSE.txt)。GPU 接口在该示例的 C API 调用方式基础上改为使用 XianzhiKrylov 内置的 Jacobi 预条件器。

XianzhiKrylov 的 SDK、动态库、头文件和设备授权由[解得科技](https://store.solved-tech.com/)单独提供，遵循其产品交付许可。本目录不分发这些文件。
