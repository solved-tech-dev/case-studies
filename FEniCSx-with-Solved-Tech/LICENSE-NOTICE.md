# 来源与许可

本目录提供 FEniCSx 的应用侧求解接口、四个有限元问题和复现工具。各例的网格由程序生成。模型来源、作者和本目录中的改动如下。

| 目录 | 上游来源与署名 | 主要改动 |
| --- | --- | --- |
| [cube](examples/cube) | [FEniCS performance-test](https://github.com/FEniCS/performance-test/tree/b41f08945cb86ade3ea41e3740c3dc429ab669cc/src) 的 `poisson_problem.cpp` 和 `Poisson.py`，Chris N. Richardson 与 Garth N. Wells，2017–2022，[MIT](licenses/FEniCS-performance-test-MIT.txt) | 以 DOLFINx Python 接口实现单位立方体混合边界问题，保留源项与通量的 P1 插值，接入统一的线性求解接口。 |
| [box](examples/box) | [DOLFINx v0.12.0 的 demo_pyamg.py](https://github.com/FEniCS/dolfinx/blob/v0.12.0/python/demo/demo_pyamg.py) 中的 `poisson_problem`，DOLFINx contributors，[LGPL-3.0-or-later](licenses/LGPL-3.0.txt) 及其引用的 [GPL v3](licenses/GPL-3.0.txt) | 保留长方体、解析高斯源和边界通量，调整网格，改用并行装配和 PETSc 矩阵。 |
| [periodic](examples/periodic) | [DOLFINx MPC 的 demo_periodic_geometrical.py](https://github.com/jorgensd/dolfinx_mpc/blob/18a40cbcee4761d5136a57d917e3dae2399ccf05/python/demos/demo_periodic_geometrical.py)，Jørgen S. Dokken，2020–2022，[MIT](licenses/dolfinx_mpc-MIT.txt) | 在规则网格上按坐标配对左右边界节点，以显式稀疏变换实现约束消元和解的还原。 |
| [nonlinear](examples/nonlinear) | Jørgen S. Dokken 的 [DOLFINx 非线性泊松教程](https://github.com/jorgensd/dolfinx-tutorial/blob/024c2f9ebd6d2801419dda2612a530e144e8479d/chapter2/nonlinpoisson_code.py)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | 沿用制造解和非线性扩散系数，加密网格，用 UFL 自动微分生成雅可比矩阵，在应用端显式执行牛顿迭代。 |

本目录新增的适配层和复现工具沿用本仓库的 [BSD 3-Clause 许可](licenses/Adapter-LICENSE.txt)。上游派生部分保留各自的许可和署名。

LinglongAMG 与 XianzhiKrylov 的 SDK、头文件、动态库和设备授权由[解得科技](https://store.solved-tech.com/)单独提供，遵循相应产品的交付许可。本目录仅包含应用侧接口调用和配置文件。
