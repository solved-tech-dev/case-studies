# 上游源码与案例来源

[English](README.md) | [简体中文](README.zh-CN.md) · [首页](../README.zh-CN.md)

构建使用[github.com/iterorganization/JOREK](https://github.com/iterorganization/JOREK)的[eaf299a66774dc6af66a86c9fad6b369cc43a459](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459)版本（2026-10-27）。本仓库不附带JOREK源码：[构建与运行](../docs/BUILD-AND-RUN.zh-CN.md)克隆该版本后应用[patches/jorek-pangulu.patch](../patches/jorek-pangulu.patch)，补丁修改`Makefile`、`defaults.mk`和`solvers/mod_mumps.f90`。源码中保留版权、作者和许可声明。

| 案例 | JOREK回归测试 |
|---|---|
| `pellet` | [pellet_303_aug](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/pellet_303_aug) |
| `aug_spi` | [AUGSPI_600_vpar_TiTe_rhon](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/AUGSPI_600_vpar_TiTe_rhon) |
| `rmp` | [rmp_single_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/rmp_single_303) |
| `tear` | [tear_circ_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/tear_circ_303) |

各例保留对应回归测试的物理设置和编译期配置，加密了极向网格；`cases/<case>/input/start.h5`是同一版本JOREK在加密网格上计算的平衡态。rmp案例运行3个时间步而非5个，见[案例介绍](../docs/CASES.zh-CN.md)。

PanguLU、CUDA、MUMPS及其他依赖均为外部组件，其SDK与许可证单独安装配置。
