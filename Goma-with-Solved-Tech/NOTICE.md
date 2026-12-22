# 来源与授权范围

Goma 由 Sandia National Laboratories 等开发。上游 Goma 使用 GNU GPL v2，见本目录的 `LICENSE` 与各版本源码中的版权、许可和第三方声明。本项目修改了 `src/sl_umf.c` 以导出第一个线性系统，并为 7.9.0 中未启用 PETSc 的构建补充条件编译。补丁与原程序采用相同的许可。

独立的 GPU 求解程序 `adapter/pangulu_solver.cc` 沿用本系列 OpenCourant 示例的 PanguLU 资源管理与阶段计时逻辑，按 AGPL-3.0-or-later 提供，见 `licenses/AGPL-3.0.md`。两端以文件交换数据，Goma 可单独构建。其余本项目新增的准备和运行脚本按 GPL-2.0 提供。

三个模型来自 [Goma 官方 GUTS 回归测试库](https://github.com/goma/guts)。原始模型文件的权利归相应权利人所有，以上代码许可不涵盖这些文件。指定提交没有单列仓库级许可。公开分发请使用轻量包的模型描述、校验和与下载脚本。完整包中的原始输入仅作本地复现使用。

PanguLU SDK、运行库及授权均由[解得科技](https://solved-tech.com/)单独提供，不包含在本项目中。
