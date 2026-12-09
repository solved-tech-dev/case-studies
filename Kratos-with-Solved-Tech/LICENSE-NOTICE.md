# 来源与许可

- Kratos 基线为 `upstream.lock.json` 中锁定的官方 v10.4.4 版本。原始 MDPA 网格、材料、参数和 `examples/common/source_term_test.py` 来自 Kratos 官方 ConvectionDiffusionApplication 测试；派生参数保留其来源与上游校验值。Kratos BSD-4-Clause 许可正文保存在 `licenses/Kratos-LICENSE.txt`。
- This product includes Kratos Multi-Physics technology.
- `adapter/solver_bench.cpp` 从实际运行的应用侧适配源码整理，保留原生 AMGCL CPU 路径、LinglongAMG GPU 调用、同步计时及原系统残差验算。新增适配、网格细化及配套脚本采用 `licenses/Adapter-LICENSE.txt`；上游派生部分仍遵循原许可。
- `scripts/uniform_refine.py` 是配套 MDPA 网格细化工具，按原网格的几何与拓扑传递实体组和节点字段。其使用不改变 Kratos 原始输入及驱动的许可。
- LinglongAMG SDK、头文件、动态库与设备授权单独获取，遵循其交付许可。此仓库仅提供接口调用、配置和开放的算例材料。
- `source-manifest.json` 记录发布文件身份；`upstream.lock.json` 记录上游来源及原始文件校验值。大型生成网格、构建产物和运行输出由使用者在本地生成。
