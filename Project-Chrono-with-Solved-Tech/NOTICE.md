# 来源及授权

Project Chrono 由其原作者和贡献者开发，许可条款见 [LICENSE](LICENSE)。案例源自 [10.0.0 的有限元示例](https://github.com/projectchrono/chrono/tree/10.0.0/src/demos/fea)。各文件中保留了上游署名。

| 上游文件 | 本项目中的改动 |
| --- | --- |
| `demo_FEA_shellsANCF_3423_3443.cpp` | 加密两块板，统一使用无图形界面的时间推进和求解接口 |
| `demo_FEA_abaqus_wheel.cpp` | 细化轮胎网格，预生成受压面索引，固定随机种子 |
| `demo_FEA_beams_constr.cpp` | 保留电机、曲柄和连杆，将水平梁改为三维实体有限元模型 |

轮胎输入来自上游 `data/models/tractor_wheel/tractor_wheel_fine.INP`。归档中的第三方代码保留其原有版权和许可条款。

PanguLU 与 NVIDIA CUDA 由各自权利方提供，使用时须遵循各自许可。此目录仅提供调用接口、案例与构建脚本，以及可选的 Chrono 源码归档。
