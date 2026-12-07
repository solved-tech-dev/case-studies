# 来源与许可

本包适配的上游版本为 Palace v0.20.0，提交为 `517fb78665f824d9603a1efd0a5f2f494685f924`。[Palace 上游源码](https://github.com/awslabs/palace/tree/517fb78665f824d9603a1efd0a5f2f494685f924)

`patches/palace-pangulu.patch` 修改 Palace 的求解器分派、局部算子组装、配置校验和构建入口。`adapter/pangulu.hpp` 提供 PanguLU 后端。适配器与构建、运行脚本保留已有的 Apache-2.0 声明。[许可全文](LICENSE) · [Palace 版权声明](licenses/Palace-NOTICE)

三个算例的网格和配置源自同一提交的上游算例。本包配置指定了有限元阶次、细化级数、频率或时间参数以及 PanguLU 后端。[二维腔体来源](https://github.com/awslabs/palace/tree/517fb78665f824d9603a1efd0a5f2f494685f924/examples/cavity2d) · [同轴线来源](https://github.com/awslabs/palace/tree/517fb78665f824d9603a1efd0a5f2f494685f924/examples/coaxial)

Palace 的第三方许可与声明随包保存在 `licenses/`。PanguLU SDK、授权文件和 CUDA 由使用者另行获取。[PanguLU 软件与授权](https://solved-tech.com/)
