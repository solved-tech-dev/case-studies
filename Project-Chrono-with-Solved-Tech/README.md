# Project Chrono with PanguLU

本项目基于 [Project Chrono 10.0.0](https://github.com/projectchrono/chrono/tree/10.0.0) 的有限元示例。Chrono 负责接触检测、约束处理、矩阵装配和时间积分。PanguLU 作为 `ChDirectSolverLS` 的派生类，在同一进程内求解每一步的稀疏线性方程组。

## 三个案例

| 命令参数 | 模型与入口 | 方程阶数 | 首步 CSR 存储项数 |
| --- | --- | ---: | ---: |
| `shell` | [两块 ANCF 悬臂薄壳](cases/shell/model.cpp)，3423 和 3443 两种壳单元，每块 370 × 148 个单元 | 992,340 | 88,750,800 |
| `wheel` | [柔性轮胎滚动接触](cases/wheel/model.cpp)，2,127,168 个四面体单元，10 kPa 内压，150 个刚性块 | 1,228,584 | 51,271,698 |
| `crank` | [电机驱动曲柄与柔性梁](cases/crank/model.cpp)，水平梁改用 824 × 80 × 4 个六面体单元 | 1,001,234 | 69,647,732 |

表中数值用于核对参考模型规模。CSR 存储项包含显式零值。每个案例推进 3 个时间步，每步 1 ms。薄壳和轮胎使用线性化隐式欧拉法，曲柄机构使用 HHT 积分。

**轮胎案例用于线性求解测试。** 在上述离散设置下，第 3 ms 有胎体节点相对初始位置移动约 4 m，超出合理范围。输出的 `PASS` 只表示程序完成了规定的数值检查。使用此模型做工程分析前，应单独检查接触初始条件、时间步长、积分稳定性和网格收敛性。首步总位移包含整体运动，不能直接当作橡胶的局部变形。

## 运行环境

- Linux x86-64，支持 C++17 和 OpenMP 的 C++ 编译器，CMake 3.18 或更高版本，Eigen 3.3 或更高版本，Python 3 和 NumPy。轻量包首次准备源码还需要 Git 和网络。
- 参考 GPU 为一张 NVIDIA A100 PCIe 40 GB。准备匹配的 NVIDIA 驱动、CUDA 开发环境和 PanguLU 26.51。请从[解得科技](https://solved-tech.com/)单独获取 SDK，并按随包说明在运行环境中完成授权。SDK、密钥和授权文件不在此仓库内。
- 构建和运行均从本目录开始。在已分配的 GPU 节点上运行，程序使用 CUDA 可见设备 0。请先确认可见设备和主机线程配额。

## 构建

将示例路径替换成本机的实际路径。若已使用 SDK 环境脚本设置这些变量，可沿用已有设置。

```bash
export PANGULU_ROOT=/opt/pangulu
export CUDA_HOME=/usr/local/cuda
export EIGEN3_INCLUDE_DIR=/usr/include/eigen3
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$PANGULU_ROOT/lib64:$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
export JOBS=4
bash scripts/build.sh
```

如 CUDA 的头文件与动态库分开安装，可分别指定 `CUDA_INCLUDE` 和 `CUDA_LIB`。如果已构建过相同版本的 Chrono，可在构建前设置 `Chrono_DIR`，指向包含 `ChronoConfig.cmake` 的目录。Chrono 10.0.0 会同时检查 `Chrono_core` 和 `ChronoModels_robot`，请确保这两个默认库均已构建。

[准备脚本](scripts/prepare.sh) 优先校验并解压 [vendor](vendor/README.md) 下的归档。轻量包则检出固定版本的 Chrono。随后，[网格脚本](cases/wheel/refine.py) 将上游轮胎网格连续细化两次，生成 `build/mesh/wheel2.INP` 和 `build/mesh/wheel2.faces`。可先单独执行 `bash scripts/prepare.sh`，此步无需 GPU。构建脚本默认将 Chrono 核心库及配套模型库和案例程序分别生成在 `build/core` 与 `build/app`。

## 运行与核对

```bash
export OMP_NUM_THREADS=40
bash scripts/run-all.sh runs/demo
```

脚本会创建新的输出目录。重复运行时请更换目录名。单独运行某个案例时，可将以下命令中的 `shell` 换成 `wheel` 或 `crank`，并使用新的输出文件名。

```bash
OMP_NUM_THREADS=40 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 build/app/chrono_pangulu shell shell.bin
```

- `TIMING` 按次打印累计秒数。最后一行的 `total` 是分析、数值分解及重分解、全部回代的时间之和，不含模型准备、装配、格式转换、显式数据传输或写出时间。不要再次相加各行的累计值。
- `STEP` 记录时刻、方程阶数、存储项数、求解次数、相对残差及接触数。核对三步是否到达 0.003 s，线性残差是否小于 1e-8，轮胎是否发生接触，HHT 是否提前终止。失败时程序返回非零状态。
- 每个 `.bin` 依次保存三步状态。每步先写 `q` 个位置级变量，再写 `v` 个速度级变量，均为本机字节序的双精度浮点数。长度见对应的 `STEP` 行。文件中没有额外的头部。

## 接入方法

[入口](cases/main.cpp) 选择模型。[时间推进代码](adapter/simulation.h) 用 `SetSolver()` 注册求解器并锁定稀疏结构。[适配实现](adapter/pangulu_solver.cpp) 将 Chrono 的 CSR 索引映射为 CSC，创建 GPU 上的矩阵和向量，再通过 `pangulu_execute()` 完成分析、分解与求解。初次分解后，结构相同而系数改变时使用重分解，仅右端项变化时沿用原有因子。若检测到稀疏结构变化，适配器会报错，扩展到变结构模型时需重新创建求解器并执行分析。

薄壳采用 ND-L0，轮胎与曲柄采用 ND-L1，复用级别均为 L2。Chrono 的系统线程设置与 PanguLU 的主机线程设置相互独立。来源和授权说明见 [NOTICE.md](NOTICE.md)。
