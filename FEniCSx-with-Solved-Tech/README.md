# FEniCSx 接入 LinglongAMG 和 XianzhiKrylov

本目录提供四个百万阶有限元算例，演示如何将 FEniCSx 并行装配的稀疏线性系统交给单张 NVIDIA A100 求解。DOLFINx 负责网格、变分形式、装配与场更新。XianzhiKrylov 执行 FGMRES 迭代，LinglongAMG 提供多重网格预条件。CPU 基准采用 PETSc KSP 和 HYPRE BoomerAMG。

两端均使用 20 个 MPI 进程并行装配。与同一节点的 20 个 CPU 物理核相比，四例的**预处理与迭代合计加速比为 3.09× 至 3.51×**。计入 GPU 适配层的数据汇集、传输、分发等开销后，加速比为 **1.35× 至 1.62×**。

| 位置 | 内容 |
| --- | --- |
| [adapter](adapter) | PETSc 分布式求解、MPI 数据汇集与分发、GPU 插件及外部预条件器回调 |
| [examples](examples) | 四例的网格、弱形式、边界条件和独立参数文件 |
| [examples/common](examples/common) | HYPRE BoomerAMG、LinglongAMG 和 XianzhiKrylov 配置 |
| [scripts](scripts) | 编译插件、运行单例或全部算例、提交 Slurm 作业及核验结果 |

## 性能结果

时间单位为秒。每例累计求解该问题所需的全部线性系统。表中给出各端合计时间的中位值，各分项与合计取自同一次测量。加速比使用未舍入的 CPU 时间除以 GPU 时间。

| 算例 | 矩阵阶数 | CPU 预处理 | CPU 迭代 | CPU 合计 | GPU 预处理 | GPU 迭代 | GPU 合计 | 加速比 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [单位立方体混合边界](examples/cube) | 1,030,301 | 0.58275 | 0.53560 | 1.11835 | 0.32308 | 0.03916 | 0.36224 | **3.09×** |
| [长方体高斯源](examples/box) | 1,088,529 | 0.61940 | 0.78787 | 1.40727 | 0.34136 | 0.05927 | 0.40063 | **3.51×** |
| [周期边界向量扩散](examples/periodic) | 1,639,680 | 0.42634 | 0.89994 | 1.32628 | 0.31912 | 0.06769 | 0.38681 | **3.43×** |
| [非线性扩散](examples/nonlinear) | 1,050,625 | 1.12045 | 1.74407 | 2.86452 | 0.64797 | 0.19458 | 0.84256 | **3.40×** |

上表的合计时间为 **Full (Preprocessing+Iteration)**。CPU 端对每个线性系统取 PETSc `setUp` 与 `solve` 合计耗时最长的进程及其分项。GPU 端将结构分析和数值准备计入预处理，在每个阶段结束时同步设备。迭代时间包括预条件器的应用。

### 计入通信与传输

下表以同一 CPU 合计时间除以 GPU 适配层总耗时。插件调用已经包含上表的 GPU 合计时间，还包括加载、对象创建与释放、主机与显存间的数据传输。分发与同步时间由总耗时减去汇集和插件调用得到。

| 算例 | 提取与汇集 | 插件调用 | 分发与同步 | GPU 适配层合计 | 加速比 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 单位立方体混合边界 | 0.12985 | 0.69303 | 0.00339 | 0.82627 | **1.35×** |
| 长方体高斯源 | 0.10762 | 0.75657 | 0.00327 | 0.86746 | **1.62×** |
| 周期边界向量扩散 | 0.14853 | 0.69757 | 0.00419 | 0.85029 | **1.56×** |
| 非线性扩散 | 0.26925 | 1.62024 | 0.01743 | 1.90693 | **1.50×** |

以长方体高斯源为例，GPU 预处理与迭代合计 0.40063 秒，适配层总耗时 0.86746 秒。相对于 CPU 的 1.40727 秒，两种计时对应的加速比分别为 3.51× 和 1.62×。两张表均不含网格生成、有限元装配、残差核验及结果写盘，数据仅适用于所列硬件和求解配置。

## 如何接入

1. [运行入口](scripts/run-case.py)读取算例的 `case.json` 并调用 `main.py` 定义变分问题。各进程在 DOLFINx 中装配 PETSc AIJ 矩阵、处理边界条件并构造右端向量。
2. [Python 适配层](adapter/bridge.py)提供两条求解路径。CPU 端保持矩阵的分布式存储，通过 PETSc 调用 FGMRES 和 BoomerAMG。GPU 端各进程提取本地 CSR，使用 `MPI_Gatherv` 汇集每行的存储项数、全局列号、矩阵值和右端项。0 号进程按全局行序累加行长度，重建 CSR 行指针。
3. 0 号进程调用 [gpu_solve](adapter/gpu.cpp)，将完整系统传入 A100。两个求解库共享设备上的 CSR 数组。[预条件器回调](adapter/pc.hh)在数值准备阶段调用 `linglongamg_setup` 构建层次，在每步 FGMRES 迭代中调用 `linglongamg_apply_cycle` 执行一个 V 循环。
4. 0 号进程广播求解状态，通过 `MPI_Scatterv` 按原行分区返回解向量。各进程在原分布式系统上复算真实残差，再将解用于场更新。非线性问题每步重新装配雅可比矩阵并重建预条件器。

适配层要求已装配的实数 FP64 方阵、32 位索引，以及与矩阵行分区一致的右端向量和解向量。0 号进程的主机内存和单张 GPU 的显存须能容纳完整系统及求解所需的工作空间。

## 环境与构建

| 项目 | 参考配置 |
| --- | --- |
| 主机 | Linux x86-64，双路 Intel Xeon Silver 4210，20 个物理核，作业内存 52 GiB |
| GPU | NVIDIA A100 PCIe 40 GB，CUDA Toolkit 13.2，支持 C++20 的 GNU C++ 编译器 |
| FEniCSx | Python 3.12，DOLFINx、Basix、FFCx 均为 0.12.0，UFL 2026.3.0 |
| 并行与数值库 | MPICH 5.0.2，mpi4py 4.1.2，NumPy 2.5.5，PETSc 和 petsc4py 3.26.2，HYPRE 3.2.0 |
| GPU 求解库 | LinglongAMG 26.49，XianzhiKrylov 26.51 |

从本目录执行下列命令。先加载已安装的 [DOLFINx 0.12.0](https://github.com/FEniCS/dolfinx/tree/v0.12.0) 环境，确保 PETSc 启用了 HYPRE，且 DOLFINx、petsc4py、mpi4py 和启动器使用同一套 MPI。仅运行 CPU 算例时可跳过 GPU 插件构建。

```bash
python3 -c 'import dolfinx, mpi4py, numpy, ufl; from petsc4py import PETSc; print(dolfinx.__version__, PETSc.Sys.getVersion(), PETSc.Sys.hasExternalPackage("hypre"))'
```

GPU 路径需要两款 SDK 及目标设备的有效授权，可通过[解得科技商城](https://store.solved-tech.com/)获取。按 SDK 说明完成授权，并将以下路径改为本机安装目录。插件检查 CUDA 设备 0 的型号，请将分配的 A100 作为进程可见的首张卡。

```bash
export CUDA_HOME=/path/to/cuda
export LINGLONGAMG_ROOT=/path/to/LinglongAMG
export XIANZHIKRYLOV_ROOT=/path/to/XianzhiKrylov
export CXX=g++
export LD_LIBRARY_PATH="$XIANZHIKRYLOV_ROOT/lib:$LINGLONGAMG_ROOT/lib:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
bash scripts/build-adapter.sh
```

[构建脚本](scripts/build-adapter.sh)生成 `work/build/gpu.so`。运行时保留上述环境变量，确保各进程都能访问本目录。

## 四个算例

所有算例采用一次拉格朗日单元。三维网格用四面体，二维网格用三角形。网格列给出各坐标方向的区间数。

| 算例 | 网格 | 相对容差 | 线性迭代上限 | 模型与边界条件 |
| --- | --- | ---: | ---: | --- |
| [cube](examples/cube/main.py) | 100 × 100 × 100 | 1e-8 | 10,000 | 单位立方体内的泊松方程，沿 x 方向的两个端面固定为零。高斯体源及其余表面的正弦通量先插值到 P1 空间。 |
| [box](examples/box/main.py) | 168 × 112 × 56 | 1e-10 | 100 | 在 3 × 2 × 1 的长方体上对高斯体源和正弦通量直接积分，保持两端场值为零。 |
| [periodic](examples/periodic/main.py) | 640 × 1,280 | 1e-6 | 10,000 | 单位正方形上的双分量向量扩散，上下齐次边界，左右周期。[约束消元](examples/periodic/periodic.py)构造缩减系统，求解后还原完整向量场。 |
| [nonlinear](examples/nonlinear/main.py) | 1,024 × 1,024 | 1e-8 | 10,000 | 扩散系数为 1 + u²，制造解为 1 + x + 2y。采用 UFL 自动微分和无阻尼牛顿迭代，非线性残差的绝对及相对容差均为 1e-6。 |

两端均以零向量为线性初值，使用重启长度为 30 的 FGMRES。每个算例的 `case.json` 指定网格、线性相对容差及迭代上限。GPU 外层迭代使用 [XianzhiKrylov 配置](examples/common/xianzhikrylov.json)，[LinglongAMG 配置](examples/common/linglongamg.json)控制预条件器，CPU 端使用 [BoomerAMG 配置](examples/common/boomeramg.json)。

两侧采用 PMIS 粗化和 Extended+i 插值，每行最多保留 4 个插值项，强连接阈值为 0.25。最大层数为 50，停止粗化的行数阈值为 256。前、后及最粗层均执行 2 次 L1 Jacobi 光滑。运行入口自动设置 `LINGLONG_INTERP_TYPE=1`。两种实现生成的具体层次可能不同。

## 运行与复现

### 单个算例

以下命令在同一节点依次运行两条路径。以 MPICH 为例，每个物理核绑定一个 MPI 进程。脚本将每进程的 OpenMP、OpenBLAS 与 MKL 线程数设为 1。CPU 端使用分布式求解，GPU 端由 0 号进程调用单卡。

```bash
mpiexec -bind-to core -n 20 python3 scripts/run-case.py cube cpu --output work/single
mpiexec -bind-to core -n 20 python3 scripts/run-case.py cube gpu --output work/single
python3 scripts/verify-results.py --case cube --output work/single
```

将 `cube` 换成 `box`、`periodic` 或 `nonlinear` 即可运行相应算例。

### 全部算例

[批量脚本](scripts/run-all.sh)按表格顺序为各例分别启动 MPI 进程。可以通过 `PYTHON`、`MPIEXEC` 和 `MPIEXEC_FLAGS` 指定解释器、MPI 启动器和启动参数。

```bash
export NP=20
export MPIEXEC_FLAGS="-bind-to core"
bash scripts/run-all.sh cpu
bash scripts/run-all.sh gpu
python3 scripts/verify-results.py
```

结果默认写入 `work/results/<算例>/<cpu 或 gpu>/`。每个目录包含逐项记录耗时、迭代次数和真实残差的 `run.json`，以及按节点坐标与分量排序的双精度终场 `field.npy`。脚本遇到已有结果会停止，另选输出位置时可为批量脚本设置 `OUTPUT_DIR`，并向核验脚本传入同一路径的 `--output` 参数。

### Slurm

在共享文件系统中的本目录提交作业。示例使用 MPICH 的单节点启动方式，分区和 GPU 资源名称按集群配置调整。下面的命令通过 `--wait` 依次运行两端作业，并将结果写入独立目录。

```bash
export OUTPUT_DIR="$PWD/work/slurm"
export MPIEXEC_FLAGS="-launcher fork -bind-to core"
sbatch --wait scripts/run-case.sbatch cpu &&
    sbatch --wait --gres=gpu:a100:1 scripts/run-case.sbatch gpu &&
    python3 scripts/verify-results.py --output "$OUTPUT_DIR"
```

仅提交单例时，在 `cpu` 或 `gpu` 后追加算例名，并在核验时使用 `--case`。复现表中对比时，请为两端选择同一主机。

## 数值验证

[核验脚本](scripts/verify-results.py)读取两端的结果，检查求解状态、迭代上限、矩阵规模、首个系统的数值特征和终场差异。任一检查失败都会以非零状态退出。

- 每次线性求解后，用原装配矩阵和右端项重算真实相对残差 $\lVert b-Ax\rVert_2 / \lVert b\rVert_2$，要求不超过该例的相对容差。零右端时检查绝对残差。GPU 端还要求预条件回调次数等于迭代次数，且未发生回退。
- 首个线性系统核对矩阵阶数、存储项数、矩阵与右端项的范数，以及同一向量 $q$ 对应的 $\lVert Aq\rVert_2$、$q^T A q$ 和 $q^T b$。对各标量以 $\max(1, |s_{\mathrm{CPU}}|)$ 归一化，差异上限为 $10^{-8}$。
- 周期问题在还原完整场后核对左右边界节点。四例均按物理坐标与分量对齐终场，要求 $\lVert u_{\mathrm{GPU}}-u_{\mathrm{CPU}}\rVert_2 / \lVert u_{\mathrm{CPU}}\rVert_2 \le 10^{-4}$。

| 算例 | 每端线性系统数 | CPU 累计迭代 | GPU 累计迭代 | 终场相对差异 |
| --- | ---: | ---: | ---: | ---: |
| 单位立方体混合边界 | 1 | 16 | 14 | 2.730e-9 |
| 长方体高斯源 | 1 | 21 | 20 | 3.769e-11 |
| 周期边界向量扩散 | 1 | 17 | 18 | 6.284e-8 |
| 非线性扩散 | 6 | 87 | 92 | 2.878e-10 |

表中终场与性能表对应。前三例各求解一个线性系统，非线性扩散累计六步牛顿迭代的线性求解时间。

## 来源与许可

[FEniCS 项目](https://github.com/FEniCS) · [DOLFINx 源码](https://github.com/FEniCS/dolfinx/tree/v0.12.0) · [DOLFINx 示例](https://docs.fenicsproject.org/dolfinx/v0.12.0/python/demos.html)

四例的上游代码、作者、改动说明和适用许可见[来源与许可](LICENSE-NOTICE.md)。本包不分发商业 SDK、设备授权或编译产物。
