# Elmer 接入 XianzhiKrylov

Elmer 在 CPU 上完成有限元装配、边界条件处理、缩放和物理场更新，XianzhiKrylov 26.48 在单张 GPU 上求解线性方程组。本包取自 2026 年 12 月 2 日核对的服务器最新算例源码，包含静电场、ISMIP-HOM A010 冰流和双球静电场的运行配置。

适配范围为 Linux x86-64、单 MPI 进程、单 GPU、实数 FP64、32 位标量 CSR。按 Elmer 求解器对象保存句柄和设备数组：结构变化时重新分析，系数变化时重新准备，只有右端项和初值变化时复用已有准备结果。

| 位置 | 内容 |
| --- | --- |
| `overlay/fem/src/` | Fortran/C++ 适配层及当前源码配套的求解观测组件 |
| `patches/` | Elmer 求解入口、构建、计时和输出控制补丁 |
| `examples/` | 三个物理算例的原生 CPU／XianzhiKrylov SIF、SDK JSON、小型几何输入及网格校验值 |
| `scripts/` | 准备干净源码、构建、准备网格及隔离运行入口 |
| `upstream.lock.json` | 上游提交和补丁所需原文件的 SHA-256 |
| `source-manifest.json` | 准备后源码的 SHA-256 及已核对的 SDK 身份 |

## 环境与源码

准备 Git、Bash、Python 3.9+、CMake 3.18+、支持 C++17 的 GNU C/C++/Fortran 编译器、MPI、BLAS/LAPACK 和 OpenSSL 开发库。服务器使用 GCC 工具链、Open MPI 5.0.10、OpenBLAS 0.3.33、CMake 3.31.11 和 CUDA Toolkit 13.2.1。

通过 SDK 交付渠道获取 XianzhiKrylov **26.48 / CUDA 13.1 / ABI 3**，安装匹配的 NVIDIA 驱动，并按 SDK 说明配置当前设备的有效授权。SDK 根目录需包含 `include/XianzhiKrylovAPI.h` 和 `lib/libXianzhiKrylov.so`。SDK、动态库和授权文件另行提供。[解得科技商城](https://store.solved-tech.com/)

下面的命令均从本包根目录执行。源码基线为 [ElmerCSC/elmerfem 的 7a29c625](https://github.com/ElmerCSC/elmerfem/commit/7a29c6258b6174c48c38778b7f8f14a7e53cbb8a)。准备脚本从 Git 导出该提交，忽略外部工作树的未提交修改；在新目录应用补丁与覆盖层，再核对全部发布源码的哈希。

```bash
git clone https://github.com/ElmerCSC/elmerfem.git /path/to/elmerfem
python3 scripts/prepare-source.py /path/to/elmerfem

export XIANZHIKRYLOV_ROOT=/path/to/XianzhiKrylov-26.48
export CUDA_HOME=/path/to/cuda
export OPENBLAS_ROOT=/path/to/openblas
export CC=/path/to/mpicc
export CXX=/path/to/mpicxx
export FC=/path/to/mpifort
export BUILD_JOBS=8
bash scripts/build.sh
```

默认源码、构建和安装目录分别为 `work/source/`、`work/build/`、`work/install/`；可通过 `ELMER_SOURCE_DIR`、`ELMER_BUILD_DIR`、`ELMER_HOME` 修改。`CMAKE` 可指定 CMake 程序，`OPENSSL_ROOT_DIR` 可指定 OpenSSL。额外 CMake 参数可追加到 `build.sh` 后。换工具链或 SDK 时使用新的构建目录。

源码还保留共用接口中的 LinglongAMG 支持；本包示例选择 XianzhiKrylov。默认不要求 LinglongAMG SDK；设置 `LINGLONGAMG_ROOT` 时才额外构建该后端。

## 算例与网格

| 算例 | 规模 | 原生 CPU 配置 | XianzhiKrylov 配置 |
| --- | --- | --- | --- |
| `electrostatic` | 414,717 个电势未知量 | BiCGStab + ILU0，`1e-7`，上限 200；另附原 ILU1 版本 | BiCGStab + ILU0 / L0，`1e-8`，上限 200 |
| `ice_refine2` | 1,681 个二维输入节点，经 32 层挤出后为 215,168 个速度／压力标量未知量 | BiCGStab + ILU0，`1e-8`，上限 500 | BiCGStab + ILU0 / L0，`1e-9`，上限 500 |
| `two_balls` | 2,856,769 个电势未知量，两个电容激励 | BiCGStab + ILU0，`1e-10`，上限 500 | BiCGStab + ILU0 / L0，`1e-11`，上限 500 |

这里的 SDK `level: 0` 指 ILU 因子的精确三角求解方式，与 Elmer `ILU0/ILU1` 的填充层级属于不同参数。GPU JSON 的停止参数与对应 SIF 一起提供。

网格的四个输入文件 `mesh.header`、`mesh.nodes`、`mesh.elements`、`mesh.boundary` 使用 `examples/mesh-manifest.json` 中的 SHA-256 识别。大型网格单独获取或生成。

**静电场：** 向算例提供方获取服务器已冻结的 414,717 节点网格，使用清单核对。`examples/electrostatic/elmesh-original.grd` 是官方教程的原始几何输入；它自身不能保证复现服务器加密网格的节点编号和字节内容。[官方命令行教程输入](https://www.nic.funet.fi/pub/sci/physics/elmer/doc/tutorials-CL-files.tar.gz)

**A010 冰流：** 本包的 `rectangle.grd` 将官方 A010 的两个方向各设为 40 个单元。先生成二维基网格，挤出和坐标映射由算例 SIF 在运行时执行。

```bash
# 已构建本包；如果使用外部安装，先 export ELMER_HOME=/path/to/install
python3 scripts/prepare-mesh.py ice_refine2 --output work/meshes/ice_refine2
```

**双球静电场：** 原始网格来自官方 GUI 教程 `CapacitanceOfTwoBalls`。脚本校验教程归档及原始网格，然后通过 `Mesh Levels = 3` 做两次均匀加密，保留体标识、边界标识以及两个电容激励。该准备步骤只生成网格。加密网格约 1 GB，需在有足够内存和磁盘的计算资源中生成。

```bash
python3 scripts/prepare-mesh.py two_balls_original --output work/meshes/two_balls_original
python3 scripts/prepare-mesh.py two_balls_refine2 \
  --original work/meshes/two_balls_original --output work/meshes/two_balls
```

下载已完成时，第一条命令可加 `--archive /path/to/tutorials-GUI-files.tar.gz`。若已有与清单匹配的完整加密网格，可直接用于运行。[官方 GUI 教程归档](https://www.nic.funet.fi/pub/sci/physics/elmer/doc/tutorials-GUI-files.tar.gz)

准备脚本核对加密后的节点／单元数、体与边界标签，以及各边界的几何范围，并在 `generated-mesh.json` 记录实际哈希与 `matches_recorded_mesh`。默认运行模式严格核对服务器归档哈希；如果其他构建生成的文件不一致，需核对生成清单并显式使用 `--mesh-policy custom`。网格准备检查不代替物理场精度验证。

## 运行

在分配到的 CPU/GPU 资源中运行，每次一个 MPI 进程。把安装、SDK、CUDA 和编译器运行库加入本机相应环境。下面以静电场为例：

```bash
export ELMER_HOME="$PWD/work/install"
export OMP_NUM_THREADS=20
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

python3 scripts/run-case.py electrostatic ElmerNative \
  --mesh /path/to/electrostatic/elmesh --run-dir runs/electrostatic-cpu
python3 scripts/run-case.py electrostatic XianzhiKrylov \
  --mesh /path/to/electrostatic/elmesh --run-dir runs/electrostatic-gpu

python3 scripts/run-case.py ice_refine2 XianzhiKrylov \
  --mesh work/meshes/ice_refine2 --run-dir runs/ice-gpu
python3 scripts/run-case.py two_balls XianzhiKrylov \
  --mesh work/meshes/two_balls --run-dir runs/two-balls-gpu
```

后两例也可选 `ElmerNative`。静电场原 ILU1 基线使用 `ElmerNative-ILU1`。`--prepare-only` 只生成运行目录；`--mesh-policy custom` 显式允许自定义网格，并记录该选择，自定义网格不属于清单所标识的服务器输入。

Slurm 集群可使用随包入口，分区、GPU 类型和资源限制以本地配置为准：

```bash
export ELMER_BUNDLE="$PWD"
sbatch --partition=a100 --qos=normal --gres=gpu:1 --mem=0 \
  scripts/run-case.sbatch electrostatic XianzhiKrylov \
  --mesh /path/to/electrostatic/elmesh --run-dir "$PWD/runs/electrostatic-gpu-slurm"
```

运行目录必须尚不存在。脚本新建真实的 `mesh/` 目录，只链接四个输入文件，日志与输出留在新目录。原有测试记录和输入目录不会被覆盖。双球保留电场、电能、电容矩阵的内存计算及两个激励；示例关闭场文件和电容矩阵文件输出。冰流仅执行映射和主流动工作流，关闭官方应力后处理。

## 收敛与独立残差

脚本检查进程退出、Elmer 完成标记、实际后端及每次线性求解的收敛状态。静电场预期一次线性调用，双球预期两次；冰流调用次数由非线性迭代决定。`application.log`、`application.err`、`run.json` 和 `linear-timings.jsonl` 保存在运行目录。

当前服务器算例源码保留了观测组件。发布入口设置所需的 `ELMER_CAMPAIGN_DIR`，默认关闭完整系统捕获和额外原始残差重算。SDK JSON 启用自身的真实残差检查。加 `--validate` 可另用 CPU 长双精度累加重算原始未缩放系统残差，并保存解向量；这会增加主机内存、运行时间和解文件占用。

```bash
python3 scripts/run-case.py electrostatic XianzhiKrylov \
  --mesh /path/to/electrostatic/elmesh --run-dir runs/electrostatic-gpu-check --validate
```

独立残差写入 `raw_relative_residual_l2`。可用 `--max-raw-residual 数值` 添加明确阈值；单纯 `--validate` 检查残差存在且有限，不把有限残差等同于满足 SIF 容差。完整场精度比较还需使用对应高精度离散参考解。

最新 GPU 路径保留了与原生普通 BiCGStab 一致的全零缩放初值处理：初值全部为零时设为 `1e-8`；非零初值保持不变。双球后续激励可以继承前次解。该行为属于本包锁定源码的一部分。

## 来源

源码基线、补丁及新增文件分别由两个 manifest 记录。适配与观测源码按服务器快照逐文件保留；发布脚本移除了原测试程序的固定安装路径、调度节点和外层进度服务依赖。历史各轮曾使用不同冻结程序，本包不以历史计时代表本次整理后程序的性能。许可正文见 `licenses/` 和 [来源说明](LICENSE-NOTICE.md)。
