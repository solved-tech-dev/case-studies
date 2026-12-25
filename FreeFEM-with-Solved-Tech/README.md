# FreeFEM × XianzhiKrylov

本目录提供五个百万阶有限元算例和一套 FreeFEM 插件。FreeFEM 定义弱形式并装配局部矩阵，PETSc 负责全局装配与边界约束。相同的离散系统可在 CPU 上使用 PETSc KSP，或在单张 GPU 上调用 XianzhiKrylov。两端均采用双精度预条件共轭梯度法（PCG）和 Jacobi 预条件器。

| 目录 | 内容 |
| --- | --- |
| [adapter](adapter) | FreeFEM 插件入口、PETSc 装配与 CPU 求解、单卡 GPU 接口 |
| [examples](examples) | 五例的 `main.edp` 和 `case.json`，共享的装配脚本与求解器配置 |
| [scripts](scripts) | 构建、单例与批量运行、Slurm 提交、残差与场值检查 |
| [licenses](licenses) | 适配层和上游代码的许可文本 |

## 参考结果

在同一节点的 20 个物理核和单张 NVIDIA A100 上分别运行。五个入选工况的**预处理与迭代求解合计加速比为 5.85× 至 15.05×**。每个工况每端独立预热后测量一次。表中预处理以毫秒计，迭代和合计以秒计。

| 算例 | 矩阵阶数 | CPU 预处理 (ms) | CPU 迭代 (s) | CPU 合计 (s) | GPU 预处理 (ms) | GPU 迭代 (s) | GPU 合计 (s) | 合计加速比 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [三维平行板电容器](examples/plates) | 2,302,901 | 5.7993 | 9.43234 | 9.43814 | 2.5883 | 1.02882 | 1.03140 | **9.15×** |
| [梯形含水层水头](examples/waterhead) | 1,283,601 | 2.6606 | 14.81255 | 14.81521 | 1.2052 | 1.34926 | 1.35046 | **10.97×** |
| [三向周期体源](examples/periodic) | 1,728,000 | 6.1283 | 0.10895 | 0.11508 | 4.8047 | 0.01486 | 0.01966 | **5.85×** |
| [单边接地的均匀源扩散](examples/insulated) | 1,083,681 | 2.2206 | 9.38440 | 9.38663 | 1.0950 | 0.92822 | 0.92932 | **10.10×** |
| [矩形板定通量与换热](examples/flux) | 2,423,301 | 5.0238 | 40.17994 | 40.18497 | 1.6122 | 2.66774 | 2.66935 | **15.05×** |

CPU 预处理取完整 `KSPSetUp` 耗时，迭代取 `KSPSolve` 耗时，各阶段分别取进程最大值。GPU 预处理为 `ANALYSIS` 和 `NUMERIC_PREPARE` 用时之和，迭代为 `SOLVE` 用时。两端迭代都包含应用预条件器的开销。各阶段使用原始秒数相加，再以 CPU 合计除以 GPU 合计。表中只统计这两个求解阶段，不能据此推算整次仿真的加速比。入选条件包括两端数值核验通过，且 GPU 在两个阶段分别快于 CPU。

## 适配流程

1. [head.idp](examples/common/head.idp) 加载 `ffbench`，按全局 x 方向的网格编号分配子域。各例用全局坐标建立自由度映射。[end.idp](examples/common/end.idp) 通过 `entriesFF()` 登记局部矩阵的行列索引和数值，再用 `solveFF()` 提交全局编号、右端项、总自由度数及约束标记。[插件入口](adapter/bridge.cpp) 在同一次脚本执行中使用这些数组。
2. [装配与求解](adapter/solve.cpp) 用 PETSc 的 COO 接口装配分布式矩阵，累加共享自由度的右端项，并对受约束的行列做对称消元。CPU 路径在 `KSPCG` 中注册 `PCSHELL`，显式提取对角线并取倒数。构建回调只执行一次，应用回调在迭代中逐元素缩放残差。
3. GPU 路径按全局行序重建 CSR 矩阵，0 号进程调用 [gpu_solve](adapter/gpu.cpp)。适配器按 [JSON 配置](examples/common/xianzhikrylov.json) 建立句柄、矩阵与向量描述符，分三次调用 `xianzhikrylov_execute`，由 XianzhiKrylov 内置的 Jacobi 和 PCG 完成求解。
4. 适配器将解写回原分区，用同一份约束后的 PETSc 矩阵和右端项复算真实相对残差。每个算例、每个后端都启动新的 MPI 作业进程，单次运行求解一个右端项。

只支持实数 FP64、32 位索引的对称正定系统。完整矩阵、向量及工作空间须能放入主机内存和单卡显存。两端均从零初值开始，相对容差为 $10^{-10}$，迭代上限为 30,000。每次正式求解前使用独立的 160 阶三对角系统预热。

## 五个算例

每个目录下的 `case.json` 中，`grid` 是参考网格沿 x 方向的划分数，`smoke_grid` 用于快速检查。算例在运行时生成网格。

| 入口 | 单元与参考网格 | 模型和边界条件 |
| --- | --- | --- |
| [plates](examples/plates/main.edp) | P1 四面体，150 × 150 × 100 | 均匀介质中的三维平行板电容器。两个内嵌电极表面分别取 0 V 和 2 V，外边界绝缘。 |
| [waterhead](examples/waterhead/main.edp) | P1 三角形，3,200 × 400 | 梯形含水层的稳态渗流。顶面与右侧指定水头 $h=y$，左侧与底部无通量。只求解原例在初始自由面上的水头方程。 |
| [periodic](examples/periodic/main.edp) | P2 四面体，60 × 60 × 60 | 三向周期泊松问题。三对相对面共用自由度，固定 $u(0,1/4,0)=0$ 以消除常数零空间。 |
| [insulated](examples/insulated/main.edp) | P1 三角形，1,040 × 1,040 | 单位正方形内的均匀源扩散。底边取零，其余三边无通量，解析解为 $u=y-y^2/2$。 |
| [flux](examples/flux/main.edp) | P1 三角形，2,200 × 1,100 | 矩形板稳态导热。左侧与上边给定温度，右侧给定法向导数，底边采用 Robin 换热条件，解析解为 $T=5x+y$。 |

## 环境与构建

参考环境为 Linux x86-64、双路 Intel Xeon Silver 4210、20 个 MPI 进程、140 GiB 作业内存。计算节点安装 FreeFEM 4.17、PETSc 3.26.2、MPICH 5.0.2。GPU 参考配置为 NVIDIA A100 PCIe 40 GB、CUDA 13.2 和 XianzhiKrylov 26.51。运行及核验脚本需要 Python 3.9 或更高版本和 NumPy。

以下命令均从本目录执行。先加载同一套 MPI 的 `mpicxx`、`mpiexec` 和共享版 PETSc，确保 `pkg-config --cflags --libs PETSc` 能找到正确的头文件及库。将路径替换为本机的安装目录。

```bash
export FREEFEM_ROOT=/path/to/freefem
export PETSC_DIR=/path/to/petsc
export SUITESPARSE_INCLUDE=/path/to/include/suitesparse
export LD_LIBRARY_PATH="$PETSC_DIR/lib:$FREEFEM_ROOT/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
bash scripts/build-adapter.sh cpu
```

[构建脚本](scripts/build-adapter.sh) 使用 FreeFEM 4.17 的 `lib/ff++/4.17/include` 及 `BAMG_LONG_LONG` 配置。非标准安装可指定 `FREEFEM_INCLUDE` 和 `FREEFEM_BIN`。FreeFEM 的编译选项、C++ ABI 和运行库需匹配本地安装。脚本调用串行 `FreeFem++` 可执行文件，由 `ffbench.so` 加载 PETSc 并初始化 MPI。仅运行 CPU 时无需 CUDA 或求解器 SDK。

运行 GPU 前另行安装 [XianzhiKrylov SDK](https://store.solved-tech.com/) 并完成目标设备授权。保证进程可见的第 0 张卡为目标卡。以下命令同时构建 `work/build/ffbench.so` 和 `work/build/gpu.so`。

```bash
export CUDA_HOME=/path/to/cuda
export XIANZHIKRYLOV_ROOT=/path/to/XianzhiKrylov
export LD_LIBRARY_PATH="$XIANZHIKRYLOV_ROOT/lib:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
bash scripts/build-adapter.sh gpu
```

## 运行与核验

先用小网格检查一个 CPU 算例。`NP` 至少为 2，且不能超过该算例在 x 方向的划分数。

```bash
export PROFILE=smoke NP=4
bash scripts/run-all.sh cpu plates
python3 scripts/verify-results.py cpu plates
```

省略算例名即运行全部五例。`cpu` 和 `gpu` 分别运行对应后端，`both` 依次运行并可对照两端结果。下面给出单节点 MPICH 的参考规模命令。

```bash
export PROFILE=reference NP=20
export MPIEXEC_FLAGS="-launcher fork -bind-to core"
bash scripts/run-all.sh both
python3 scripts/verify-results.py both
```

在 Slurm 上也可使用 [批处理脚本](scripts/run-case.sbatch)。从本目录提交，按本机资源配置指定分区及 GPU 类型。作业在运行后自动核验结果。

```bash
export PROFILE=reference
export MPIEXEC_FLAGS="-launcher fork -bind-to core"
sbatch --gres=gpu:a100:1 scripts/run-case.sbatch both
```

默认输出为 `work/results/<profile>/<case>/`，可通过 `OUTPUT_DIR` 改变结果根目录。重复执行同一配置会更新同名结果。每端生成含两阶段计时和残差的 `.csv`、分区输入指纹 `.input`、全局编号顺序的双精度解 `.bin` 以及运行日志 `.log`。CPU 和 GPU 的单位均为秒。跨目录复算时保持 `OUTPUT_DIR` 和 `PROFILE` 与运行时一致。

非齐次边界算例保存的是扣除边界延拓后的修正量。还原物理场时，电容器在上电极区域加回 2 V，含水层在顶边与右边加回 $y$，矩形板在左边与上边加回 $5x+y$。周期场按 $2n$ 个节点沿每个坐标轴存储，显示时可在末端复制首层节点。

[核验程序](scripts/verify-results.py) 检查收敛状态、迭代上限、网格规模、计时和真实相对残差。双端核验还检查分区输入指纹与相对解差。内部停止准则和求解后按原方程组计算的真实相对残差是两个指标。验收要求真实相对残差小于 $10^{-8}$，CPU 与 GPU 的相对解差不超过 $10^{-5}$，GPU 无求解回退。[场值检查](scripts/field_checks.py) 另核对固定边界、电容器中心电势、含水层内部水头和后三个算例的解析解误差。

| 算例 | CPU 迭代 | GPU 迭代 | 两端最大真实相对残差 | 相对解差 |
| --- | ---: | ---: | ---: | ---: |
| 三维平行板电容器 | 986 | 986 | 9.6025e-11 | 1.0607e-15 |
| 梯形含水层水头 | 5,657 | 5,657 | 9.9682e-11 | 1.6137e-13 |
| 三向周期体源 | 10 | 10 | 7.3085e-12 | 1.0991e-14 |
| 单边接地的均匀源扩散 | 4,386 | 4,299 | 4.2331e-09 | 1.2848e-10 |
| 矩形板定通量与换热 | 6,289 | 6,289 | 9.8202e-11 | 8.7097e-12 |

数值核验表与性能表来自同一组参考运行。小网格只用于功能检查。计算平台、网格规模及并行划分变化时，迭代次数和计时可能变化。

## 来源与许可

[FreeFEM](https://freefem.org/) · [FreeFEM 4.17 源码](https://github.com/FreeFem/FreeFem-sources/tree/v4.17) · [模型来源与许可](LICENSE-NOTICE.md)
