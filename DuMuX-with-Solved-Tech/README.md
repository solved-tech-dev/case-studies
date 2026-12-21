# DuMuX 接入 XianzhiKrylov 和 LinglongAMG

在 DuMuX 3.10.0 的五个固定网格算例中，用一张 A100 运行 FGMRES(30) 与玲珑 AMG，并与同机 20 个物理核上的 DUNE-ISTL FGMRES(30) 与 HYPRE BoomerAMG（PMIS）对比。两端均采用跨步复用策略。五例的**线性求解阶段**加速比为 **2.31× 至 3.19×**，每例每端完整运行一次。

[五例汇总](reference-results/summary.csv) · [10 次运行](reference-results/runs.csv) · [202 条求解记录](reference-results/systems.csv) · [作业对应表](reference-results/jobs.tsv)

| 目录 | 内容 |
| --- | --- |
| [adapter](adapter) | DuMuX 求解入口、CPU 与 GPU 适配层、复用判断和计时 |
| [examples](examples) | 五个模型的源码、输入参数、玲珑 AMG 配置和外部数据校验值 |
| [reference-results](reference-results) | 实测结果、硬件配置、逐系统数据和作业编号 |

## 性能结果

时间单位为秒。每一行都累计了该算例从开始到结束的全部线性求解。合计用时等于准备时间加迭代求解时间。加速比用未舍入的 CPU 时间除以 GPU 时间。

| 算例 | 未知量 | CPU 准备 | GPU 准备 | CPU 求解 | GPU 求解 | CPU 合计 | GPU 合计 | 加速比 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [点源渗流](examples/point) | 1,000,000 | 0.27622 | 0.18547 | 0.35469 | 0.06621 | 0.63091 | 0.25168 | **2.51×** |
| [固体导热](examples/heat) | 1,000,000 | 1.31410 | 0.59117 | 2.28805 | 0.53882 | 3.60215 | 1.12999 | **3.19×** |
| [Berea 砂岩传热](examples/berea) | 1,000,000 | 0.38534 | 0.17820 | 0.19079 | 0.02417 | 0.57614 | 0.20237 | **2.85×** |
| [各向异性裂隙渗流](examples/fracture) | 1,005,000 | 0.30789 | 0.20932 | 0.42414 | 0.06231 | 0.73203 | 0.27163 | **2.69×** |
| [脑组织示踪剂扩散](examples/brain) | 208,817 | 1.50487 | 0.56689 | 2.84222 | 1.31552 | 4.34709 | 1.88241 | **2.31×** |

准备时间包括首次构建 AMG 层次及后续数值更新。CPU 计入 HYPRE 矩阵转换，各阶段取最慢 MPI 进程的时间。GPU 计入结构分析。求解时间包括每步迭代内的预条件器应用。模型装配、外部分发与回收、主机与设备之间的输入输出传输、结果写盘均排除在这组计时之外。每端只测一次，无法估计多次运行的波动。

## 如何接入

1. DuMuX 组装矩阵和右端项。[求解器入口](adapter/dumux/linear/istlsolvers.hh)保存原始右端，[测量接口](adapter/measure.hh)把块矩阵展开成 FP64 标量 CSR，并通过 `DMX_PLUGIN` 选择动态库。两个插件共用 `gpu_solve` 入口名。
2. CPU 端由 [MPI 适配层](adapter/parallel.cc)在 20 个进程间分发矩阵。0 号进程还运行 DuMuX 主程序，其余 19 个进程执行 [worker](adapter/worker.cc)。[PMIS 预条件器](adapter/pmis.hh)给 DUNE-ISTL 的每次 FGMRES 迭代提供一个 V 循环。
3. GPU 端由 [XianzhiKrylov 适配层](adapter/gpu.cpp)在设备上运行 FGMRES(30)。[外部预条件器回调](adapter/pc.hh)负责调用玲珑 AMG 的构建、数值更新及单次 V 循环。外层迭代参数在 C++ 中设置，[amg.json](examples/amg.json)供玲珑 AMG 使用。
4. 解向量写回 DuMuX。主程序使用原矩阵和原始右端复算真实相对残差 `‖b − Ax‖₂ / ‖b‖₂`，再推进模型。CPU 和 GPU 的首个系统指纹必须一致，后续系统由各自的模型状态生成。

| 设置 | CPU | GPU |
| --- | --- | --- |
| 同机硬件 | 双路 Xeon Silver 4210，20 个物理核 | 单张 A100 PCIe 40 GB |
| 外层迭代 | DUNE-ISTL 2.10 | XianzhiKrylov 26.51.0 |
| 预条件器 | HYPRE BoomerAMG 3.2.1 | LinglongAMG 26.49 |
| 粗化与插值 | PMIS（8），extended+i（6），激进粗化 0 层 | SDK 默认粗化，配置文件未显式指定 |
| 平滑 | 分区内对称 Gauss–Seidel | L1-Jacobi，前后各 2 次 |

两端均用双精度、零初值、每 30 步重启，最多迭代 250 步。GPU 的初始化接口返回默认粗化编号 0，随附头文件未明确该编号对应的算法名。**PMIS 仅指已核实的 CPU 配置**。

## 跨步复用与数值验证

[复用判断](adapter/reuse.hh)逐项比较相邻系统。首次求解建立层次。若 CSR 行指针和列号相同但系数有变化，CPU 固定插值矩阵并逐层更新 `A_c = Pᵀ A P`，GPU 调用 `linglongamg_update_values`。若系数也完全相同，才直接使用现有预条件器。网格导致的稀疏结构变化会触发报错。

以点源渗流为例，一个物理时间步内要解三个线性系统。两端都先构建一次，再更新两次。Berea 只解一个系统，只有首次构建。五例合计每端 **101 次求解，5 次构建、96 次更新、0 次直接复用**。

| 算例 | 每端系统数 | 每端更新数 | CPU / GPU 累计迭代 | 最大真实相对残差 | 终场相对 L² 差异 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 点源渗流 | 3 | 2 | 19 / 22 | 8.338e-07 | 1.826e-16 |
| 固体导热 | 20 | 19 | 133 / 160 | 9.084e-07 | 5.962e-14 |
| Berea 砂岩传热 | 1 | 0 | 8 / 9 | 6.113e-07 | 1.311e-07 |
| 各向异性裂隙渗流 | 3 | 2 | 22 / 24 | 6.310e-07 | 1.588e-16 |
| 脑组织示踪剂扩散 | 74 | 73 | 617 / 934 | 9.957e-07 | 5.662e-08 |

最大真实相对残差取该算例两端所有系统中的最大值，限值为 10⁻⁶。终场差异按自由度顺序以 FP64 计算 `‖u_CPU − u_GPU‖₂ / ‖u_CPU‖₂`，限值为 10⁻⁴。五个算例均通过。

## 数据怎么读

[summary.csv](reference-results/summary.csv) 的每行同时给出一个算例的硬件、进程数、阶段用时、加速比和精度。[runs.csv](reference-results/runs.csv) 按算例和后端分为 10 行。`mpi20` 表示 CPU 组，`gpu4210` 表示同一台双路 4210 服务器上的单卡组。

在 [systems.csv](reference-results/systems.csv) 中按 `case` 和 `mode` 分组。把组内 `analysis_s` 和 `setup_s` 的和作为准备时间，再加上全部 `solve_s` 就得到合计时间。`action` 记录本次操作，`new_time_step` 标记是否进入下一物理时间步。`first_system_id` 是首个矩阵与右端项的 64 位指纹，读取时请按文本保留全部数字。

4 个正式作业均以 normal 提交。已逐条核对 202 次求解的收敛状态、真实残差、迭代次数和预条件器调用次数，并从 10 份原始 FP64 终场复算差异。仓库保留核验结果，完整场文件留在实验环境中。

## 算例与输入

| 模型 | 规模、离散与边界条件 | 来源 |
| --- | --- | --- |
| [点源渗流](examples/point/data/params.input) | 1000 × 1000，TPFA，原点以 10 kg/s 注水至 1 s | [DuMuX 点源示例](https://bwgit.de/hub/dumux/dumux/-/tree/3.10.0/test/porousmediumflow/1p/pointsources/timeindependent) |
| [固体导热](examples/heat/data/params.input) | 1000 × 1000，TPFA，100 个换热点沿正弦曲线排列，模拟 100 s | [DuMuX 固体能量示例](https://bwgit.de/hub/dumux/dumux/-/tree/3.10.0/test/porousmediumflow/solidenergy) |
| [Berea 砂岩传热](examples/berea/data/params.input) | 100 × 100 × 100 体素，沿 x 方向稳态传热，固体与孔隙扩散系数比 10⁶ | [Koch 等的三维传热算例](https://bwgit.de/hub/dumux/pub/koch2021a/-/tree/c4d8ec114afcfff85042a48d36569ab4da4f68cc/appl/upscale_3d) |
| [各向异性裂隙渗流](examples/fracture/data/params.input) | 1000 × 1005，MPFA，渗透率主轴 45°，各向异性比 5，裂隙内 5 层网格 | [Gläser 的裂隙问题](https://bwgit.de/hub/dumux/pub/glaeser2020c/-/tree/dd95b3b0199e9808c1ad74f9fe246d9d107328b8/appl/flow/1p_tensorial) |
| [脑组织示踪剂扩散](examples/brain/data/params.input) | 1,022,134 个四面体，顶点中心 Box 离散，分组织设置扩散系数，模拟 72 h | [Koch 的脑扩散模型](https://github.com/timokoch/dumux-braindiffusion-miniapp/tree/1b1ca8cda6ec7be79daafcb8e27b4fd5289ee051) |

点源、导热和裂隙由参数直接生成网格。砂岩和脑组织需从上游取得外部输入，[inputs.json](examples/inputs.json) 给出实测输入的 SHA-256。

- 砂岩使用上表所列版本中的 1,000,000 字节体素文件，按 `berea.raw` 与 `params.input` 放在同一运行目录。
- 脑组织使用 Riseth 等的 [Gonzo 数据集](https://doi.org/10.5281/zenodo.14266867)。从 `mesh-data.zip` 提取 `mri_processed_data/sub-01/modeling/resolution32/data.vtu`。在独立运行目录用 NumPy 和 meshio 执行 [refine.py](examples/brain/refine.py)，将 VTU 路径作为第一个参数。程序二分长于 3.5 mm 的原始边，插值边界观测并保留组织标签，生成 `mesh.bin`。用 `PREPARE_BOUNDARY` 宏和 CHOLMOD 单独编译 [main.cc](examples/brain/main.cc)，传入 `params.input` 生成 `fit.bin`。正式求解使用未定义该宏的主程序，CPU 和 GPU 共用同一份网格和拟合系数。

## 接入环境

使用 Linux x86-64、GCC 15.2、C++20、DuMuX 3.10.0 和 DUNE 2.10。编译算例时将 `adapter/` 和对应算例目录排在上游头文件目录之前。模型主程序按串行方式构建，运行时动态加载插件。脑组织另需串行 DUNE ALUGrid 2.10，边界拟合使用 SuiteSparse 7.12.2。

- **CPU** 使用 Open MPI 4.1.2、32 位索引 METIS 5.1.0 和与该 MPI 配套的 FP64 HYPRE 3.2.1。数值更新依赖 HYPRE 内部接口，需保留对应版本的内部头文件。将 `parallel.cc` 编译为 `libistl20.so`，用 `worker.cc` 链接该库。设置 `DMX_MODEL` 为算例程序的绝对路径，`MPI20_BIN` 为库和 worker 所在目录，`DMX_RANKS=20`。二维模型用 `DMX_DIM=2`，砂岩及脑组织用 `DMX_DIM=3`。在已分配的 20 个物理核上用 Open MPI 按核绑定，让各进程执行 [rank.sh](adapter/rank.sh)。
- **GPU** 使用 CUDA Toolkit 13.2.1、XianzhiKrylov 26.51.0 和 LinglongAMG 26.49。使用 SDK 与 CUDA 编译 `gpu.cpp` 为 `gpu.so`，设置 `DMX_PLUGIN` 指向该库，`LL_CFG` 指向 [amg.json](examples/amg.json)。使用一张可见的 A100 和单进程模型，传入 `params.input`。SDK 及设备授权需从[解得科技](https://store.solved-tech.com/)单独获取。
- 每个算例、每个后端使用独立的空输出目录。将输入放好后运行，得到 `linear.csv`、`reuse.csv` 和 `final.bin`。两端均限制模型与数学库为单线程。CPU 另写 `ranks.csv`，记录各进程的行数、迭代和分阶段时间。

## 来源与许可

保留 [DuMuX 贡献者名单](licenses/DuMuX-AUTHORS.txt)和各源文件原有声明。DuMuX 代码、砂岩和脑扩散模型见 [GPL 3.0](licenses/GPL-3.0-or-later.txt)，裂隙模型部分头文件注明 [GPL 2.0](licenses/GPL-2.0.txt) 或更新版本。脑组织参数文件标注 [CC0 1.0](licenses/CC0-1.0.txt)，Gonzo 原始数据采用 [CC BY 4.0](licenses/CC-BY-4.0.txt)。本目录仅提供应用侧代码、参数和测量记录，不分发第三方 SDK、授权文件或编译产物。
