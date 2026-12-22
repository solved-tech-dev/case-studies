# Goma × PanguLU · 三个百万阶多物理场案例

本示例把 Goma 装配的首个牛顿线性系统交给 PanguLU 求解。Goma 在单进程中读取材料、处理边界并组装雅可比矩阵和右端项。独立的 GPU 程序读入该系统，求出一个双精度牛顿修正向量，再用原方程检查残差。

**复现范围**为加密网格的首次主方程组求解。程序导出后即退出，不把修正量回写到 Goma，也不推进后续牛顿迭代、附加约束或时间步。推送中的场图来自原始网格完整仿真，不能从这一个向量直接生成。

| 案例与入口 | 每条边细分数 | 矩阵阶数 | 数值非零元 | CSR 存储项（含显式零） | 默认重排 |
|---|---:|---:|---:|---:|---|
| [柔性辊涂](cases/roll/model.json) · roll | 21 | 1,056,370 | 56,809,976 | 80,463,154 | ND-L0 |
| [沟槽电镀](cases/plating/model.json) · plating | 11 | 1,051,825 | 46,771,064 | 65,652,783 | ND-L1 |
| [黏弹性薄膜流延](cases/film/model.json) · film | 7 | 1,078,756 | 80,302,502 | 148,460,552 | ND-L1 |

## 构建环境

在 Linux x86-64 下，从本目录运行以下命令。准备 Bash、curl、tar、patch、sha256sum、CMake、支持 OpenMP 的 C/C++17 编译器、Fortran、MPI 以及 Python 3.10 或更新版本。Goma 依赖 Trilinos、SEACAS（Exodus、Aprepro）、NetCDF、SuiteSparse（UMFPACK）、METIS、BLAS/LAPACK 等，参考 [Goma 构建说明](https://github.com/goma/goma/blob/709cfe598581b40c538ca7ef0515bb43d49ec063/BUILD.md)。其中 UMFPACK 用于编译已有矩阵整理入口，导出发生在其分解之前。

轻量包按提交和 SHA-256 获取 Goma 与 GUTS 文件。完整包已缓存这两类文件，编译环境、第三方依赖和 PanguLU 仍须另备。辊涂和电镀使用 Goma 7.9.0，薄膜流延使用包含所需膜厚方程的后续版本。具体提交和模型来源见 [vendor/README.md](vendor/README.md)。

在 [解得科技](https://solved-tech.com/) 获取 PanguLU SDK 及授权，按 SDK 说明在计算节点配置授权。已验证的环境使用 PanguLU 26.51、CUDA 12.9、一张 NVIDIA A100 PCIe 40 GB 及 40 个主机线程。将示例路径换成本机安装位置。

```bash
python3 -m pip install -r requirements.txt
export PANGULU_ROOT=/opt/pangulu
export CUDA_HOME=/usr/local/cuda-12.9
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
scripts/build.sh all
```

如需指定依赖目录，分别构建装配端和求解端。下面假定库安装在同一前缀下。可通过 JOBS 控制并行构建数，通过 CUDA_INCLUDE、CUDA_LIB 指定独立的 CUDA 头文件和库路径。

```bash
export TPL=/opt/goma-tpls
scripts/build.sh goma -DCMAKE_PREFIX_PATH="$TPL" \
  -DTrilinos_DIR="$TPL/lib/cmake/Trilinos" \
  -DSEACASExodus_DIR="$TPL/lib/cmake/SEACASExodus" \
  -DSEACASAprepro_lib_DIR="$TPL/lib/cmake/SEACASAprepro_lib" \
  -DUMFPACK_DIR="$TPL" -DMETIS_PREFIX="$TPL"
scripts/build.sh solver
```

默认生成 build/goma-90474e77/goma、build/goma-709cfe59/goma 和 build/pangulu_solver。只做辊涂或电镀时可指定 `GOMA_REVISIONS=90474e77 scripts/build.sh goma`，只做流延时指定 `709cfe59`。如果修改过源码或补丁，先将旧 build 目录移走，再从干净目录构建。

## 运行

在分配到 GPU 的节点上运行。求解器使用进程可见的第 0 张卡，启动时打印实际型号。调度器分配的 GPU 和 CPU 应与任务匹配。三个系统文件合计约 3.6 GB，另需为网格、构建及临时文件预留空间。

```bash
export GOMA_HOST_THREADS=40
scripts/run-all.sh runs/demo
```

每次重新装配请使用新的运行目录，防止混入旧网格。若 CPU 和 GPU 节点共享文件系统，也可分两步执行。以下示例与上面的全流程任选其一。

```bash
# CPU 节点
scripts/run-all.sh runs/split assemble
# GPU 节点
scripts/run-all.sh runs/split solve
```

仅运行单个案例时，用 `scripts/run-case.sh plating runs/one`，可将 plating 换为 roll 或 film。重复求解可直接执行 `scripts/run-case.sh plating runs/one solve`。每次都会先检查原系统的 SHA-256，再创建独立的 solve.* 目录。

## 检查结果

成功时会打印 VALIDATED 和 solution.f64 的路径。每次求解的 solver.log 记录实际设备、重排策略、阶段时间和相对残差。total_solver_s 是分析（含重排）、数值分解、一次回代之和，不含装配、文件读写、格式转换和校验。比较多轮结果时，应在同一配置下分别求和后取中位数。

脚本只在相对残差 ‖Ax−b‖₂/‖b‖₂ ≤ 10⁻⁸ 时写出解。可用 SciPy 从原始 CSR 独立复核。以下命令检查 runs/demo 中已保存的所有解。

```bash
for case_dir in runs/demo/{roll,plating,film}; do
  for x in "$case_dir"/solve.*/solution.f64; do
    python3 scripts/verify.py "$case_dir" "$x" || exit 1
  done
done
```

**辊涂的数值稳定性**。默认 ND-L0 在额外复验中曾出现相对残差约 1.01×10⁻⁸，超过阈值时程序返回失败并保留日志。可对同一系统显式启用 ND-L1 匹配。复验中该配置的残差降至约 2.44×10⁻¹⁰，但分析耗时显著增加。两种策略的计时应分别统计。若全流程在辊涂处中止，先检查日志，再按单案例命令继续其余案例。

```bash
GOMA_ORDERING=ND-L1 scripts/run-case.sh roll runs/demo solve
```

## 代码入口和交换格式

- [cases/prepare.py](cases/prepare.py) 校验原始输入，在运行副本中选择 umf 入口。[cases/refine.py](cases/refine.py) 细分二次单元、重建边界集合并处理初值。三个 model.json 记录原始文件、校验和、网格细分和求解参数。
- [scripts/prepare-source.sh](scripts/prepare-source.sh) 获取和校验上游源码，在独立工作树中应用 [adapter/goma.patch](adapter/goma.patch) 和 7.9 专用的编译兼容补丁。设置 GOMA_EXPORT_FIRST 后，src/sl_umf.c 中的 SL_UMF 调用 [adapter/export_csr.h](adapter/export_csr.h)，将已合并对角项的零基 CSR 和一个右端项写入 system.bin。
- [adapter/pangulu_solver.cc](adapter/pangulu_solver.cc) 校验 CSR，将其转为 CSC。solve_csc() 创建矩阵及向量，并分别调用 pangulu_execute() 执行分析、LU 分解和回代。[scripts/verify.py](scripts/verify.py) 独立检查已保存的修正量。
- system.bin 按小端序依次存放三个 int64（阶数 n、存储项数 nz、标量字节数 8）、int64 行指针 n+1 项、int32 列号 nz 项、float64 系数 nz 项、float64 右端项 n 项。solution.f64 是连续的 n 个 float64，无文件头。

许可和分发范围见 [NOTICE.md](NOTICE.md)。公开分享时选用轻量源码包。请勿提交运行目录、SDK、密钥或本机授权文件。
