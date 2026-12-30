# Firedrake 接入 PanguLU

三个线弹性算例共用一个独立的 PanguLU 求解程序。Firedrake 用 Python 描述模型并完成装配，适配层将单个实双精度方程组交给单张 GPU，检查解向量后输出位移场。网格由代码生成。

| 案例入口 | 网格与单元 | 自由度 | 数值非零元 | CSR 存储项 |
|---|---|---:|---:|---:|
| [三维方杆扭转](cases/torsion/model.py) | 640 × 22 × 22，P1 四面体 | 1,017,267 | 37,289,019 | 43,640,649 |
| [悬臂梁弯曲](cases/cantilever/model.py) | 720 × 180，P2 三角形 | 1,040,402 | 23,111,091 | 23,875,204 |
| [二维线弹性](cases/elastic2d/model.py) | 720 × 720，P1 三角形 | 1,039,682 | 12,395,572 | 14,532,484 |

CSR 存储项包含显式零。数值非零元按装配后严格非零的数值统计，可能随编译器与浮点运算顺序略有变化。算例采用一致的模型单位和小变形线弹性假设。

## 构建与运行

在 Linux x86-64 上准备 Bash、支持 C++17 和 OpenMP 的 GCC、兼容的 NVIDIA 驱动和 CUDA 12 开发环境。测试环境使用 A100 PCIe 40 GB、CUDA 12.9 和 PanguLU 26.51。请从[解得科技](https://solved-tech.com/)单独获取 SDK 和授权，按 SDK 文档完成授权并设置好依赖库路径。程序使用当前可见的第 0 张 GPU。

按 [Firedrake 安装指南](https://www.firedrakeproject.org/install.html)准备并激活 Firedrake 2025.10.4 环境，使用实双精度 PETSc 3.24.3、32 位索引、NumPy 和 SciPy。用单个 MPI 进程运行。完整包附有上游源码，轻量包可选用 `./scripts/prepare.sh` 下载并校验同一版本。该脚本仅准备源码，依赖环境需另行安装，详见 [vendor 说明](vendor/README.md)。

在本目录运行以下命令，将示例路径替换为本机安装路径。

```bash
export PANGULU_ROOT=/opt/pangulu
export CUDA_HOME=/usr/local/cuda-12.9
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$PANGULU_ROOT/lib64:$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
export PYTHON="$(command -v python3)"
export PANGULU_THREADS=40
"$PYTHON" -c 'import firedrake, scipy, numpy; from petsc4py import PETSc; print(PETSc.Sys.getVersion(), PETSc.ScalarType, PETSc.IntType)'
./scripts/build.sh
./scripts/run-all.sh runs/all
```

如 CUDA 的头文件与库分开安装，可分别指定 `CUDA_INCLUDE` 和 `CUDA_LIB`。请给每次运行指定新输出目录。三个算例串行执行，装配使用单线程，只有求解子进程使用 `PANGULU_THREADS` 个 OpenMP 线程。也可单独运行一个算例。

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "$PYTHON" run.py cantilever runs/beam
```

## 从方程组到位移场

- 两个平面应变问题通过 [PanguLUPC.apply()](adapter/pangulu.py) 接入 PETSc。KSP 采用 PREONLY，回调从 AIJ 矩阵取得 CSR，并将直接求解的结果写回 PETSc。悬臂梁长 4、高 1，左端固定、右端面力为 (0, −1)。正方形四边固定，体力为 (0, −1)，两个拉梅常数均为 1。
- 方杆尺寸为 16 × 1 × 1，左端固定，右端面力为 (0, 0.5 − z, y − 0.5)。程序先在小网格上将分段装配和整体装配逐项比较，再复用一个规则段的单元装配结果，合并 40 段的公共截面自由度。只对最右端加载，施加全局约束后一次求解整根方杆。方杆与悬臂梁均取杨氏模量 200、泊松比 0.3。
- [solve_csr()](adapter/pangulu.py) 写出输入并启动 [C++ 求解程序](adapter/pangulu_solver.cpp)。后者将 CSR 转为 CSC，用 `pangulu_matrix_create()` 和 `pangulu_multiple_vector_create()` 建立矩阵和向量，以 ND-L0 重排，调用 `pangulu_execute()` 分析、数值分解和回代。日志中的 `total` 以秒计，只包括上述三个阶段，排除装配、读写、数据准备和残差计算。
- 每个案例目录生成 `system.bin`、`solution.bin` 和 `field.npz`。相对残差 ‖Ax−b‖₂/‖b‖₂ 超过 10⁻⁸ 时退出。前两个文件保存求解器的输入和解，二维模型中的线性校正向量由 Firedrake 恢复为实际位移，请直接读取场文件进行后处理。

## 查看场与重新校验

安装 Matplotlib 后，可在三个算例都完成时运行下列命令，在输出目录生成三张位移图。场文件中的 `coordinates` 和 `displacement` 按节点一一对应，每行依次为 x、y 或 x、y、z 分量。方杆图按轴向压缩显示，颜色为横向位移大小，平面图展示向下位移。

```bash
"$PYTHON" scripts/plot-fields.py runs/all
"$PYTHON" -c 'import numpy as np; f=np.load("runs/all/cantilever/field.npz"); print(f["coordinates"].shape, f["displacement"].shape)'
```

对同一算例和完全一致的自由度顺序，可从已有解重新装配、核对残差并重建场。此操作无需再次调用 GPU。

```bash
OMP_NUM_THREADS=1 "$PYTHON" run.py cantilever runs/recheck --replay runs/all/cantilever/solution.bin
```

本目录只提供适配代码、模型及配套脚本。上游来源与许可见 [NOTICE.md](NOTICE.md)。
