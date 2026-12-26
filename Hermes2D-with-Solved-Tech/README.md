# Hermes2D 接入 PanguLU

三个案例均在指定网格上装配一次实双精度线性方程组，使用单张 GPU 求解，再回到 Hermes2D 重建有限元场。案例程序与求解程序通过文件交换数据，可以分开构建和运行。

| 目录 | 物理问题与网格设置 | 自由度 | CSR 存储项数 | 输出场 |
| --- | --- | ---: | ---: | --- |
| [elastic](cases/elastic/main.cpp) | 钢板顶边均布拉力，底边右段固定，P4 均匀细化 6 次 | 1,313,280 | 87,771,104 | displacement_y，竖向位移，m |
| [heat](cases/heat/main.cpp) | 恒温与对流换热边界，P5 均匀细化 7 次，向凹角再细化 12 次 | 1,233,300 | 52,921,330 | temperature，温度，℃ |
| [poisson](cases/poisson/main.cpp) | −Δu = −4，边界值为 x² + y²，P5 均匀细化 7 次 | 1,226,241 | 52,500,921 | u，标量解 |

CSR 存储项包括显式零。每个案例的 `main.cpp` 设置有限元空间、细化规则和边界条件，`forms.cpp` 给出弱形式，`.mesh` 保存初始网格。

## 构建与运行

使用 Linux x86-64、支持 C++17 和 OpenMP 的 GCC、CMake 3.16 及以上、Make、Judy 开发库、Bash、GNU coreutils、tar、gzip 和 patch。轻量包首次构建还需 curl 和 GitHub 网络访问。完整包已附带固定版本的上游源码，见 [vendor 说明](vendor/README.md)。

GPU 求解需要兼容的 NVIDIA 驱动、CUDA 开发环境和独立获取的 PanguLU SDK 及有效授权。验证环境使用 A100 PCIe 40 GB 和 PanguLU 26.51。请按 [解得科技](https://solved-tech.com/) 提供的说明配置授权。运行以下命令前，按实际安装位置修改环境变量，并确保当前进程可见所分配的 GPU。

```bash
export PANGULU_ROOT=/opt/pangulu
export CUDA_HOME=/usr/local/cuda
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$PANGULU_ROOT/lib64:$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=40
./scripts/build.sh
./scripts/run-all.sh runs/first
```

Judy 安装在非系统目录时，设置 `JUDY_ROOT` 指向含有 `include/Judy.h` 和 `lib` 或 `lib64` 的前缀，将库目录加入 `LD_LIBRARY_PATH`。CUDA 头文件和库分开安装时可另设 `CUDA_INCLUDE` 与 `CUDA_LIB`。构建默认并行度为 4，可用 `JOBS` 修改。

只运行一个案例可用 `./scripts/run-case.sh elastic runs/one`，也可改用 `heat` 或 `poisson`。运行脚本从项目根目录解析相对路径，要求每次使用新的输出目录。三个系统文件共约 2.4 GB，请为装配和求解预留足够的主机内存与磁盘空间。

## 从装配到场重建

1. [adapter/hermes_io.h](adapter/hermes_io.h) 调用 `LinearProblem::assemble()`，按零基 CSR 写出完整矩阵和一个右端项。
2. [adapter/pangulu_solver.cpp](adapter/pangulu_solver.cpp) 将 CSR 转为 CSC，以 `pangulu_matrix_create()` 和 `pangulu_multiple_vector_create()` 建立矩阵与向量，设置 ND-L0 重排，分阶段调用 `pangulu_execute()`。日志中的 `total` 只包含分析、数值分解和回代，单位为秒。程序用原始 CSR 核对 ‖Ax−b‖₂ / ‖b‖₂，超过 10⁻⁸ 时返回失败。
3. 案例程序读取系数向量，通过 `set_fe_solution()` 和 `Linearizer` 重建场。用 ParaView 打开各案例的 `field.vtk`。弹性案例求解两个位移分量，场文件展示竖向分量。Poisson 案例可按顶点坐标与解析解 u = x² + y² 比较。

只构建装配与后处理程序可用 `WITH_PANGULU=OFF ./scripts/build.sh`。以下分步运行示例需先完成含 GPU 求解程序的构建。

```bash
root="$PWD"
mkdir -p runs
mkdir runs/manual
cp cases/elastic/sample.mesh runs/manual/
cd runs/manual
"$root/build/app/elastic" assemble system.bin
"$root/build/app/pangulu_solve" system.bin solution.bin
"$root/build/app/elastic" field solution.bin field.vtk
```

`system.bin` 采用小端二进制布局，依次为 3 个 int64 值（阶数 n、存储项数 nz、标量字节数 8）、int64 行指针数组 [n+1]、int32 列下标数组 [nz]、FP64 系数数组 [nz] 和 FP64 右端项 [n]。`solution.bin` 为连续 n 个 FP64 系数，无文件头。重建时应使用装配时相同的网格、阶次、边界条件与自由度顺序。

源码来源和变更见 [NOTICE.md](NOTICE.md)。
