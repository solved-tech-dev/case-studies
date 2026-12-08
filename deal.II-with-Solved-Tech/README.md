# deal.II 接入 PanguLU：三个百万阶有限元算例

deal.II 9.6.2 在 CPU 上装配稀疏方程、施加边界条件，PanguLU 26.49（CUDA 12.9）在单张 GPU 上求解，随后由 deal.II 输出可在 ParaView 打开的 VTU 场文件。三个案例共享同一个双精度通用 LU 适配器。

| 案例入口 | 方程阶数 | 推送使用的工况 | 输出字段 |
|---|---:|---|---|
| [cases/step-29/step-29.cc](cases/step-29/step-29.cc) | 3,281,922 | 聚焦超声，全局细化 8 次 | 复声场实部、虚部与幅值 |
| [cases/step-81/step-81.cc](cases/step-81/step-81.cc) | 1,050,624 | 二维 Maxwell，含 PML，全局细化 9 次 | 电场实部和虚部的平面分量 |
| [cases/step-8/step-8.cc](cases/step-8/step-8.cc) | 994,050 | 二维线弹性，704 × 704 个四边形单元 | 水平和竖直位移 |

## 接入位置

- 三个教程各自的 `solve()` 调用 [adapter/pangulu_solver.h](adapter/pangulu_solver.h) 声明的 `solved_tech::solve()`。矩阵装配、右端项与边界条件保留在案例源码中。
- [adapter/pangulu_solver.cc](adapter/pangulu_solver.cc) 遍历 deal.II 的行存储稀疏矩阵，生成从零开始的 CSC 列偏移、行号和系数。它注册主机矩阵、创建设备向量，使用 ND-L0 完成分析、LU 分解和回代，将解写回 `dealii::Vector<double>`，再用原矩阵校验相对残差（阈值 10⁻⁸）。
- [cases/step-29/step-29.prm](cases/step-29/step-29.prm) 设置焦距、波速、角频率和网格细化次数。[cases/step-81/parameters.prm](cases/step-81/parameters.prm) 设置偶极源、材料、界面电导率及 PML。[cases/step-8/step-8.cc](cases/step-8/step-8.cc) 直接定义网格和体力，运行一个网格层级。
- [patches/dealii-tutorials.patch](patches/dealii-tutorials.patch) 记录三个案例相对 v9.6.2 上游教程的全部源码改动，供移植或审阅。`cases/` 已包含应用这些改动后的文件，直接构建即可。

## 构建

在 x86-64 Linux 上准备支持 C++17 的编译器、CMake、deal.II 9.6.2、CUDA 12.9 运行时与匹配的 cuBLAS/cuBLASLt、PanguLU 26.49 SDK 和有效授权。包内保留三个案例与适配器，性能比较使用的其他求解器无需安装。

已有可用的 deal.II 安装时，在本包根目录执行：

```bash
export DEAL_II_DIR=/path/to/dealii-install
export PANGULU_ROOT=/path/to/pangulu-26.49-CUDA-12.9
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:/path/to/cuda-12.9/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
./scripts/build.sh
```

需要自行编译 deal.II 时，轻量包通过下列脚本下载并校验官方源码，完整包已在 `vendor/dealii-9.6.2/` 展开同一份官方源码，可从配置命令开始。以下命令使用系统 zlib 和 deal.II 自带的基础依赖。并行度可按主机内存调整。

```bash
./scripts/prepare-source.sh
cmake -S vendor/dealii-9.6.2 -B build-dealii -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PWD/install-dealii" -DDEAL_II_ALLOW_AUTODETECTION=OFF \
  -DDEAL_II_WITH_ZLIB=ON -DDEAL_II_COMPONENT_EXAMPLES=OFF -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build build-dealii --parallel 4
cmake --install build-dealii
export DEAL_II_DIR="$PWD/install-dealii"
# 另外设置上面的 PANGULU_ROOT 和 LD_LIBRARY_PATH
./scripts/build.sh
```

## 运行与查看结果

在分配到一张已授权 GPU 的节点上运行。程序使用首张 CUDA 可见设备。显式提供授权文件时，路径应指向本机有效的原始授权文件。

```bash
export PANGULU_LICENSE_PATHS=/path/to/your/license.key
export OMP_NUM_THREADS=40
./scripts/run-case.sh step-29
./scripts/run-case.sh step-81
./scripts/run-case.sh step-8
```

每次运行都会在 `runs/` 下创建独立目录并打印其位置。`run.log` 包含 PanguLU 版本、矩阵阶数、存储条目数和原方程相对残差。聚焦超声和电磁算例的场文件为 `solution.vtu`，线弹性为 `solution-0.vtu`。在 ParaView 中可分别查看 `Intensity`（复声场的模）、由四个平面分量计算的复电场幅值，以及由两个位移分量计算的位移模。

推送中的四种方法用同一导出矩阵和右端项计时，其时间范围为分析、数值分解和一次回代。上述脚本运行的是完整教程，另外包含网格生成、装配、数据转换、残差检查和场输出。

[上游来源与许可](NOTICE.md)
