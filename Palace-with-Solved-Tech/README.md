# Palace 接入 PanguLU：三个百万阶电磁仿真算例

本仓库提供 Palace v0.20.0 的 PanguLU 适配层、接口补丁和三个百万阶应用算例。Palace 在 CPU 上组装有限元方程，PanguLU 在单张 NVIDIA GPU 上求解。推送使用 PanguLU 26.48（CUDA 12.9）、一个 MPI 进程和 40 个主机线程。

## 从哪个算例开始

| 算例目录 | 方程组 | 有限元阶次 / 均匀细化级数 | 求解工况 |
| --- | ---: | --- | --- |
| [二维驱动腔体](cases/cavity2d-driven/) | 1,353,760 阶，复数 FP64 | 2 / 3 | 0.1 GHz 单频激励 |
| [三维匹配同轴线](cases/coaxial-matched/) | 1,405,632 阶，实数 FP64 | 3 / 2 | 两端 50 Ω，隐式时间步长 0.005 ns |
| [二维瞬态腔体](cases/cavity2d-transient/) | 1,353,760 阶，实数 FP64 | 2 / 3 | 调制高斯脉冲，隐式时间步长 0.1 ns |

每个算例目录都包含 `input.json`、`fields.json` 和可直接读取的 `mesh/` 网格文件。两个腔体使用相同的 `cavity2d.msh`，同轴线使用 `coaxial.msh`。

- `input.json` 是性能对比的原始仿真配置。推送计时使用驱动腔体在 0.1 GHz 的线性系统，以及两个瞬态算例的首个隐式时间步，统计分析、数值分解和一次回代。按此配置运行应用时，两个瞬态算例会分别积分至 1 ns 和 20 ns。
- `fields.json` 是生成推送场图时的配置。驱动腔体保存 0.1 GHz 的场，同轴线保存至 0.3 ns，二维瞬态腔体保存至 8 ns。运行后可用 ParaView 打开工作目录中 `postpro/paraview/` 下的 `.pvd` 文件。

## 接入代码

- [adapter/pangulu.hpp](adapter/pangulu.hpp) 实现直接求解器。`SetOperator()` 将施加边界条件后的系统转换为 CSC 并完成分析和 LU 分解。`Mult()` 上传右端项、回代并将解传回 Palace。同一算子上的后续右端项可复用已有因子。
- [patches/palace-pangulu.patch](patches/palace-pangulu.patch) 将适配器接入上游的 `palace/linalg/ksp.cpp`，为 `Solver.Linear.KSPType` 注册 `PanguLU` 选项，在 `palace/linalg/rap.cpp` 支持组装频域加权算子，并在 CMake 中添加 SDK 构建开关。
- [scripts/build.sh](scripts/build.sh) 编译并安装适配后的 Palace，[scripts/run-case.sh](scripts/run-case.sh) 在独立目录运行指定工况。

## 准备 Palace 源码

轻量发布包使用固定提交的上游源码。在包根目录执行下列命令。完整源码包已经准备好 `vendor/palace/`，解压后可直接进入构建步骤。

```bash
set -e
repo=$PWD
export PALACE_SRC="$repo/vendor/palace"
git clone --depth 1 --branch v0.20.0 https://github.com/awslabs/palace.git "$PALACE_SRC"
test "$(git -C "$PALACE_SRC" rev-parse HEAD)" = 517fb78665f824d9603a1efd0a5f2f494685f924
git -C "$PALACE_SRC" apply --check "$repo/patches/palace-pangulu.patch"
git -C "$PALACE_SRC" apply "$repo/patches/palace-pangulu.patch"
cp "$repo/adapter/pangulu.hpp" "$PALACE_SRC/palace/linalg/pangulu.hpp"
```

修改适配器后，重新执行最后一行复制命令并构建。也可将 `PALACE_SRC` 指向其他已应用同一补丁的源码目录。

## 构建

在 Linux 上准备 CMake 3.27 或以上、支持 C++20 的编译器、C 与 Fortran 编译器、MPI、BLAS/LAPACK、Git、GNU Make 和 pkg-config。PanguLU SDK、匹配的 CUDA 工具链及有效授权由使用者提供。以下命令从本包根目录运行，请将路径替换为实际安装位置。

```bash
export PANGULU_ROOT=/path/to/pangulu-26.48
export CUDA_HOME=/path/to/cuda-12.9
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
./scripts/build.sh
```

默认使用 Palace 的 CMake superbuild，按上游配置下载并构建第三方依赖，产物安装到 `install/`。若已有与该版本兼容的依赖安装树，可设置 `PALACE_DEPS_PREFIX` 后再次运行脚本，只编译 Palace。脚本接受额外 CMake 参数，`CMAKE_BUILD_PARALLEL_LEVEL` 可调整编译并行度。若 CUDA 数学库单独安装，请将匹配版本的 cuBLAS 库目录也加入 `LD_LIBRARY_PATH`。

## 运行

在分配有一张 GPU 的节点上执行。脚本默认使用 `install/bin/palace-x86_64.bin`；已有本适配版本时，可通过 `PALACE_BIN` 指向其可执行文件。推送使用一张 A100 PCIe 40 GB，同轴线需要较多主机内存。

```bash
export PANGULU_LICENSE_PATHS=/path/to/license
export OMP_NUM_THREADS=40
export OPENBLAS_NUM_THREADS=1
./scripts/run-case.sh cavity2d-driven
./scripts/run-case.sh coaxial-matched
./scripts/run-case.sh cavity2d-transient
```

要生成与推送一致的电磁场输出，请在算例名后加 `fields`，例如 `./scripts/run-case.sh coaxial-matched fields`。每次运行会在 `runs/` 下建立独立目录，输出路径会打印到终端。`run.log` 中的 `PanguLU LU` 给出实际阶数和标量类型，`PanguLU original-system residual` 给出原方程的残差范数及右端项范数，可用二者之比检查非零右端项的相对残差。

[源码出处和许可](NOTICE.md)
