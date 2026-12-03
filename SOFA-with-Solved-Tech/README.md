# SOFA 的 PanguLU 适配层

该适配层把 SOFA 组装的双精度稀疏方程组交给 PanguLU 26.48，并将解写回 SOFA 的未知量向量。目标环境为 Linux、CUDA 12 和 PanguLU ABI 2。

## 接口与源码

| 文件 | 职责 |
|---|---|
| [patches/sofa-direct.patch](patches/sofa-direct.patch) | 在 SOFA 的 `EigenDirectSparseSolver::invert()` 和 `solve()` 中接入适配库，传出标量 CSR 与右端向量，并在组件销毁时释放求解器。 |
| [adapter/bridge.cpp](adapter/bridge.cpp) | 实现动态库导出的创建、求解和销毁接口。逐次比较 CSR 结构和系数，决定重新分析、数值重分解或复用已有因子。 |
| [adapter/sparse.inc](adapter/sparse.inc) | 将零基 CSR 转换为 CSC，并保存系数位置映射，供后续重分解更新数值。 |
| [adapter/gpu_backend.inc](adapter/gpu_backend.inc) | 管理 PanguLU 句柄、矩阵描述符、向量和设备内存，调用 `pangulu_execute()` 完成分析、分解与求解。 |

SOFA 中的修改位于 `Sofa/Component/LinearSolver/Direct/src/sofa/component/linearsolver/direct/EigenDirectSparseSolver.{h,inl}`，另在该组件的 `CMakeLists.txt` 中链接系统动态加载库。

## 构建

在包根目录执行。准备 SOFA 的上游构建依赖、CMake 3.22 或更高版本、支持 C++20 的 GNU 编译器、OpenMP、CUDA 12 开发环境和已授权的 PanguLU 26.48 SDK。将下方 SDK、CUDA 和许可证路径替换为本机路径。

```bash
repo=$PWD
git clone https://github.com/sofa-framework/sofa.git vendor/sofa
export SOFA_SRC="$repo/vendor/sofa"
git -C "$SOFA_SRC" checkout 698d2e8d6dafdff014349290741b3b3d711b53cd
git -C "$SOFA_SRC" apply --check "$repo/patches/sofa-direct.patch"
git -C "$SOFA_SRC" apply "$repo/patches/sofa-direct.patch"

export CUDA_HOME=/usr/local/cuda-12.9
export PANGULU_ROOT=/path/to/pangulu-26.48
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
scripts/build-adapter.sh
scripts/build-sofa.sh
```

适配库生成于 `build/adapter/pangulu.so`。[SOFA 构建脚本](scripts/build-sofa.sh)编译 `runSofa` 及下列三个算例所需的 SOFA 组件。已有同版本 SOFA 构建树可通过 `SOFA_BUILD` 指定；场景所用的物理组件须在同一构建中可用。

## 在已有 SOFA 场景中启用

场景加载 `Sofa.Component.LinearSolver.Direct` 并使用其 Eigen 直接求解器，例如 `EigenSparseLU`。启动应用前设置以下环境变量，按 SDK 说明配置授权。适配层在调用期间使用 40 个主机线程，返回时恢复调用方的 OpenMP 设置。

```bash
export PANGULU_LICENSE_PATHS=/path/to/your/license.key
export SOFA_NATIVE_BRIDGE="$repo/build/adapter/pangulu.so"
export SOFA_DIRECT4_BACKEND=pangulu
"${SOFA_BUILD:-$repo/build/sofa}/bin/runSofa" /path/to/scene.scn
```

## 随包算例

三个场景均采用小变形六面体单元，固定 z=0 面，在重力作用下以 0.02 秒为步长进行隐式积分。网格由 SOFA 在读取场景时生成。

| 场景文件 | 网格节点数 | 位移自由度 |
|---|---|---:|
| [宽板](cases/wide_plate_180x232x8.scn) | 180 × 232 × 8 | 1,002,240 |
| [细长方梁](cases/square_beam_20x20x836.scn) | 20 × 20 × 836 | 1,003,200 |
| [薄板](cases/thin_panel_284x294x4.scn) | 284 × 294 × 4 | 1,001,952 |

设置上节的 PanguLU 环境变量后，以下命令依次运行三个场景，每例推进三个时间步。

```bash
for scene in "$repo"/cases/*.scn; do
    "${SOFA_BUILD:-$repo/build/sofa}/bin/runSofa" --noautoload -g batch -n 3 -a -b "$scene" || break
done
```

[来源与许可](NOTICE.md)
