# Kratos 接入 LinglongAMG

本包将 LinglongAMG 26.49 接入 Kratos v10.4.4 的 `LinearSolver` 接口，提供四个二维温度输运算例，以及原生 AMGCL CPU／LinglongAMG GPU 两条运行路线。Kratos 负责模型、装配与物理步推进，应用侧 `BenchSolver` 传递 CSR 矩阵、右端项和初值，经原系统真实残差验收后回写解向量。

适用范围为 Linux x86-64、单进程、单 GPU、实数 FP64 和 32 位标量 CSR。GPU 路线直接由 LinglongAMG 执行 GMRES(50)＋AMG；CPU 基准使用 Kratos 内置 AMGCL 1.4.3 的 GMRES(50)＋聚合 AMG。SDK 句柄、矩阵描述符和设备缓冲区按非零初始残差的线性请求创建与释放，每次重新建层。

This product includes Kratos Multi-Physics technology.

| 位置 | 内容 |
| --- | --- |
| `adapter/` | C++ 适配层及 Python 加载入口 |
| `examples/` | 四例物理参数、材料、求解配置及官方小型原始网格 |
| `scripts/` | 源码准备、适配器构建、网格细化、运行与核验工具 |
| `upstream.lock.json` | 上游版本、提交、归档与原始输入校验值 |
| `source-manifest.json` | 发布文件的 SHA-256 清单 |
| `licenses/` | Kratos 及新增适配工具的许可 |

## 环境与构建

准备 Python 3.12+、NumPy、Bash、支持 C++20/OpenMP 的 GNU C++ 编译器、Boost、Eigen、CUDA Toolkit，以及同一 Python 解释器构建的 Kratos Release/OpenMP 安装。Kratos 至少需要 `ConvectionDiffusionApplication`；适配器同时需要源码树和其 CMake 构建目录中的生成头文件。

参考环境为 Python 3.13、GCC 13.3、Boost 1.90、Eigen 5.0 和 CUDA Toolkit 13.2。SDK 使用 **LinglongAMG 26.49**，需按 SDK 说明配置适用当前 GPU 的有效授权。SDK 头文件、动态库和设备授权通过 [解得科技商城](https://store.solved-tech.com/) 单独获取。

以下命令从本包根目录执行。先获取锁定的官方 Kratos 源码，再按 [Kratos 构建说明](https://github.com/KratosMultiphysics/Kratos/blob/v10.4.4/INSTALL.md) 准备与安装一致的源码及构建树：

```bash
python3 scripts/verify-package.py
python3 scripts/prepare-source.py --output work/kratos-source
# 已有官方归档时可加 --archive /path/to/Kratos-v10.4.4.tar.gz

export KRATOS_SOURCE_DIR=/path/to/Kratos-source
export KRATOS_BUILD_DIR=/path/to/Kratos-cmake-build
export KRATOS_INSTALL_DIR=/path/to/Kratos-install
export PYTHON=/path/to/kratos-venv/bin/python
export CXX=/path/to/g++
export BOOST_ROOT=/path/to/boost
export EIGEN_ROOT=/path/to/eigen
export CUDA_HOME=/path/to/cuda
export LINGLONGAMG_ROOT=/path/to/LinglongAMG-26.49

export PYTHONPATH="$KRATOS_INSTALL_DIR${PYTHONPATH:+:$PYTHONPATH}"
export LD_LIBRARY_PATH="$KRATOS_INSTALL_DIR/libs:$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
bash scripts/build-adapter.sh
```

`KRATOS_BUILD_DIR` 内应有 `kratos/` 生成头文件目录，`KRATOS_INSTALL_DIR` 内应有 `KratosMultiphysics/` 和 `libs/libKratosCore.so`，`EIGEN_ROOT` 应直接包含 `Eigen/Core`。适配器默认生成于 `work/build/`，可通过 `KRATOS_ADAPTER_BUILD_DIR` 指定构建位置；运行时使用 `KRATOS_ADAPTER_PATH` 指定自定义模块。源码、构建目录、安装、编译器及 Python ABI 应相互匹配。

## 四个算例与网格

| 算例目录 | 模拟内容 | 网格／实际矩阵 | 完整步数 |
| --- | --- | --- | --- |
| `basic_heat_steady` | 带均匀体热源、给定温度边界的二维稳态热扩散 | 410,881 节点，819,200 三角形，410,881 阶 | 1 |
| `basic_transport_bdf` | 给定温度边界下的二维瞬态隐式温度输运，步长 0.01 | 同上 | 5 |
| `source_term_diffusion` | 10∶1 矩形中均匀产热并向两端导热，速度为零 | 658,177 节点，1,310,720 三角形，658,177 阶 | 1 |
| `source_term_convection` | 给定 x 方向速度 2、热源 0.2 的矩形对流扩散 | 同上 | 1 |

前两例的给定速度均为零；后两例沿用官方 SourceTermTest 的大时间步近稳态设置。模型参数和单位沿用原输入，具体边界、材料和停止范围见各例的 `ProjectParameters.json`、`case.json` 与材料文件。

两份原始网格直接来自 [Kratos 官方测试](https://github.com/KratosMultiphysics/Kratos/tree/v10.4.4/applications/ConvectionDiffusionApplication/tests)。前两例共用细化 7 次的网格，后两例共用细化 8 次的网格。以下命令在有足够内存的计算节点执行：

```bash
"$PYTHON" scripts/prepare-mesh.py
```

脚本将结果写入 `work/meshes/`，逐项核对原始输入、生成文件 SHA-256 和节点／单元／边界数量。已存在且匹配的网格直接复用。`--output /path/to/meshes` 可指定输出位置，运行时用 `--mesh-dir` 指向同一目录。`--mesh-mode coarse` 使用随包原始网格，供接口检查；它与表内目标规模运行分开记录。

## 运行与验证

在分配好的计算资源中执行，每条轨迹启动一个独立进程，运行输出目录必须尚不存在。示例使用 20 个 OpenMP 线程；按本机资源调整 `--threads`。`--bind-physical-cores` 在 Linux 的当前 CPU 亲和性范围内，为每个线程选择一个不同物理核。

```bash
"$PYTHON" scripts/run-case.py basic_heat_steady cpu_gmres_amg \
  --output runs/basic_heat_steady/cpu_gmres_amg --threads 20
"$PYTHON" scripts/run-case.py basic_heat_steady a100_linglong_gmres_amg \
  --output runs/basic_heat_steady/a100_linglong_gmres_amg --threads 20

for case in basic_transport_bdf source_term_diffusion source_term_convection; do
  for route in cpu_gmres_amg a100_linglong_gmres_amg; do
    "$PYTHON" scripts/run-case.py "$case" "$route" \
      --output "runs/$case/$route" --threads 20
  done
done
"$PYTHON" scripts/verify-results.py runs
```

GPU 默认读取 `$LINGLONGAMG_ROOT/lib/liblinglongamg.so` 与 `examples/common/linglong_gmres_amg.json`，可分别用 `LINGLONGAMG_LIBRARY`、`LINGLONGAMG_CONFIG` 覆盖。GPU 始终选择进程可见的设备 0，单卡任务应通过资源调度或 `CUDA_VISIBLE_DEVICES` 指定目标卡。

小网格检查可在上述命令中加入 `--mesh-mode coarse` 并使用另一组输出目录，随后运行 `scripts/verify-results.py /path/to/coarse-runs --mesh-mode coarse`。CPU 路线还可加 `--verify-native`，同时调用 Kratos 原生 `AMGCLSolver` 对照适配器返回的解，接口对照差异阈值为 `2e-7`。

Slurm 示例使用通用资源入口，分区、GPU 类型、内存和 CPU 资源按实际集群配置：

```bash
export KRATOS_BUNDLE="$PWD"
sbatch --partition=your-gpu-partition --gres=gpu:1 \
  scripts/run-case.sbatch basic_heat_steady a100_linglong_gmres_amg \
  --output "$PWD/runs/slurm-heat-gpu"
```

每次运行在隔离的临时工作目录中推进。中间场、检查点及重启动输出关闭，结束后保存 `status.json`、`steps.json`、`solves.json/csv`、实际参数及终场 NPZ/VTK。终场导出为通过状态的一部分。

## 精度与计时

两条路线均为 GMRES(50)，预算 1000 次，FP64。CPU AMG 采用聚合粗化、ILU(0) 前后各平滑一次；LinglongAMG 采用 V 循环、L1-Jacobi 前后各平滑两次。完整参数随包提供，每次非零初始残差请求重新建立预条件器；精确零初始残差请求记零迭代与零 Setup/Solve。

适配器以装配后的原矩阵和右端项独立检查真实相对残差 `||b-Ax||_2 / ||b||_2 <= 1e-8`，通过后才回写 Kratos。`verify-results.py` 同时检查完整步数、全部线性请求、计时累计、两端输入身份和最终温度场；温度场按同一节点编号比较，相对 L2 差异阈值为 `2e-6`。内部求解状态、真实线性残差和终场差异分别记录。

`Setup` 记录预条件器构建，`Solve` 记录迭代及其中的预条件器应用，`Full = Setup + Solve`。CPU 的 GMRES 工作区初始化单列；GPU 两段在接口前后同步。装配、CSR 提取、显式传输、创建／销毁、状态查询、独立残差检查、回写和文件输出在这两段之外。每条轨迹累计其全部请求，数据不是重复运行平均值，Full 的含义是两个线性阶段的合计。

## 接口与来源

Python 构造入口 `python_linear_solver_factory.ConstructSolver` 返回派生于 `Kratos::LinearSolver` 的 `BenchSolver`。`Solve()` 提取标量 CSR，GPU 后端按 `linglongamg_create_from_config` → `linglongamg_read_csr` → `linglongamg_setup` → `linglongamg_solve` 调用，通过 `linglongamg_get_solve_info` 取得状态与统计，再回传并独立验算。

本包基于实际完成四例求解的应用侧适配源码整理，保留 CPU／LinglongAMG 的求解、同步和残差检查路径，去除其他后端分支及集群固定路径。官方原始网格、SourceTermTest 驱动及参数来源见 `upstream.lock.json`，新增适配工具及许可说明见 [LICENSE-NOTICE.md](LICENSE-NOTICE.md)。
