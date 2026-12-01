# 构建与运行

[English](BUILD-AND-RUN.md) | [简体中文](BUILD-AND-RUN.zh-CN.md) · [首页](../README.zh-CN.md)

以下命令均在`JOREK-with-Solved-Tech/`目录中运行。使用集群时，请先申请GPU计算资源再运行案例。

## 1. 环境依赖

| 组件 | 要求 |
|---|---|
| 平台 | Linux x86_64 |
| 构建工具 | 支持OpenMP的GNU或Intel Fortran与C编译器、GNU Make、Git、Python 3 |
| MPI | JOREK支持的MPI库 |
| JOREK依赖库 | MUMPS（实数双精度）、ScaLAPACK、BLAS/LAPACK、HDF5、FFTW |
| PanguLU | 26.48、CUDA 13，包含SDK头文件和动态库 |
| GPU运行环境 | 匹配的NVIDIA驱动及CUDA 13 runtime和头文件，含cuSPARSE |

参考运行配置为一块A100 PCIe 40GB GPU、两个MPI进程各8个CPU核和100GiB主机内存。JOREK用MUMPS求解平衡态，因此MUMPS仍是构建依赖。

如需购买PanguLU并获取许可证，请访问[解得科技官网](https://solved-tech.com/)。请单独安装SDK与许可证，并核对上述接口版本。

## 2. 准备JOREK源码

将JOREK克隆到同级目录，切换到经过测试的版本并应用补丁：

```bash
git clone https://github.com/iterorganization/JOREK.git ../JOREK-eaf299a
export JOREK_SRC="$(cd ../JOREK-eaf299a && pwd)"
git -C "$JOREK_SRC" checkout eaf299a66774dc6af66a86c9fad6b369cc43a459
git -C "$JOREK_SRC" apply --check "$PWD/patches/jorek-pangulu.patch"
git -C "$JOREK_SRC" apply "$PWD/patches/jorek-pangulu.patch"
```

补丁加入`USE_PANGULU`编译开关和链接项，并在`solvers/mod_mumps.f90`中加入PanguLU分支，见[接入原理](INTEGRATION.zh-CN.md)。

## 3. 为每个案例编译可执行文件

先按JOREK文档为本机写好一份能编译原版JOREK的`Makefile.inc`（`Make.inc/`下有各平台模板），确认MPI、MUMPS、HDF5和FFTW路径正确。然后运行：

```bash
export PANGULU_ROOT=/path/to/external/pangulu-26.48
export CUDA_ROOT=/path/to/external/cuda-13
export JOREK_MAKEFILE_INC=/path/to/your/Makefile.inc
export LD_LIBRARY_PATH="$PANGULU_ROOT/lib:$CUDA_ROOT/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
for case in pellet aug_spi rmp tear; do tools/build-jorek.sh "$case"; done
```

JOREK在编译期确定物理模型和环向谐波，因此每个案例使用独立的源码副本，生成可执行文件`_work/build/jorek_<case>`。脚本将适配器复制到`solvers/`，复制`Makefile.inc`并追加`USE_MUMPS = 1`、`USE_PANGULU = 1`、`PANGULU_ROOT`和`CUDA_ROOT`，再用`cases/<case>/case.json`中的`config`字符串运行`util/config.sh`。

| 变量 | 用途 |
|---|---|
| `JOREK_SRC` | 已应用补丁的JOREK源码目录 |
| `JOREK_MAKEFILE_INC` | 能编译原版JOREK的`Makefile.inc` |
| `PANGULU_ROOT` | 包含`include/pangulu.h`及`lib/`下PanguLU库的目录 |
| `CUDA_ROOT` | 包含`include/`和`lib64/`的CUDA目录（默认`/usr/local/cuda`） |
| `BUILD_JOBS` | 并行编译进程数（默认4） |
| `BUILD_WORK` | 各案例源码副本所在目录（默认`_work/build`） |

本目录位于网络文件系统上时，请将`BUILD_WORK`设为节点本地盘；在NFS上编译JOREK可能慢10倍。JOREK的代码生成器链接同一组库，编译期间请保持`LD_LIBRARY_PATH`。为便于在没有NVIDIA驱动库的登录节点上编译，链接使用了`--allow-shlib-undefined`，这些库须在计算节点上可解析；运行前请用`ldd _work/build/jorek_pellet`检查。编译日志为源码副本中的`make.log`。

## 4. 配置运行环境

设置许可证位置及运行库搜索路径：

```bash
export PANGULU_LICENSE_PATHS=/path/to/your/authorized-license.key
export LD_LIBRARY_PATH=$PANGULU_ROOT/lib:$CUDA_ROOT/lib64:/path/to/external/runtime-libraries:$LD_LIBRARY_PATH
```

许可证须对所用GPU有效。MPI、HDF5、MUMPS和Fortran运行库可能需要额外配置路径。

## 5. 运行案例

```bash
mkdir -p _work/runs
python3 tools/run_case.py pellet  --output _work/runs/pellet
python3 tools/run_case.py aug_spi --output _work/runs/aug_spi
python3 tools/run_case.py rmp     --output _work/runs/rmp
python3 tools/run_case.py tear    --output _work/runs/tear
```

| 选项 | 用途 |
|---|---|
| `--output` | 新的运行目录，须不存在 |
| `--binary` | JOREK可执行文件（默认`_work/build/jorek_<case>`） |
| `--mpirun` | MPI启动命令，如`srun`或`"mpirun -s all"`（默认`mpirun`） |

运行工具核对输入文件的SHA-256，将其复制到运行目录，把`start.h5`改名为`jorek_restart.h5`，以两个MPI进程启动JOREK并从标准输入读入`input`，结束后检查结果。环境中未设置时，使用`OMP_NUM_THREADS=8`、`PANGULU_REORDERING_METHOD=L0`和`PANGULU_REUSE_LEVEL=L2`。在参考A100上每个案例约需2到5分钟。请独占GPU并串行运行案例，每次运行使用一个新输出目录。

### 输出文件

| 文件 | 内容 |
|---|---|
| `input`、`jorek_restart.h5`及数据文件 | JOREK实际使用的输入 |
| `application.log` | JOREK标准输出及适配器的`PANGULU bridge:`记录 |
| `application-exit.json` | 启动命令与退出状态 |
| `jorek*.h5` | 运行中写出的JOREK重启与结果文件 |
| `validation.json` | 步数、GMRES迭代数、块规模、PanguLU调用次数及检查状态 |

如需重新检查已有运行目录，使用`python3 tools/validate.py <case> <运行目录>`。检查内容见[计算结果检查](VALIDATION.zh-CN.md)。
