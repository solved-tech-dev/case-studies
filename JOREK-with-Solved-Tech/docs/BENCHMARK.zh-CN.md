# 性能对比复现

[English](BENCHMARK.md) | [简体中文](BENCHMARK.zh-CN.md) · [首页](../README.zh-CN.md)

`benchmark/`目录提供性能对比的全部复现材料：基线求解器的驱动、编译与测量作业、各轮原始日志、汇总与画图脚本。没有机器时，可以直接用仓库里的原始数据重算全部数字并重画图；有PanguLU授权的GPU和一台CPU基线节点时，一条命令即可从编译开始完整重跑。

## 1. 对比什么

| 项目 | 内容 |
|---|---|
| 矩阵 | 四个案例第一个时间步中最大的预条件块，阶数18万–25万，非零元1.15亿–1.24亿 |
| 独立对比 | MUMPS、MKL PARDISO（CPU基线节点）与cuDSS、PanguLU（GPU）读同一份CSR，比较首次分解（分析+数值分解+一次求解）和重分解（同结构重分解+一次求解） |
| JOREK内对比 | 原版JOREK+MUMPS（CPU基线节点）与JOREK+PanguLU（GPU）按相同输入推进相同步数，比较每步预条件子分解时间和GMRES迭代数 |
| 仿真结果 | PanguLU运行写出的场分布图 |

## 2. 基线设置原则

基线一律使用上游原版和求解器库的默认行为，不针对这组矩阵调参：

| 求解器 | 版本 | 设置 |
|---|---|---|
| JOREK内MUMPS | JOREK `eaf299a6`原版、MUMPS 5.9.1 | 未打任何补丁，输入与PanguLU运行相同；MUMPS参数完全由JOREK自身设置 |
| MUMPS（独立） | 5.9.1 | 库默认值：只设定矩阵类型（非对称）、主机参与计算和集中式输入，不改任何ICNTL |
| MKL PARDISO | oneMKL 2026.2 | `pardisoinit`对实非对称矩阵（mtype=11）给出的默认值；矩阵在内存中转为1起始，因此不改iparm；线程数为MKL默认 |
| cuDSS | 1.0.0 | 默认配置 |
| PanguLU | 26.48 | 案例设置：排序L0、结构复用L2；另测一组加3步主机端迭代精化 |

参考环境的oneMKL 2026.2从Intel发布在PyPI的wheel安装（`MKL_PIP_VERSION`），其中只有`mkl_intel_lp64`接口层，MUMPS、ScaLAPACK和JOREK都链接它（`MKL_INTERFACE=intel_lp64`）。本测试只用到实双精度例程，这时它与`mkl_gf_lp64`行为相同。

运行布局属于部署而不是求解器参数：CPU基线节点上MUMPS用16个MPI进程×4个线程（`CPU_RANKS`×`CPU_THREADS`），PARDISO和cuDSS用库默认线程数，JOREK+PanguLU用2个进程×8个线程共享一块GPU。

两点说明：

- JOREK的`solvers/mod_mumps.f90`用一个从未赋值的成员设置ICNTL(7)，所以输入里的`mumps_ordering`不起作用，MUMPS实际总用AMD排序。基线保留这一行为，因为这就是原版JOREK的运行方式。
- 独立对比的矩阵由打了导出钩子的JOREK写出（`benchmark/src/patch_export.py`，只在设置`JOREK_EXPORT_DIR`时写文件）。这个构建只用于导出，JOREK内的MUMPS基线用的是未修改的JOREK。

若要考察其他设置，可在提交CPU求解器作业前设置`MUMPS_ICNTL`（如`"7=5,14=50"`）或`PARDISO_IPARM`（如`"2=3,8=0"`，按MKL文档的1起始编号）。改动会写进日志和汇总表，便于和默认结果区分。

## 3. 没有机器：用原始数据重算和画图

```bash
pip install matplotlib        # 只画性能图时需要；仿真图另需h5py
benchmark/plot.sh
```

脚本读取`benchmark/data/round*/`中的原始日志，每个数取各轮中位数，写出`_work/benchmark/report/numbers.json`、`check.md`和`figures/perf_*.png`。仿真图需要JOREK运行写出的HDF5文件，这些文件不随仓库发布；各案例的场分布见`cases/<case>/field.png`。

## 4. 有机器：一键重跑

需要：

- 一块40GB显存的NVIDIA GPU，以及对这块GPU有效的PanguLU 26.48许可证；
- 一台CPU基线节点（参考环境为双路Xeon Max 9462，64核），装有MPI、METIS和Intel MKL；站点文件指向的目录里没有HDF5 1.14.6和MUMPS 5.9.1时，会先从官方源码包编译（自动下载并校验SHA-256）；
- 能编译原版JOREK的环境，参见[构建与运行](BUILD-AND-RUN.zh-CN.md)；
- 默认使用Slurm；也可在一台同时具备上述CPU库和GPU的机器上用`--local`顺序运行。

复制`benchmark/site.env.example`，填写各依赖的路径和Slurm分区，然后：

```bash
benchmark/run.sh --site my-site.env --check     # 只检查环境，不提交
benchmark/run.sh --site my-site.env             # 编译、导出矩阵、测量3轮、汇总画图
```

参考集群使用`benchmark/sites/ssslab.env`。`run.sh`先检查许可证有效期是否覆盖整次运行、各依赖路径、输入文件哈希、JOREK版本与补丁、存储空间和Slurm分区，有问题时直接给出原因和修改方法，不提交任何作业。检查通过后按依赖提交：

| 作业 | 节点 | 内容 |
|---|---|---|
| `05-build-deps-cpu` | CPU | CPU节点用的HDF5和MUMPS（MKL ScaLAPACK，METIS与PORD排序），仅在`CPU_DEPS`下缺失时提交 |
| `06-build-deps-gpu` | GPU工具链 | GPU端构建用的HDF5和MUMPS（ScaLAPACK、OpenBLAS、PORD），仅在`GPU_HDF5`、`GPU_MUMPS`下缺失时提交 |
| `10-build-cpu` | CPU | 原版JOREK、带导出钩子的JOREK、`mumps_drv`、`pardiso_drv`、`coo2csr` |
| `11-build-gpu` | GPU工具链 | 四个JOREK+PanguLU可执行文件（`tools/build-jorek.sh`）、`pangulu_drv`、`cudss_drv` |
| `20-export` | CPU | 每个案例推进一步，把最大块写成`$MATS/<case>.csr` |
| `30-cpu-solvers` | CPU | MUMPS（3次取最好）、PARDISO（2次取最好） |
| `31-gpu-solvers` | GPU | PanguLU（不精化与3步精化）、cuDSS，各2次取最好 |
| `40-e2e-mumps` | CPU | 原版JOREK+MUMPS |
| `41-e2e-pangulu` | GPU | JOREK+PanguLU（`tools/run_case.py`，含结果检查），分两个作业 |
| `50-collect` | CPU | 汇总各轮，写出`$WORK/report/` |

测量作业（30、31、40、41）重复`--rounds`轮，默认3轮。参考集群上每轮约35分钟机时，不含排队。

| 选项 | 用途 |
|---|---|
| `--site FILE` | 站点文件 |
| `--rounds N` | 测量轮数（默认3） |
| `--cases "pellet rmp"` | 只跑部分案例 |
| `--skip-build`、`--skip-export` | 复用已有的可执行文件或导出矩阵 |
| `--work DIR` | 输出目录（默认`_work/benchmark`，已有结果时拒绝覆盖） |
| `--local` | 不用Slurm，在本机顺序运行全部作业 |
| `--dry-run` | 只打印将要提交的作业 |
| `--check` | 只做环境检查 |
| `--diagnose` | 列出上次各作业的终态，并在日志中查找已知错误 |

结果写在`$WORK/report/`：`check.md`是逐项对照表，`numbers.json`保存中位数、各轮原始值和参与轮数，`figures/`是图。集群上没有matplotlib时只写数字，把`numbers.json`和`round*/`复制到本机后用`benchmark/plot.sh --output DIR round1 round2 round3`画图。

## 5. 计时口径

- **独立对比**：只计求解器时间，不含读文件、格式转换和上传GPU；GPU每个阶段后同步。每个阶段取同一轮多次重复中最好的一次。
- **JOREK内**：每个时间步取各进程`Elapsed time analysis`的最大值加`Elapsed time factorize`的最大值，即关键路径上最大块的分解时间。首次分解比较四个案例的第1步，重分解比较弹丸第4步和共振磁扰动第2、3步。
- **多轮**：每轮先按上述口径取值，再对各轮取中位数；GMRES迭代数取第1轮，并记录各轮是否一致。倍数按中位数重新计算。

参考集群的CPU节点偶尔整体变慢25%–40%，同一可执行文件隔天重跑即恢复，所以默认跑3轮取中位数。单轮结果与发布数字差几个百分点属正常波动。

## 6. 参考结果

参考环境：双路Xeon Max 9462（64核）与A100 PCIe 40GB，3轮中位数，原始日志在`benchmark/data/`。

独立对比（秒，首次 / 重分解）：

| 案例 | MUMPS | PARDISO | cuDSS | PanguLU | PanguLU+3步精化 |
|---|---|---|---|---|---|
| 弹丸注入 | 8.75 / 6.15 | 15.07 / 5.96 | 9.03 / 0.68 | 1.04 / 0.48 | 1.26 / 0.69 |
| 散裂弹丸 | 7.47 / 4.96 | 14.44 / 4.80 | 7.60 / 0.57 | 0.90 / 0.39 | 1.10 / 0.58 |
| 共振磁扰动 | 6.59 / 4.04 | 17.26 / 3.98 | 9.48 / 0.64 | 0.89 / 0.36 | 1.07 / 0.55 |
| 撕裂模 | 7.13 / 4.53 | 8.90 / 4.82 | 7.27 / 0.67 | 0.97 / 0.43 | 1.18 / 0.63 |

JOREK内预条件子分解（秒）：

| 步 | 原版JOREK+MUMPS | JOREK+PanguLU | 倍数 |
|---|---|---|---|
| 弹丸注入 第1步 | 13.67 | 2.57 | 5.33 |
| 散裂弹丸 第1步 | 12.72 | 2.31 | 5.51 |
| 共振磁扰动 第1步 | 20.51 | 2.41 | 8.52 |
| 撕裂模 第1步 | 17.82 | 2.52 | 7.08 |
| 弹丸注入 第4步（重分解） | 10.14 | 0.73 | 13.83 |
| 共振磁扰动 第2步（重分解） | 17.08 | 0.62 | 27.36 |
| 共振磁扰动 第3步（重分解） | 17.09 | 0.63 | 27.22 |

按以上中位数，PanguLU相对各基线的倍数：

- 独立对比首次：MUMPS/PanguLU 7.35–8.45倍，PARDISO/PanguLU 9.17–19.40倍，cuDSS/PanguLU 7.48–10.65倍；PanguLU加3步精化后，MUMPS/PanguLU 6.15–7.35倍。
- 独立对比重分解：MUMPS/PanguLU 10.63–12.92倍。
- JOREK内：首次分解5.33–8.52倍，重分解13.83–27.36倍；18个比较步中有14步GMRES迭代数与MUMPS相同。

以上就是《PanguLU加速JOREK核聚变数值模拟》（PanguLU 26.48，默认基线版）推送中的全部数字：图2/4/6/8、图9和正文倍数都由这3轮数据生成，`benchmark/tools/reference.json`记录了这些发布值，`benchmark/plot.sh`生成的`check.md`逐项对照重跑结果与发布值。较早一版推送中的MUMPS用了METIS排序和分布式输入、PARDISO用了调优参数，MUMPS和PARDISO更快、倍数更低；本仓库只复现默认基线版。JOREK内的四个首步，MUMPS都比PanguLU少一次GMRES迭代，其余步数相同。

## 7. 常见问题

`run.sh --check`在提交前发现的问题会直接给出修改方法。作业失败时，作业日志末尾会列出匹配到的已知问题和处理办法；也可以随时运行`benchmark/run.sh --site FILE --diagnose`。已识别的问题包括：

| 现象 | 原因与处理 |
|---|---|
| `PanguLU ... failed with status 4`、`license_status`非0 | 许可证过期、路径错误或不是为这块GPU签发的；`--check`会显示到期时间和GPU序列号 |
| `GLIBC_x.yy not found` | 可执行文件或库在较新的系统上编译；在运行它的节点类型上编译，不要把较新的gcc运行库加入`LD_LIBRARY_PATH` |
| `error while loading shared libraries` | 运行库路径缺失；加到站点文件的`GPU_RUNTIME_LIBS`或`CPU_RUNTIME_LIBS` |
| `CUDA driver version is insufficient` | 驱动太旧；PanguLU 26.48需要CUDA 13驱动（580或更新） |
| `no CUDA-capable device` | 作业没申请到GPU；检查`SLURM_GPU`，不要自行设置`CUDA_VISIBLE_DEVICES` |
| MUMPS `INFOG(1)=-9`等 | 默认工作空间不足；基线有意保留默认值，可用`MUMPS_ICNTL="14=50"`另跑并注明 |
| `.csr is missing`、`NO_EXPORT` | 矩阵导出失败；检查`export/<case>/run.log`和`MATS`的写权限与空间（约6GB） |
| `differs from the reference`、Git LFS指针 | 输入文件不完整；`git lfs pull`或重新检出 |
| `patch does not apply` | JOREK版本不是`eaf299a6` |
| `could not download ... SHA-256` | 登录节点下载不到HDF5或MUMPS源码包；在别处下载`hdf5-1.14.6.tar.gz`和`MUMPS_5.9.1.tar.gz`放进站点文件的`DEPS_SRC` |
| `HDF5 build failed`、`MUMPS build failed` | 依赖编译失败，日志末尾有编译输出；检查`MPI_HOME`的编译器包装，以及`SCALAPACK_HOME`、`OPENBLAS_HOME`（GPU端）或`MKLROOT`、`METIS`（CPU端），删掉半成品目录后重跑 |
| `could not install oneMKL` | 从PyPI安装oneMKL失败；检查登录节点能否访问pypi.org，或把`MKLROOT`指向已安装的MKL并删去`MKL_PIP_VERSION` |
| Slurm `Invalid qos`、分区不存在 | 修改站点文件中的`QOS`和`SLURM_*`选项 |

## 8. 发布自己的数据

把各轮结果整理为`benchmark/data/`的格式（只保留文本日志，路径中的用户名替换为占位符）：

```bash
python3 benchmark/tools/publish_data.py --dest benchmark/data --scrub $USER _work/benchmark/round1 _work/benchmark/round2 _work/benchmark/round3
```

## 9. 目录结构

```text
benchmark/run.sh            一键运行：环境检查、按依赖提交、汇总
benchmark/plot.sh           由原始日志重算数字并画图，不需要GPU
benchmark/site.env.example  站点文件模板
benchmark/sites/            参考集群的站点文件和Makefile.inc模板
benchmark/jobs/             各步作业脚本（Slurm或--local运行）
benchmark/src/              四个求解器的独立驱动、矩阵格式转换、JOREK导出钩子
benchmark/tools/            汇总、画图、环境检查、错误诊断、数据整理
benchmark/data/round*/      参考环境各轮的原始日志
```
