# PanguLU 接入 Code_Aster

Code_Aster 完成二维结构的有限元装配，PanguLU 接收装配后的实双精度矩阵和右端项，在单 GPU 上求解。位移传回 Code_Aster 后，由原有后处理命令提取节点位移或应力，并将场写入 MED 文件。

## 三个案例

| 运行名 | 模型与输入 | 阶数 / 完整存储非零元 | 物理校验 |
|---|---|---:|---|
| `cylinder` | 四分之一厚壁圆筒，平面应变，内壁均布压力。由 `cases/cylinder/generate_mesh.py` 生成 500 × 1000 个四边形单元 | 1,003,002 / 17,997,992 | 外壁径向位移与拉梅解对照 |
| `sslp01a` | 端部受剪悬臂梁，平面应力。对 `cases/sslp01a/mesh.mail` 中的八节点四边形全局细化 6 级 | 1,183,746 / 36,961,266 | 自由端 N33 竖向位移与参考值 0.341 mm 对照 |
| `sslp02a-wide` | 圆孔板受拉，由 `cases/sslp02a-wide/mesh.mmed` 细化 6 级，恢复半径 10 的孔边，将四分之一域扩至 200 × 300 | 3,609,858 / 64,856,568 | 孔边 A 点的 σyy 和 E 点的 σxx 与无限板参考值 7.5、−2.5 对照 |

每个案例的 `case.comm` 包含材料、约束、载荷、场输出及参考值容差。非零元按展开对称存储、合并重复坐标后的完整矩阵统计。

## 构建

在 Linux 上先加载已安装的 Code_Aster 17.5.0 运行环境，使 `run_aster` 可用。需要动态链接的双精度 MUMPS 库、与该库 ABI 匹配的 Fortran 编译器和 `dmumps_struc.h`、C/C++17 编译器，以及已授权的 PanguLU 26.49（CUDA 12.9）SDK。以下示例中的路径替换为安装位置。先配置 SDK 对应的授权和运行环境，并保留其库路径。

```bash
export PANGULU_ROOT=/opt/pangulu
export PANGULU_WORKER_LIBRARY_PATH="$PANGULU_ROOT/lib:/usr/local/cuda-12.9/lib64:${LD_LIBRARY_PATH:-}"
# 加载 Code_Aster 自身的环境后，再指向该安装使用的 MUMPS。
export MUMPS_INCLUDE_DIR=/opt/aster-env/include
export CA_REAL_DMUMPS=/opt/aster-env/lib/libdmumps.so
scripts/build.sh
```

可通过 `CC`、`CXX`、`FC` 指定编译器。默认构建目录是 `build/`，构建和运行时可设置同一个 `BUILD_DIR`。完整包的上游源码位于 `vendor/codeaster-17.5.0/`。轻量包可用 `scripts/prepare-source.sh` 补齐源码。已有匹配的 Code_Aster 安装时可直接构建适配层。

## 运行与查看场图

在分配了一张 CUDA 可见 GPU 的计算节点上运行。验证环境采用单张 A100 PCIe 40 GB 和 40 个主机线程。为较大的圆孔板预留足够内存，测试作业申请 118 GiB 主机内存。临时目录需有至少 2 GiB 可用空间，运行目录需能保存网格与结果。

```bash
export OMP_NUM_THREADS=40
scripts/run-case.sh cylinder      runs/cylinder
scripts/run-case.sh sslp01a       runs/sslp01a
scripts/run-case.sh sslp02a-wide  runs/sslp02a-wide
```

第二个参数是本次新建的输出目录。运行结束后，`application.mess` 和 `launcher.log` 记录状态与案例校验，适配器打印 `relative_residual` 和 `status=0`。用 ParaVis 或支持 MED 的后处理工具打开 `field.med`，圆筒及悬臂梁选 `DEPL`，圆孔板选 `SIGM_NOEU` 的 `SIYY` 分量。

## 适配入口

1. 每个 `cases/<案例名>/case.comm` 通过 `MECA_STATIQUE` 装配并发起线性求解。脚本为该次运行设置 `LD_PRELOAD`，由 `adapter/dmumps_hook.F90` 接管 `METHODE="MUMPS"` 对应的双精度接口。初始化、结束交给 `adapter/mumps_lifecycle.c` 调用原库。
2. `adapter/matrix_bridge.c` 将集中式坐标三元组展开、排序并合并重复项，生成零起始 CSC。列偏移为 64 位，行索引为 32 位。`adapter/worker_io.c` 在本次运行的私有目录交换矩阵和解，以独立进程加载 GPU 运行库。
3. `adapter/pangulu_worker.cc` 创建矩阵、右端项和解向量，设置 ND-L0 重排，依次执行分析、数值 LU 分解和回代。原进程按原方程检查相对残差（阈值 10⁻⁸），将通过检查的解写回 Code_Aster。

当前入口对应本包三个静力案例，使用一个 MPI 进程、一个集中式实矩阵和单个右端项，按独立的分析、分解、回代接口顺序调用。所有 PanguLU 计算阶段在右端项就绪后执行。各次调用重新建立求解器状态。许可与上游来源见 [NOTICE.md](NOTICE.md)。
