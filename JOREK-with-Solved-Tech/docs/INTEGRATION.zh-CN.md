# JOREK与PanguLU的接入原理

[English](INTEGRATION.md) | [简体中文](INTEGRATION.zh-CN.md) · [首页](../README.zh-CN.md)

## 求解入口

```text
JOREK：组装隐式时间步方程组，构造按谐波分块的预条件子
  → mod_mumps：按谐波族调用初始化／分析／分解
  → mod_pangulu（Fortran）：在族内0号进程收集该族的COO矩阵
  → pangulu_bridge（C）：COO转CSC，PanguLU分析与分解或重分解
  → GMRES迭代：mod_mumps求解／多右端项求解 → 各块调用PanguLU求解
  → JOREK：更新物理场，推进时间步，输出结果
```

JOREK的预条件子用块对角矩阵近似隐式方程组，每个环向谐波族对应一块，由各自的一组MPI进程求解。[patches/jorek-pangulu.patch](../patches/jorek-pangulu.patch)在`solvers/mod_mumps.f90`的初始化、分析、分解、求解、多右端项求解和释放入口加入`USE_PANGULU`分支。分支只在`mmss%equilibrium`为假时生效，因此启动时的平衡态求解仍使用MUMPS。补丁还在`Makefile`和`defaults.mk`中加入编译开关、`pangulu_bridge.o`以及PanguLU和CUDA的链接项。

[mod_pangulu.f90](../adapter/mod_pangulu.f90)为单个谐波族实现上述入口，[pangulu_bridge.c](../adapter/pangulu_bridge.c)和[pangulu_bridge.h](../adapter/pangulu_bridge.h)提供它调用的C函数。矩阵组装、GMRES迭代、时间推进和结果输出仍由JOREK完成。

## 矩阵与向量的数据流

1. 初始化时，每个族的0号进程在本进程的0号GPU上创建PanguLU句柄，句柄从环境变量读取`PANGULU_REORDERING_METHOD`和`PANGULU_REUSE_LEVEL`（未设置时为`L0`和`L2`）；复用级别不是`L2`时，每次分解都是完整分解。
2. 分解时，单进程的族直接把JOREK的COO数组交给适配器，不做复制；多进程的族用`MPI_Gatherv`把各进程的COO片段收集到0号进程，下标与上一步相同时只收集数值。
3. 适配器用OpenMP并行构造CSC存储，按COO顺序合并重复项，并记录每个CSC元素对应的COO下标；随后上传矩阵，执行`ANALYSIS`和`NUMERIC_FACTORISATION`。
4. 之后的分解调用逐字节比较COO下标与缓存。结构不变时只上传COO数值，在GPU上用cuSPARSE按CSC顺序收集，再执行`REFACTORISATION`。结构改变或重分解失败时，重建句柄并执行完整分解。
5. GMRES每次应用预条件子时，各族0号进程以一个或多个右端项调用`SOLVE`，沿用JOREK集中存放右端项的方式。

PanguLU分解时不做动态选主元。pellet、aug_spi和rmp中单个块求解的相对残差为1e-2到0.2，由外层GMRES吸收，迭代数与MUMPS相差不超过1次，见[计算结果检查](VALIDATION.zh-CN.md)。

## 对象生命周期与复用

每个族的PanguLU句柄、CSC结构、COO到CSC的映射和GPU缓冲区在时间步之间保留。何时重建预条件子由JOREK决定；每次重建对每个族调用一次分解，适配器按上述规则选择完整分解或重分解。释放入口销毁句柄和缓冲区。

四个案例中，两个族都在第1步完整分解。pellet在第4步对两个族重分解，rmp此后每步重分解，aug_spi和tear在5步中都复用第1步的分解结果。

## 计时输出

| 记录 | 内容 |
|---|---|
| `PANGULU bridge: config` | 生效的排序与复用级别 |
| `PANGULU bridge: COO to CSC` | 完整调用的块规模、结构检查与格式转换时间 |
| `PANGULU bridge: full factor` | 上传、句柄设置、分析和数值分解时间 |
| `PANGULU bridge: refactor` | 结构检查、数值上传、GPU收集和重分解时间 |
| `PANGULU bridge: call total` | 单次适配器调用的墙钟时间及模式 |
| JOREK `Elapsed time factorize` | JOREK计的分解时间，含MPI收集 |

0号进程的`PANGULU fortran`记录给出多进程族收集矩阵所用的时间。

## 接口范围

适配器支持实数双精度系统，每个谐波族在一块GPU上使用一个PanguLU句柄，COO下标可为32位或64位。案例使用两个MPI进程，每个进程一个族，共享一块GPU。复数预条件子、JOREK的其他求解后端以及跨多GPU的族不在已验证接口范围内。

编译与运行命令见[构建与运行](BUILD-AND-RUN.zh-CN.md)。
