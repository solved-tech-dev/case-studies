# 共振磁扰动

[English](README.md) | [简体中文](README.zh-CN.md)

JET位形下的model 303，环向周期为3，在计算区域边界施加取自JET线圈的n = 3外加磁扰动。该起始状态以`tstep = 5`推进时第4步发散，MUMPS和PanguLU都是如此，与求解器无关，因此本例只运行3步。

![共振磁扰动](field.png)

## 模型参数

| 项目 | 数值 |
|---|---|
| 模型 | 303 |
| 位形 | JET |
| 环向谐波 | n = 0, 3 |
| 块1阶数／非零元 | 124,299 / 31,022,047 |
| 块2阶数／非零元 | 248,598 / 124,088,188 |
| 时间步 | 3 |
| MPI进程 | 2 |
| GMRES迭代数 | 1, 1, 2 |
| PanguLU调用（完整／重分解） | 2 / 4 |

## 文件说明

- [JOREK输入](input/input)：从标准输入读入的namelist。
- [起始状态](input/start.h5)：加密网格上的平衡态，运行时复制为`jorek_restart.h5`。
- 线圈扰动场（`RMP_psi_cos_JET_N3.txt`、`RMP_psi_sin_JET_N3.txt`）及其起始时间（`RMP_start_time.dat`）。
- [案例文件](case.json)：编译期配置、文件哈希、解法器设置与参考值。
- 来源：JOREK回归测试[rmp_single_303](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/rmp_single_303)。

## 运行

按[构建说明](../../docs/BUILD-AND-RUN.zh-CN.md)完成编译与环境配置后，在`JOREK-with-Solved-Tech/`运行：

```bash
tools/build-jorek.sh rmp
mkdir -p _work/runs
python3 tools/run_case.py rmp --output _work/runs/rmp
```

适配器采用L0排序和L2结构复用，块结构不变时更新系数并执行数值重分解。物理设置见[案例介绍](../../docs/CASES.zh-CN.md)，检查内容见[计算结果检查](../../docs/VALIDATION.zh-CN.md)。
