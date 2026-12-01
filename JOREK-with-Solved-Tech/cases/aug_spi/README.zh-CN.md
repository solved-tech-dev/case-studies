# 散裂弹丸注入

[English](README.md) | [简体中文](README.zh-CN.md)

ASDEX Upgrade位形下含中性粒子、离子与电子分温的model 600，注入散裂弹丸碎片。图为第1步后的电子温度与偏滤器附近的中性粒子密度。

![散裂弹丸注入](field.png)

## 模型参数

| 项目 | 数值 |
|---|---|
| 模型 | 600 |
| 位形 | ASDEX Upgrade |
| 极向网格 | 94 × 169 |
| 环向谐波 | n = 0, 1 |
| 块1阶数／非零元 | 90,810 / 28,851,390 |
| 块2阶数／非零元 | 181,620 / 115,405,560 |
| 时间步 | 5 |
| MPI进程 | 2 |
| GMRES迭代数 | 2, 5, 6, 6, 6 |
| PanguLU调用（完整／重分解） | 2 / 0 |

## 文件说明

- [JOREK输入](input/input)：从标准输入读入的namelist。
- [起始状态](input/start.h5)：加密网格上的平衡态，运行时复制为`jorek_restart.h5`。
- 模型读取的剖面与输运表（`rho.dat`、`t.dat`、`ffp.dat`、`dperp.dat`、`zkperp.dat`）和原子数据（`*89_ar.dat`）。
- [案例文件](case.json)：编译期配置、文件哈希、解法器设置与参考值。
- 来源：JOREK回归测试[AUGSPI_600_vpar_TiTe_rhon](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/AUGSPI_600_vpar_TiTe_rhon)。

## 运行

按[构建说明](../../docs/BUILD-AND-RUN.zh-CN.md)完成编译与环境配置后，在`JOREK-with-Solved-Tech/`运行：

```bash
tools/build-jorek.sh aug_spi
mkdir -p _work/runs
python3 tools/run_case.py aug_spi --output _work/runs/aug_spi
```

适配器采用L0排序和L2结构复用，块结构不变时更新系数并执行数值重分解。物理设置见[案例介绍](../../docs/CASES.zh-CN.md)，检查内容见[计算结果检查](../../docs/VALIDATION.zh-CN.md)。
