# 计算结果检查

[English](VALIDATION.md) | [简体中文](VALIDATION.zh-CN.md) · [首页](../README.zh-CN.md)

`tools/run_case.py`在JOREK退出后检查本次运行，并写出`validation.json`。检查使用本次的`application.log`和`cases/<case>/case.json`中的参考值；`tools/validate.py`可对已有运行目录执行同样的检查。

应用会输出运行时间作为诊断信息。时间数值不作为正确性条件，检查工具不评判运行时间。

## 运行检查

| 检查项 | 条件 |
|---|---|
| 输入文件 | `cases/<case>/input/`中每个文件的SHA-256与`case.json`一致 |
| 完成步数 | `time step`记录数等于参考值 |
| GMRES迭代数 | 每步`Number of iterations`与参考值相差不超过1 |
| 预条件块 | `full factor n=… nnz=…`记录的块规模集合等于参考值 |
| PanguLU调用 | 完整分解与重分解次数等于参考值 |

| 案例 | 步数 | 每步GMRES迭代数 | PanguLU调用（完整／重分解） |
|---|---:|---|---|
| pellet | 5 | 3, 13, 13, 5, 6 | 2 / 2 |
| aug_spi | 5 | 2, 5, 6, 6, 6 | 2 / 0 |
| rmp | 3 | 1, 1, 2 | 2 / 4 |
| tear | 5 | 2, 3, 3, 3, 3 | 2 / 0 |

## 与MUMPS的关系

无论由哪个解法器分解预条件子，外层GMRES都收敛到JOREK设定的容限，因此迭代数反映预条件子的质量。同样的输入用MUMPS时，迭代数为3, 13, 13, 5, 6（pellet）、1, 5, 6, 6, 6（aug_spi）、1, 1, 2（rmp）和1, 3, 3, 3, 3（tear）：18步中16步相同，aug_spi和tear的第1步多1次。允许相差1次的容限覆盖了这一差别以及不同运行之间的浮点波动。

## 输出文件

在运行目录中查看`application-exit.json`、`validation.json`和`application.log`。排查失败时保留应用日志及JOREK输出文件。命令见[构建与运行](BUILD-AND-RUN.zh-CN.md)，求解数据流见[接入原理](INTEGRATION.zh-CN.md)。
