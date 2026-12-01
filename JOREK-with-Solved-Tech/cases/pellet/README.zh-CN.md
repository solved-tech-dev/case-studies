# 弹丸注入

[English](README.md) | [简体中文](README.zh-CN.md)

ASDEX Upgrade实际边界内带平行流的约化MHD模型（model 303），向等离子体注入冷冻燃料弹丸。图为第1步后的密度与n = 1密度扰动。

![弹丸注入](field.png)

## 模型参数

| 项目 | 数值 |
|---|---|
| 模型 | 303 |
| 位形 | ASDEX Upgrade |
| 极向网格 | 85 × 136 |
| 环向谐波 | n = 0, 1 |
| 块1阶数／非零元 | 123,858 / 30,781,310 |
| 块2阶数／非零元 | 247,716 / 123,125,240 |
| 时间步 | 5 |
| MPI进程 | 2 |
| GMRES迭代数 | 3, 13, 13, 5, 6 |
| PanguLU调用（完整／重分解） | 2 / 2 |

## 文件说明

- [JOREK输入](input/input)：从标准输入读入的namelist。
- [起始状态](input/start.h5)：加密网格上的平衡态，运行时复制为`jorek_restart.h5`。
- [案例文件](case.json)：编译期配置、文件哈希、解法器设置与参考值。
- 来源：JOREK回归测试[pellet_303_aug](https://github.com/iterorganization/JOREK/tree/eaf299a66774dc6af66a86c9fad6b369cc43a459/reg_tests/testcases/pellet_303_aug)。

## 运行

按[构建说明](../../docs/BUILD-AND-RUN.zh-CN.md)完成编译与环境配置后，在`JOREK-with-Solved-Tech/`运行：

```bash
tools/build-jorek.sh pellet
mkdir -p _work/runs
python3 tools/run_case.py pellet --output _work/runs/pellet
```

适配器采用L0排序和L2结构复用，块结构不变时更新系数并执行数值重分解。物理设置见[案例介绍](../../docs/CASES.zh-CN.md)，检查内容见[计算结果检查](../../docs/VALIDATION.zh-CN.md)。
