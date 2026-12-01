# JOREK + PanguLU

[English](README.md) | [简体中文](README.zh-CN.md)

使用PanguLU运行四个JOREK非线性MHD案例：**弹丸注入、散裂弹丸注入、共振磁扰动和撕裂模**。

本项目在JOREK隐式时间推进的预条件子处接入PanguLU。JOREK负责有限元离散、矩阵组装、外层GMRES迭代、平衡态求解和结果输出；适配器将预条件子中按环向谐波划分的各个块交给PanguLU分解，再将各块的解返回GMRES。

PanguLU是解得科技的解法器产品。如需购买PanguLU并获取许可证，请访问[解得科技官网](https://solved-tech.com/)。PanguLU SDK和许可证需单独安装配置。

解得科技编写的适配器、项目工具和文档采用[AGPL-3.0-only](LICENSE)。JOREK及由其回归测试派生的案例保留各自版权和许可，见[许可说明](LICENSE-NOTICE.zh-CN.md)。

## 文档导航

- [构建与运行](docs/BUILD-AND-RUN.zh-CN.md)：环境依赖、编译和案例运行命令。
- [接入原理](docs/INTEGRATION.zh-CN.md)：求解入口、数据流与结构复用。
- [案例介绍](docs/CASES.zh-CN.md)：物理模型与预条件块规模。
- [计算结果检查](docs/VALIDATION.zh-CN.md)：参考值与运行检查。
- [性能对比复现](docs/BENCHMARK.zh-CN.md)：原始数据、一键重跑与画图。
- [上游来源](provenance/README.zh-CN.md)：JOREK版本与案例来源。
- [许可说明](LICENSE-NOTICE.zh-CN.md)。

## 目录结构

```text
adapter/                JOREK与PanguLU之间的Fortran模块和C适配器
patches/                JOREK构建文件与求解模块的补丁
cases/<case>/input/     JOREK输入、起始状态和数据文件
cases/<case>/case.json  编译配置、文件哈希和参考值
provenance/             JOREK版本与案例来源
licenses/               JOREK许可证文本
tools/                  构建、运行和检查工具
benchmark/              性能对比：基线驱动、测量作业、原始数据、汇总与画图
docs/                   中英文使用文档
```

## 快速开始

从`case-studies`仓库根目录进入`JOREK-with-Solved-Tech/`，按[构建说明](docs/BUILD-AND-RUN.zh-CN.md)完成编译和运行环境配置后，运行：

```bash
mkdir -p _work/runs
python3 tools/run_case.py pellet --output _work/runs/pellet
```

将`pellet`替换为`aug_spi`、`rmp`或`tear`即可运行其他案例。日志、JOREK输出和检查结果写入指定输出目录。

性能对比可以直接由仓库中的原始日志重算并画图（`benchmark/plot.sh`），也可以在有PanguLU授权的环境中一键重跑（`benchmark/run.sh`），见[性能对比复现](docs/BENCHMARK.zh-CN.md)。

## 支持配置

案例在Linux环境中使用两个MPI进程共享一块NVIDIA GPU，每个进程负责一个环向谐波族、使用8个OpenMP线程，求解实数双精度系统。适配器使用PanguLU 26.48、CUDA 13，排序设置为L0，结构复用级别为L2。块的稀疏结构不变时，适配器在GPU上刷新系数并执行数值重分解。启动时的平衡态求解仍使用MUMPS。

四个案例包括ASDEX Upgrade、JET和圆截面位形下带平行流的约化MHD模型（model 303），以及含中性粒子、离子与电子分温的模型（model 600）。各模型的物理设置见案例介绍。
