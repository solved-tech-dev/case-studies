# OpenCAEPoro-with-Solved-Tech

串行OpenCAEPoro通过外部SDK调用LinglongAMG和XianzhiKrylov。IMPEC将软件装配的标量压力方程交给LinglongAMG；FIM将全耦合BSR系统交给XianzhiKrylov，也可用LinglongAMG做CPR压力校正。求解结果写回模拟器，随后继续推进时间步。

| 目录 | 内容 |
|---|---|
| [overlay/](overlay/) | 相对于OpenCAEPoro源码根目录的新增和修改文件，含适配器、压力插件和CMake配置 |
| [examples/configs/](examples/configs/) | IMPEC、FIM和CPR的SDK参数，以及FASP配置 |
| [examples/spe10/](examples/spe10/) | SPE10算例说明、网格细化和时间窗设置 |
| [scripts/](scripts/) | 准备源码、构建、生成输入和运行单条路线 |
| [docs/](docs/) | [求解器接入与构建依赖](docs/integration.md) |

## 准备源码

以下命令在本案例目录执行。需要Git、CMake≥3.24、C/C++编译器、支持目标GPU的CUDA Toolkit≥13.1、Python≥3.11，以及OpenMP、BLAS、LAPACK、FASP、FASPCPR和两个CUDA SDK。测试所用SDK均为26.46。先按各SDK的说明在本机配置授权。

```bash
mkdir -p work
git init -q work/upstream
git -C work/upstream fetch --depth=1 https://github.com/OpenCAEPlus/OpenCAEPoro.git d832178b90a469c8ff5f6ba52c5868175deb7df5
bash scripts/prepare-source.sh work/upstream work/source
```

已有包含该提交的Git克隆也可直接作为脚本的第一个参数。脚本取出指定版本的源文件和官方SPE10输入，再把本案例的适配文件复制到新建的源码目录。

## 构建和运行

将下列相对路径替换为本机已安装依赖的位置。FASP和FASPCPR示例中使用含有`include/`和`lib/`的安装前缀。其他目录布局和编译选项见[接入与依赖](docs/integration.md)。

```bash
export LINGLONGAMG_DIR="$(cd ../sdk/LinglongAMG && pwd)"
export XIANZHIKRYLOV_DIR="$(cd ../sdk/XianzhiKrylov && pwd)"
export FASP_DIR="$(cd ../deps/fasp && pwd)"
export FASPCPR_DIR="$(cd ../deps/faspcpr && pwd)"
bash scripts/build.sh work/source work/build
```

下面以SPE10 r1连续模拟1天为例。每条路线使用独立的输出目录，运行日志在该目录的`run.log`。在集群上请在计算节点的资源分配中生成输入、编译和运行。

```bash
python3 scripts/prepare_spe10.py work/source/examples/spe10 work/inputs/fim --method FIM --factors 1 --steps 1
python3 scripts/prepare_spe10.py work/source/examples/spe10 work/inputs/impec --method IMPEC --factors 1 --steps 1
bash scripts/run-spe10.sh fim-cpr   work/inputs/fim/r1   work/runs/r1-fim-cpr
bash scripts/run-spe10.sh fim-ilu0  work/inputs/fim/r1   work/runs/r1-fim-ilu0
bash scripts/run-spe10.sh impec-amg work/inputs/impec/r1 work/runs/r1-impec
```

同一份FIM输入还可选`fim-fasp`运行FASP基线，或选`fim-fasp-pressure`只把FASP的压力校正交给LinglongAMG。各路线的变量和实际求解对象见[接入说明](docs/integration.md)。

## 来源与许可

公开上游采用OpenCAEPoro提交`d832178b90a469c8ff5f6ba52c5868175deb7df5`。适配器取自SPE10三路线连续模拟工程。原交付包声明的工作树基线是`ac1dabd881e01e2ded7df3905e888dc42802d6dd`；本案例按上述公开提交逐文件比对后整理覆盖文件。[OpenCAEPoro上游提交](https://github.com/OpenCAEPlus/OpenCAEPoro/tree/d832178b90a469c8ff5f6ba52c5868175deb7df5)

OpenCAEPoro文件保留上游[LGPL许可](LICENSE)。FASP压力桥中的FASPCPR派生文件保留[原许可](overlay/plugins/fasp_pressure/FASPCPR_LICENSE)。两个商业SDK以头文件和预编译动态库供外部调用，SDK及设备授权由使用者提供。
