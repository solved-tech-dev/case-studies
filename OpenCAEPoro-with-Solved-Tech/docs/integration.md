# 求解器接入

[LinearSystem.cpp](../overlay/src/LinearSystem.cpp)读取`OCP_LINEAR_SOLVER`并构造解法器对象。运行脚本会按下表设置变量，并检查输入数据卡的METHOD。

| 脚本路线 | METHOD | OCP_LINEAR_SOLVER | 压力阶段或配置 |
|---|---|---|---|
| impec-amg | IMPEC | linglongamg | OCP_LINGLONGAMG_CONFIG指定[标量求解配置](../examples/configs/linglongamg-impec.json) |
| fim-ilu0 | FIM | xianzhikrylov | OCP_XIANZHIKRYLOV_CONFIG指定[块ILU(0)配置](../examples/configs/spe10-ilu0.json) |
| fim-cpr | FIM | xianzhikrylov_cpr | OCP_XIANZHIKRYLOV_CONFIG指定[CPR配置](../examples/configs/spe10-cpr.json)，OCP_CPR_AMG_BACKEND=linglongamg |
| fim-fasp-pressure | FIM | fasp | OCP_FASP_PRESSURE_BACKEND=linglongamg，OCP_FASP_LINGLONGAMG_CONFIG指定压力配置 |
| fim-fasp | FIM | fasp | OCP_FASP_PRESSURE_BACKEND=fasp |

- [LinglongAMGSolver.cpp](../overlay/src/LinglongAMGSolver.cpp)将IMPEC压力矩阵整理为CSR，上传真实右端项和初始解，调用SDK执行setup与solve，并回写OCP解向量。
- [XianzhiKrylovSolver.cpp](../overlay/src/XianzhiKrylovSolver.cpp)将FIM全耦合系统整理为BSR，调用SDK执行数值准备、FGMRES和块ILU(0)。SPE10使用每块3×3的BSR矩阵。
- 联合路线通过[CPRDecoupling.cpp](../overlay/src/CPRDecoupling.cpp)解耦，再由[PressureCorrection.cu](../overlay/plugins/cpr_pressure/PressureCorrection.cu)提取压力系统并调用LinglongAMG的单次V-cycle。外层迭代和全系统块ILU(0)由XianzhiKrylov执行。
- 保留FASP外层的对照使用[LinglongPressure.cpp](../overlay/plugins/fasp_pressure/LinglongPressure.cpp)。该桥接层负责在FASPCPR和LinglongAMG之间传递矩阵、残差和压力校正。

## 构建依赖

构建脚本通过`LINGLONGAMG_DIR`查找`linglongamg.h`和`liblinglongamg.so`，通过`XIANZHIKRYLOV_DIR`下的CMake包查找XianzhiKrylov及其CPR插件接口。SDK须支持配置文件中的求解路线。FASPCPR开发文件须提供True-IMPES解耦接口；参考版本为FASP的`e6c3c0cc02e52b2e78436f95b8e8f90b4ef45547`和FASPCPR的`dd380de5e196f53a4482f9a1af3032ff5391fe58`。

可在构建脚本最后追加CMake参数。`FASP_INCLUDE_DIRS`、`FASP_LIBRARIES`、`FASPCPR_INCLUDE_DIRS`和`FASPCPR_LIBRARIES`可分别指定头文件目录和库文件。BLAS及LAPACK通过CMake发现。CUDA可用`CUDA_HOME`指定。GPU架构默认是A100的80，其他型号请通过`CUDA_ARCHITECTURES`指定SDK支持的目标架构。需要处理glibc与CUDA的rsqrt声明冲突时，可设`OCP_CUDA_GLIBC_WORKAROUND=1`。

脚本打开`OCP_USE_LINGLONGAMG`、`USE_XIANZHIKRYLOV`、`USE_FASPCPR`、`USE_OCP_CPR_PRESSURE_PLUGIN`和`OCP_FASP_LINGLONGAMG_BRIDGE`。构建产物为`main/testOpenCAEPoro`和`plugins/cpr_pressure/libxk_cpr_pressure_provider.so`。运行脚本将插件和SDK加入动态库搜索路径。自定义构建目录可通过`OCP_BUILD_DIR`传给运行脚本。

IMPEC的示例相对容差为1e-8。两种XianzhiKrylov路线使用FGMRES(30)，解耦CPR路线以解耦系统的残差作为外层停止依据，相对容差为1e-3。示例JSON将RAP构造方式留给SDK默认配置。
