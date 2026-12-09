# 来源与许可

Code_Aster 17.5.0 及其验证案例由 EDF R&D 和上游贡献者开发。完整包中的源码来自提交 `5d2a06d2a4afe589468f96617080e7aabac3e4f2`，保留原版权和各文件许可。官方归档 SHA-256 为 `6d98ebec17620632c94a59d8dec1bdef09826e71001bb4e3a817775b893919e1`。[上游源码](https://gitlab.com/codeaster/src/-/tree/5d2a06d2a4afe589468f96617080e7aabac3e4f2)

`cases/sslp01a/` 和 `cases/sslp02a-wide/` 分别改编自上游 `astest/sslp01a.comm` 和 `astest/sslp02a.comm`，随附的基础网格直接取自对应上游案例。修改涵盖网格细化、圆孔板几何、求解器接入、场输出及参考解校验。案例和适配代码采用 GPL-3.0-or-later，详见根目录 LICENSE。复用自 deal.II 适配包的 `adapter/pangulu_worker.cc` 保留 LGPL-2.1-or-later 声明，许可副本位于 `licenses/LGPL-2.1.txt`。

PanguLU 是单独分发的 SDK，运行需要与版本和硬件匹配的授权。[解得科技](https://solved-tech.com)
