# 来源与许可

- Elmer 源码来自 ElmerCSC/elmerfem，锁定提交记录在 `upstream.lock.json`。修改文件和补丁上下文保留上游版权及许可；`fem/src` 相关文件的 LGPL 声明仍位于原文件头。随包保留上游 `LICENSE.md` 与 LGPL 2.1 正文。
- 静电场配置和原始几何来自 Elmer 官方命令行教程 `Electrostatics`；A010 配置和矩形几何来自官方 Elmer/Ice `ISMIP-HOM/A010`；双球配置与单独获取的原始网格来自官方 GUI 教程 `CapacitanceOfTwoBalls`。发布配置包含服务器实验使用的加密、停止参数、输出控制和后端选择。
- 适配层和观测组件取自服务器最新算例源码；文件身份见 `source-manifest.json`。`scripts/` 为配套的源码准备、构建和运行工具。
- XianzhiKrylov、可选的 LinglongAMG SDK、动态库和设备授权通过各自交付渠道提供，本包不包含这些交付物。SDK 的使用遵循其自身许可。
