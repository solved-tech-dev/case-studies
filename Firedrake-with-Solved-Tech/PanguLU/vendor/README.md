# Firedrake 上游源码

版本为 [2025.10.4](https://pypi.org/project/firedrake/2025.10.4/)，对应 [Git 提交](https://github.com/firedrakeproject/firedrake/commit/3aea713389e0bf82f34cfe20cba8f208c074698c)。完整包保留 PyPI 发布的原始源码归档 `firedrake-2025.10.4.tar.gz`。校验值见 [SHA256SUMS](SHA256SUMS)。

在 PanguLU 目录运行 `./scripts/prepare.sh`，有本地归档时直接校验，缺失时通过 curl 从 PyPI 文件服务下载并校验。解压到 `build/firedrake-2025.10.4`，已存在的目录保持原样。脚本使用 Bash、GNU coreutils、tar 和 gzip。使用已安装的相同版本时可以跳过此步骤。
