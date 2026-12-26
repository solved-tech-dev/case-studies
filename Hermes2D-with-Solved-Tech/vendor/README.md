# 上游源码

[prepare.sh](../scripts/prepare.sh) 优先读取本目录的 `hermes2d-b8c01ee.tar.gz`。若文件不存在，则从 [固定提交的 GitHub 归档](https://codeload.github.com/hpfem/hermes2d/tar.gz/b8c01ee64bb1c231e4cb7f7c9f3c39ea8549cc29) 下载。两种方式均按 [SHA256SUMS](SHA256SUMS) 校验，再解压到构建目录并应用 [兼容补丁](../adapter/compiler.patch)。

构建会复用已准备好的 `build/hermes2d`。修改补丁后，先将原来的 `build` 目录改名备份，再重新构建。
