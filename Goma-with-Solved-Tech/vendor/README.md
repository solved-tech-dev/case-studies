# 上游源码和算例来源

两个 Goma 源码包均从上游按提交获取，原始压缩包不打补丁。构建脚本在独立工作树应用补丁。轻量包可联网获取，完整包已含两个源码归档和三个模型的必需输入。

| 算例 | 源码版本 | 文件 |
| --- | --- | --- |
| 辊涂、电镀 | [Goma 7.9.0](https://github.com/goma/goma/tree/90474e778ecef04cc91974c103b88b24b138467c) | `goma-90474e77.tar.gz` |
| 薄膜流延 | [Goma 7.11.0 后的指定提交](https://github.com/goma/goma/tree/709cfe598581b40c538ca7ef0515bb43d49ec063) | `goma-709cfe59.tar.gz` |

薄膜流延使用包含膜厚方程的版本。电镀的雅可比项随版本变化，因而不把不同模型统一切换到同一版本。源码 SHA-256 固定在 `scripts/prepare-source.sh`，原始案例逐文件 SHA-256 固定在三个 `cases/*/model.json`。

GUTS 输入固定到 [f16bca7b](https://github.com/goma/guts/tree/f16bca7bec3791dc838db5858e19b282ac2a0358/problems)。可将已有 GUTS 仓库的 `problems` 目录传给 `GUTS_PROBLEMS`，或将原始文件放入 `vendor/problems/<上游案例名>/`。缺少的输入由 `cases/prepare.py` 逐个下载并校验。不要在此处编辑上游输入，脚本仅在运行副本中修改求解入口及网格。

原始模型的必要初值包括辊涂的 `contin.dat` 与薄膜流延的 `mesh.exoII`。它们用于建立初态。未打包上游参考解、仿真输出、性能日志或已装配的大矩阵。
