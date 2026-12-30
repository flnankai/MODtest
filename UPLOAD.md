# 安装与上传

建议仓库名为 `MODtest`。将解压后的目录内容整体上传，确保 GitHub 仓库首页可以直接看到 `DESCRIPTION`、`NAMESPACE`、`R/`、`man/` 和 `inst/`。用 Git 提交时请一并保留隐藏的配置文件。论文合订包、原始工作簿和审稿材料不属于仓库。

在解压目录中打开终端。以下命令将源码安装到项目内的独立目录，并在合成数据上运行示例。

```sh
Rscript scripts/install_and_reproduce.R demo
```

已经安装到常规 R 库时，可以直接运行下列命令。输出路径必须尚不存在。

```sh
Rscript scripts/reproduce.R demo
Rscript scripts/reproduce.R grids outputs/designs
Rscript scripts/reproduce.R export outputs/replication
```

生成设计表和导出复现文件都不会重新计算整篇论文的结果。完整模拟和实证的命令见 [REPLICATION.md](REPLICATION.md)。使用独立目录安装时，把各个命令中的 `reproduce.R` 替换成 `install_and_reproduce.R` 即可。

作者保留软件版权，并以 [GPL-3](LICENSE) 许可发布。第三方材料和[数据](DATA_SOURCES.md)沿用原有条款。代码包含作者身份，不用于双盲审稿。
