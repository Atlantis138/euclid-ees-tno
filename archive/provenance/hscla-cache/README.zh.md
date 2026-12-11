# P1-574 HSCLA 科学图像缓存

用于在另一台机器复算 Euclid EES 项目的 Subaru/HSC 分析。保存 HSCLA 下载的 FITS 裁片和对应的逐帧 JSON，也保存用于重测的 HSC 裁片。仓库通过 Git 传输，每个分卷最多 40 MiB。完整缓存包括 2020 年的所有已成功获取裁片、2019 年裁片、已知天体对照、档案原始回包及独立验证阶段的 HSC 输入。

## 在 Claude Code 云环境使用

给 Claude GitHub App 授权访问这个私有仓库，然后在 Claude Code 中选中该仓库并启动会话。使用 Python 3.11+ 和 `zstd`。在仓库根目录执行以下命令可只恢复 2020 年 10 月 14 日的 25 张缓存 FITS。

```sh
python3 restore.py --archive oct14-only --out /tmp/p1574-data
```

输出位于 `/tmp/p1574-data/p1574holdout/oct14-only/core03/`。需要四夜的 `core03` 数据时执行：

```sh
python3 restore.py --archive warps-core03 --out /tmp/p1574-data
```

四夜数据位于 `/tmp/p1574-data/p1574/warps/core03/`。需要全部数据时去掉 `--archive`。用 `--list` 查看分组，用 `--verify-only` 检查数据而无需写出 FITS。恢复程序会在解压时检查逐文件 SHA-256。 `manifest.json` 记录文件、大小和校验和，`SHA256SUMS` 另列 Git 分卷的校验和。

图像使用由 Subaru Telescope 运营的 Hyper Suprime-Cam Legacy Archive。科学出处、管线及致谢见项目报告和档案说明。 [复算说明](https://atlantis138.github.io/my-pages/euclid-ees/subaru/validation/REPRODUCE.md) · [HSCLA 致谢要求](https://hscla.mtk.nao.ac.jp/doc/acknowledgement-hscla2020/)
