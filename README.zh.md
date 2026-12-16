# 面板数据系列

[jamovi](https://www.jamovi.org) 的面板数据计量经济学模块：面板结构与变异、混合 OLS、固定效应（单位及双向）、随机效应（Swamy-Arora 与 Wallace-Hussain）、设定检验，以及三种估计量的比较。

分析（菜单 *Panel*）：面板结构与变异、混合 OLS、固定效应、随机效应、设定检验、估计量比较。

文档：[English](docs/en/README.md) · [日本語](docs/ja/README.md) · [中文](docs/zh/README.md)

样本数据：Data Library（*Panel Data Family*）中的两个模拟面板，由 `dev/make_data.R` 生成。

## 测试

- `Rscript tests/testthat.R`：与 `plm`、`sandwich`、`lm` 的参照测试（需要 `plm` 和 `sandwich`）。
- `Rscript tests/smoke.R`：在 jamovi 提供的环境（base R 与 jmvcore）中，对样本数据和边界情况运行全部分析。
- `tests/ui_checklist.md`：在 jamovi 中的手动检查。

## 开发说明

引擎只使用 base R。设计与实施记录见 [DESIGN.md](DESIGN.md)。
