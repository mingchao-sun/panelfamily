# panelfamily：jamovi 中的面板数据计量经济学

用于面板数据的 jamovi 模块：面板结构与变异、混合 OLS、固定效应（单位及双向）、随机效应、设定检验，以及三种估计量的比较。估计量完全用 base R 编写。英文说明：[README.md](README.md)。日文摘要：[README.ja.md](README.ja.md)。

## 分析（jamovi 菜单：Panel）

| 分析 | 功能 |
|---|---|
| **面板结构与变异** | 单位数、期数、平衡性、缺口、单期单位，组间与组内标准差，转移矩阵 |
| **混合 OLS** | 混合回归，可选经典、HC0–HC3、单位、时间或双向聚类稳健标准误；可选时间虚拟变量；权重 |
| **固定效应** | 单位或双向效应的组内估计；组内、组间与总体 R²；相对混合 OLS 的 F 检验 |
| **随机效应** | Swamy-Arora 或 Wallace-Hussain 方差分量；θ；GLS 估计及标准误 |
| **设定检验** | Breusch-Pagan LM 与 Honda 检验（单位、时间或双向）、分组异方差（修正 Wald）、Wooldridge 序列相关（两种形式）、Hausman，以及 Mundlak 稳健 Hausman 检验 |
| **估计量比较** | 混合 OLS、固定效应与随机效应并列比较，附森林图 |

带样本数据、预期结果和方法说明的文档：[docs/zh/](docs/zh/README.md)（[English](docs/en/README.md)，[日本語](docs/ja/README.md)）。

## 安装

- **侧载**：在 jamovi 中打开模块按钮（右上角）、*Sideload*，选择 `.jmo` 文件。`.jmo` 只适用于构建时的操作系统、处理器类型和 jamovi 版本。
- **从源码安装**（需要 R 和 `jmvtools`；请按你的 jamovi 文件夹修改路径）：

```r
jmvtools::install(home = "C:/Program Files/jamovi 28.17.0.0")
```

## 在 R 中使用

每个分析也是一个 R 函数，例如

```r
panelfamily::ptests(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
```

## 数据格式

长格式，每个单位、每期一行。单位和时间列标识每个观测，同一单位-期别组合不能重复。样本数据可在 jamovi 的 *Open > Data Library > Panel Data Family* 中找到，也在 `data/` 中：

- `sim_panel.csv`：平衡面板，60 个单位 × 12 期（模拟）。
- `sim_panel_unbalanced.csv`：非平衡面板，604 个观测，含一个单期单位（模拟）。

模拟数据由模块的开发脚本生成。变量 `x1` 与单位效应相关，因此混合 OLS 和随机效应与固定效应的结果不同。

## 验证

- `tests/testthat/` 将估计量与 `plm`、`sandwich` 和 `lm` 比较（`Rscript tests/testthat.R`；缺少相应包时跳过比较）。
- `tests/smoke.R` 在 jamovi 提供的环境中，对样本数据和边界情况运行全部分析。
- Stata 19 的核对是手动完成的，涵盖混合 OLS（未加权、加权、聚类）、固定效应与随机效应、Breusch-Pagan LM、Hausman 检验、`xttest3` 和 Wooldridge 检验；这些核对结果不包含在本仓库中。
- `tests/ui_checklist.md`：在 jamovi 中的手动检查。

## 已知限制

- 双向固定效应不支持权重。
- 按时间聚类或双向聚类的标准误尚未与独立实现比较。
- 当协方差差不是正定时，Hausman 统计量取绝对值报告。请谨慎解读，并以 Mundlak 检验为准。
- 每个单位期数很少时，分组异方差检验即使在同方差误差下也会过度拒绝。
- Wooldridge 一阶差分形式遵循 Stata 的 `xtserial`；SSC 上没有该命令，因此用 Drukker（2003）发表的例子以及 Stata 计算结果进行核对。
- 本版本未包含：动态面板 GMM（Arellano-Bond、Blundell-Bond）、面板工具变量、面板单位根检验、Driscoll-Kraay 标准误。

## 许可

GPL-3，见 `DESCRIPTION`；第三方代码和数据见 `NOTICE.md`。问题反馈：https://github.com/mingchao-sun/panelfamily/issues
