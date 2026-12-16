# panelfamily：jamovi のパネルデータ計量経済学

パネルデータ用の jamovi モジュールです。パネル構造と変動、プール OLS、固定効果（単位および二元）、変量効果、仕様検定、3 つの推定量の比較を含みます。推定量はすべて base R で書かれています。英語版：[README.md](README.md)。中国語の概要：[README.zh.md](README.zh.md)。

## 分析（jamovi のメニュー：Panel）

| 分析 | 内容 |
|---|---|
| **パネル構造と変動** | 単位数、期間数、バランス、欠測、単一期間の単位、群間と群内の標準偏差、遷移行列 |
| **プール OLS** | 古典的、HC0–HC3、単位・時点・二元のクラスター頑健標準誤差による回帰。時点ダミーの追加、重み付け |
| **固定効果** | 単位効果または二元効果の組内推定。組内・組間・全体の R²。プール OLS に対する F 検定 |
| **変量効果** | Swamy-Arora または Wallace-Hussain の分散成分。θ。GLS 推定値と標準誤差 |
| **仕様検定** | Breusch-Pagan LM と Honda 検定（単位、時点、二元）、群別の不均一分散（修正 Wald）、Wooldridge の系列相関（2 形式）、Hausman 検定、Mundlak 頑健 Hausman 検定 |
| **推定量の比較** | プール OLS、固定効果、変量効果を並べて比較。フォレストプロット付き |

サンプルデータ、期待される結果、手法の説明を含むドキュメント：[docs/ja/](docs/ja/README.md)（[English](docs/en/README.md)、[中文](docs/zh/README.md)）。

## インストール

- **サイドロード**：jamovi の右上のモジュールボタン、*Sideload* の順に開き、`.jmo` ファイルを選びます。`.jmo` は作成時の OS、プロセッサの種類、jamovi のバージョンでのみ動作します。
- **ソースからのインストール**（R と `jmvtools` が必要。jamovi のフォルダに合わせてパスを変更してください）：

```r
jmvtools::install(home = "C:/Program Files/jamovi 28.17.0.0")
```

## R からの利用

各分析は R の関数としても使えます。例：

```r
panelfamily::ptests(data = d, unit = "firm", time = "year", dep = "y", covs = c("x1", "x2"))
```

## データの形式

ロング形式で、単位と期間ごとに 1 行です。単位と時点の列で各観測を識別し、同じ単位・期間の組が重複しないようにしてください。サンプルデータは jamovi の *Open > Data Library > Panel Data Family* にあり、`data/` にもあります。

- `sim_panel.csv`：バランスしたパネル、60 単位 × 12 期間（シミュレーション）。
- `sim_panel_unbalanced.csv`：アンバランスなパネル、604 観測、単一期間の単位を 1 つ含む（シミュレーション）。

シミュレーションデータはモジュールの開発スクリプトで生成しました。変数 `x1` は単位効果と相関しているため、プール OLS と変量効果の結果は固定効果と異なります。

## 検証

- `tests/testthat/`：推定量を `plm`、`sandwich`、`lm` と比較します（`Rscript tests/testthat.R`。対応するパッケージがない場合は比較をスキップします）。
- `tests/smoke.R`：jamovi が提供する環境で、全分析をサンプルデータと境界ケースに対して実行します。
- Stata 19 との照合は手作業で行い、プール OLS（重みなし、重み付き、クラスター）、固定効果と変量効果、Breusch-Pagan LM、Hausman 検定、`xttest3`、Wooldridge 検定を対象にしました。結果はこのリポジトリには含めていません。
- `tests/ui_checklist.md`：jamovi での手動確認。

## 既知の制限

- 二元固定効果は重みに対応していません。
- 時点や二元でクラスター化した標準誤差は、独立した実装とはまだ比較していません。
- 共分散の差が正定値でない場合、Hausman 統計量は絶対値で報告します。解釈には注意し、Mundlak 検定を重視してください。
- 単位ごとの期間数が少ない場合、群別の不均一分散検定は等分散の誤差の下でも過剰に棄却します。
- Wooldridge の一階差分形式は Stata の `xtserial` に従っています。`xtserial` は SSC にないため、Drukker（2003）の公表例と Stata の計算で確認しました。
- 本版に含まれないもの：動学パネル GMM（Arellano-Bond、Blundell-Bond）、パネル操作変数法、パネル単位根検定、Driscoll-Kraay 標準誤差。

## ライセンス

GPL-3（`DESCRIPTION` に記載）。サードパーティのコードとデータは `NOTICE.md` を参照してください。不具合報告：https://github.com/mingchao-sun/panelfamily/issues
