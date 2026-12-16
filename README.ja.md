# パネルデータファミリー

[jamovi](https://www.jamovi.org) 向けのパネルデータ計量経済学です。パネル構造と変動、プール OLS、固定効果（単位および二元）、変量効果（Swamy-Arora と Wallace-Hussain）、仕様検定、3 つの推定量の比較を含みます。

分析（メニュー *Panel*）：パネル構造と変動、プール OLS、固定効果、変量効果、仕様検定、推定量の比較。

ドキュメント：[English](docs/en/README.md) · [日本語](docs/ja/README.md) · [中文](README.zh.md)

サンプルデータ：Data Library（*Panel Data Family*）の 2 つのシミュレーションパネル。`dev/make_data.R` で生成しています。

## テスト

- `Rscript tests/testthat.R`：`plm`、`sandwich`、`lm` との参照テスト（`plm` と `sandwich` が必要）。
- `Rscript tests/smoke.R`：jamovi の環境（base R と jmvcore）で、全分析をサンプルデータと境界ケースに対して実行。
- `tests/ui_checklist.md`：jamovi での手動確認。

## 開発メモ

エンジンは base R のみを使います。設計と実装の記録は [DESIGN.md](DESIGN.md) にあります。
