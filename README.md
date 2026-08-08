# bayesian-spatial-models

PyMCによるベイズ空間統計(疾病マッピング)の実装リポジトリ。エリアデータ(行政区画などの隣接構造を持つデータ)に対する空間ベイズモデルの定番であるICAR・BYM・BYM2を、スコットランド口唇癌データ(Besag, York & Mollié 1991の原論文データ)を題材に段階的に実装した。

姉妹プロジェクト`bayesian-epidemiological-models`のSIS/SIRSモデルで確立した「非識別性の発見 → 再パラメータ化による解消」という診断ストーリーを、時間発展モデルではなく空間モデルの文脈で再現することが本プロジェクトの狙い。

---

## Overview

空間ベイズモデルが他のベイズモデルと一線を画す点は、依存構造を「隣接グラフの精度行列」で明示的に定義することにある。ICAR(Intrinsic Conditional Autoregressive)事前分布は、隣接地区同士の差の二乗和にペナルティをかけることで空間相関を表現するが、この精度行列は本質的に特異(singular)であり、通常の階層モデルには出てこない技術的な手当て(sum-to-zero制約、一般化逆行列)が必要になる。

BYM(Besag-York-Mollié 1991)モデルは、この空間構造項(φ)に加えて地区固有の非構造的なばらつき(θ)を導入するが、両者の分散パラメータ$\sigma_\theta$・$\sigma_\phi$は事後分布上で分離しにくい(非識別性)という教科書的な問題を抱える。BYM2(Riebler et al. 2016)は、これを「全体スケール$\sigma$」と「空間分散の割合$\rho$」への再パラメータ化によって解消する。本プロジェクトでは、この非識別性とその解消を実データ上で再現し、定量的に実証した。

---

## データ

* **出典**: [`stan-dev/example-models`](https://github.com/stan-dev/example-models)(Mitzi Morris, "Spatial Models in Stan")の`scotland_data.R`。原データは Clayton & Kaldor (1987) / Besag, York & Mollié (1991)。
* **対象**: スコットランド56地区(1975-1996年当時の行政区)、1975-1980年の口唇癌罹患。
* **変数**: 観測件数`y`、期待件数`E`(標準化死亡比のオフセット)、共変量`x`(農林水産業従事者比率、紫外線曝露の代理変数)、隣接リスト(56地区・132エッジ、次数は最小1〜最大11)。
* 旧56地区は1996年の行政区再編で廃止されており、対応するポリゴン境界データの入手性が不確実なため、空間可視化は隣接グラフのノードレイアウト(`networkx`)で代替した。
* `data/scotland_lip_cancer.csv`(地区別データ)と`data/scotland_adjacency.csv`(隣接エッジリスト)に変換済み。

---

## モデルと結果

| モデル | 構造 | 主要パラメータ(事後平均) | 非識別性の指標 |
|---|---|---|---|
| **ICAR** | 空間構造項φのみ | $\sigma_\phi \approx 0.70$ | — |
| **BYM** | θ(非構造)+φ(空間)を別々の分散でモデル化 | $\sigma_\theta \approx 0.11$, $\sigma_\phi \approx 0.66$ | corr($\sigma_\theta$,$\sigma_\phi$) = **-0.31**、$\sigma_\theta$のr_hat=1.14(悪化) |
| **BYM2** | $\sigma\cdot(\sqrt{1-\rho}\,\theta^*+\sqrt{\rho/\text{scale}}\,\phi^*)$に再パラメータ化 | $\sigma \approx 0.49$, $\rho \approx 0.81$ | corr($\sigma$,$\rho$) = **0.08**、全パラメータr_hat=1.00 |

いずれも divergence = 0。3モデルとも `beta0 ≈ 0.10`, `beta1 ≈ 0.22〜0.24`(標準化した`x`の係数)で安定。

### 1. BYMの非識別性(θ/φの分離が決まりにくい)

$\sigma_\theta$と$\sigma_\phi$の事後ペアプロットは緩やかな負の相関(-0.31)を示し、θ単体・φ単体のESSの中央値(θ: 1486、φ: 7011)は、その合成量θ+φ(ESS中央値 8113)より明確に低い。特にθのESSは最小217まで落ち込み、`sigma_theta`のr_hatも1.14と収束の目安(1.01)を超える。これは「θとφの内訳は決まりにくいが、両者の合計は比較的よく決まる」という、BYMモデルの教科書的な非識別性(posterior geometry上のridge)を、視覚(ペアプロット)と定量(ESS)の両面から実証している。

![BYM 非識別性ペアプロット](img/bym_nonidentifiability_pairplot.png)
![BYM ESS比較](img/bym_ess_comparison.png)

### 2. BYM2による解消

同じ量を$\sigma\cdot(\sqrt{1-\rho}\,\theta^*+\sqrt{\rho/\text{scale}}\,\phi^*)$に再パラメータ化すると、$\sigma$と$\rho$の事後相関は0.08まで縮小し、全パラメータのr_hatが1.00に改善する。$\rho$の事後平均0.81は、このデータの空間変動の大部分が「非構造的なノイズ」ではなく「隣接地区間の空間相関」で説明されることを示す。

![BYM2 ペアプロット](img/bym2_identifiability_pairplot.png)

### 3. モデル比較(LOO-CV)

`az.compare`によるLOO-CVでは、3モデルの`elpd_diff`はいずれも標準誤差(dse)の範囲内に収まり、予測性能は統計的に区別できない(ICARが最下位でelpd_diff≈-1.0、dse≈0.7)。つまりBYM2の価値は予測精度の向上ではなく、**分散成分(非構造 vs 空間構造)を安定して分離推定できるという推論の健全性**にある、というのがこのデータセットにおける結論である。

![モデル比較](img/model_comparison_loo.png)

地区別の事後予測チェック(SMR最大の地区、隣接数最小の地区、期待件数最大の地区)でも、ICARとBYM2の予測分布はほぼ重なっており、実測値はいずれも分布の中心付近に収まる。

![地区別事後予測チェック](img/per_district_posterior_predictive.png)

### 4. 空間可視化

生のSMR(標準化死亡比)は地区ごとに独立でノイズが大きいが、BYM2の事後平均相対リスクは隣接地区間で空間的に平滑化されている。

![SMR vs BYM2相対リスク](img/smr_vs_bym2_relative_risk.png)

---

## 技術的な発見

* **`pm.ICAR`は前向きサンプリング不可**: `pm.ICAR`は`logp`のみを実装し`random()`を持たないため、`pm.sample_prior_predictive()`が`NotImplementedError: Cannot sample from ICAR prior`で失敗する。同じ理由で`pm.model_to_graphviz`(プレートサイズを決定するため変数を実際に評価しようとする)も失敗するため、本プロジェクトではモデル構造図を省略した。
* **ICARの閉形式共分散による回避**: `pm.ICAR`のドキュメントに記載された対数密度を整理すると、これは精度行列 $Q/\sigma^2 + J/(0.001N)^2$ ($Q$=グラフラプラシアン、$J$=全要素1の行列)を持つ多変量正規分布と厳密に等価であることが分かる。この閉形式の共分散行列を使い、`pm.ICAR`の`logp`と数値的に完全一致することを検証した上で、prior predictive checkを実装した。
* **BYM2スケーリング係数の自前計算**: 参照実装(Stan公式ケーススタディ)の値をそのまま使わず、Riebler et al. (2016)のオリジナル定義通りグラフラプラシアンの一般化逆行列(Moore-Penrose逆行列)から計算した(`scaling_factor ≈ 0.4853`)。アルゴリズムはStanケーススタディの`nb_data_funs.R`(`get_scaling_factor`)と同一。
* **事前分布のデータ駆動決定**: 参照実装の`beta0~N(0,5)`等をそのまま使うと、prior predictive checkでシミュレーションされる観測件数が実測(合計536件)の数百倍のオーダーに暴走する。このデータの実際のスケール(`E`・`x`の範囲)から`beta0~N(0,0.3)`程度まで事前分布を引き締めることで、prior predictive checkの分布が現実的な範囲に収まることを確認した。

---

## リポジトリ構成

```
data/         スコットランド口唇癌データ(CSV)・隣接エッジリスト
notebooks/    bym_evolution.ipynb (ICAR→BYM→BYM2を1本にまとめたnotebook)
img/          prior/posterior predictive check・診断・比較・可視化の図
```

## 実行方法

```
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
jupyter lab notebooks/bym_evolution.ipynb
```
