# bayesian-spatial-models

PyMCによるベイズ空間統計の実装リポジトリ。エリアデータ(行政区画などの隣接構造を持つデータ)に対する空間ベイズモデルの定番であるICAR・BYM・BYM2、その時間発展拡張である空間時系列BYM(Knorr-Held型space-time interaction)、そして連続空間上のイベントを扱う空間点過程(LGCP)までを、3つの実データを題材に段階的に実装した。

姉妹プロジェクト`bayesian-epidemiological-models`のSIS/SIRSモデルで確立した「非識別性の発見 → 再パラメータ化による解消」という診断ストーリーを、時間発展モデルではなく空間モデルの文脈で再現することが本プロジェクトの狙い。

## 目次

- [Part 1: BYM2(スコットランド口唇癌データ)](#part-1-bym2スコットランド口唇癌データ)
- [Part 2: 空間時系列BYM(オハイオ州COVID-19)](#part-2-空間時系列bymオハイオ州covid-19)
- [Part 3: 空間点過程LGCP(能登半島地震)](#part-3-空間点過程lgcp能登半島地震)
- [リポジトリ構成・実行方法](#リポジトリ構成)

---

## Overview

空間ベイズモデルが他のベイズモデルと一線を画す点は、依存構造を「隣接グラフの精度行列」や「連続空間上のガウス過程」で明示的に定義することにある。ICAR(Intrinsic Conditional Autoregressive)事前分布は、隣接地区同士の差の二乗和にペナルティをかけることで空間相関を表現するが、この精度行列は本質的に特異(singular)であり、通常の階層モデルには出てこない技術的な手当て(sum-to-zero制約、一般化逆行列)が必要になる。

BYM(Besag-York-Mollié 1991)モデルは、この空間構造項(φ)に加えて地区固有の非構造的なばらつき(θ)を導入するが、両者の分散パラメータ$\sigma_\theta$・$\sigma_\phi$は事後分布上で分離しにくい(非識別性)という教科書的な問題を抱える。BYM2(Riebler et al. 2016)は、これを「全体スケール$\sigma$」と「空間分散の割合$\rho$」への再パラメータ化によって解消する(Part 1)。

この枠組みを時間方向に拡張したのがKnorr-Held (2000)の空間時系列BYMで、空間×時間の交互作用をどこまで構造化するかによってType I〜IVに分かれる(Part 2)。一方、隣接グラフを持たない連続空間上のイベント(地震の震源など)には、ガウス過程で強度場を表現するLog-Gaussian Cox Process(LGCP)が使われる(Part 3)。この3部構成により、「エリアデータ・時空間・連続空間」という空間統計の主要な3類型を1つのリポジトリで横断する。

---

## Part 1: BYM2(スコットランド口唇癌データ)

### データ

* **出典**: [`stan-dev/example-models`](https://github.com/stan-dev/example-models)(Mitzi Morris, "Spatial Models in Stan")の`scotland_data.R`。原データは Clayton & Kaldor (1987) / Besag, York & Mollié (1991)。
* **対象**: スコットランド56地区(1975-1996年当時の行政区)、1975-1980年の口唇癌罹患。
* **変数**: 観測件数`y`、期待件数`E`(標準化死亡比のオフセット)、共変量`x`(農林水産業従事者比率、紫外線曝露の代理変数)、隣接リスト(56地区・132エッジ、次数は最小1〜最大11)。
* 旧56地区は1996年の行政区再編で廃止されており、対応するポリゴン境界データの入手性が不確実なため、空間可視化は隣接グラフのノードレイアウト(`networkx`)で代替した。
* `data/scotland_lip_cancer.csv`(地区別データ)と`data/scotland_adjacency.csv`(隣接エッジリスト)に変換済み。

### モデルと結果

| モデル | 構造 | 主要パラメータ(事後平均) | 非識別性の指標 |
|---|---|---|---|
| **ICAR** | 空間構造項φのみ | $\sigma_\phi \approx 0.70$ | — |
| **BYM** | θ(非構造)+φ(空間)を別々の分散でモデル化 | $\sigma_\theta \approx 0.11$, $\sigma_\phi \approx 0.66$ | corr($\sigma_\theta$,$\sigma_\phi$) = **-0.31**、$\sigma_\theta$のr_hat=1.14(悪化) |
| **BYM2** | $\sigma\cdot(\sqrt{1-\rho}\,\theta^*+\sqrt{\rho/\text{scale}}\,\phi^*)$に再パラメータ化 | $\sigma \approx 0.49$, $\rho \approx 0.81$ | corr($\sigma$,$\rho$) = **0.08**、全パラメータr_hat=1.00 |

いずれも divergence = 0。3モデルとも `beta0 ≈ 0.10`, `beta1 ≈ 0.22〜0.24`(標準化した`x`の係数)で安定。

#### 1. BYMの非識別性(θ/φの分離が決まりにくい)

$\sigma_\theta$と$\sigma_\phi$の事後ペアプロットは緩やかな負の相関(-0.31)を示し、θ単体・φ単体のESSの中央値(θ: 1486、φ: 7011)は、その合成量θ+φ(ESS中央値 8113)より明確に低い。特にθのESSは最小217まで落ち込み、`sigma_theta`のr_hatも1.14と収束の目安(1.01)を超える。これは「θとφの内訳は決まりにくいが、両者の合計は比較的よく決まる」という、BYMモデルの教科書的な非識別性(posterior geometry上のridge)を、視覚(ペアプロット)と定量(ESS)の両面から実証している。

![BYM 非識別性ペアプロット](img/bym_nonidentifiability_pairplot.png)
![BYM ESS比較](img/bym_ess_comparison.png)

#### 2. BYM2による解消

同じ量を$\sigma\cdot(\sqrt{1-\rho}\,\theta^*+\sqrt{\rho/\text{scale}}\,\phi^*)$に再パラメータ化すると、$\sigma$と$\rho$の事後相関は0.08まで縮小し、全パラメータのr_hatが1.00に改善する。$\rho$の事後平均0.81は、このデータの空間変動の大部分が「非構造的なノイズ」ではなく「隣接地区間の空間相関」で説明されることを示す。

![BYM2 ペアプロット](img/bym2_identifiability_pairplot.png)

#### 3. モデル比較(LOO-CV)

`az.compare`によるLOO-CVでは、3モデルの`elpd_diff`はいずれも標準誤差(dse)の範囲内に収まり、予測性能は統計的に区別できない(ICARが最下位でelpd_diff≈-1.0、dse≈0.7)。つまりBYM2の価値は予測精度の向上ではなく、**分散成分(非構造 vs 空間構造)を安定して分離推定できるという推論の健全性**にある、というのがこのデータセットにおける結論である。

![モデル比較](img/model_comparison_loo.png)

地区別の事後予測チェック(SMR最大の地区、隣接数最小の地区、期待件数最大の地区)でも、ICARとBYM2の予測分布はほぼ重なっており、実測値はいずれも分布の中心付近に収まる。

![地区別事後予測チェック](img/per_district_posterior_predictive.png)

#### 4. 空間可視化

生のSMR(標準化死亡比)は地区ごとに独立でノイズが大きいが、BYM2の事後平均相対リスクは隣接地区間で空間的に平滑化されている。

![SMR vs BYM2相対リスク](img/smr_vs_bym2_relative_risk.png)

### Part 1の技術的な発見

* **`pm.ICAR`は前向きサンプリング不可**: `pm.ICAR`は`logp`のみを実装し`random()`を持たないため、`pm.sample_prior_predictive()`が`NotImplementedError: Cannot sample from ICAR prior`で失敗する。同じ理由で`pm.model_to_graphviz`(プレートサイズを決定するため変数を実際に評価しようとする)も失敗するため、本プロジェクトではモデル構造図を省略した。
* **ICARの閉形式共分散による回避**: `pm.ICAR`のドキュメントに記載された対数密度を整理すると、これは精度行列 $Q/\sigma^2 + J/(0.001N)^2$ ($Q$=グラフラプラシアン、$J$=全要素1の行列)を持つ多変量正規分布と厳密に等価であることが分かる。この閉形式の共分散行列を使い、`pm.ICAR`の`logp`と数値的に完全一致することを検証した上で、prior predictive checkを実装した。
* **BYM2スケーリング係数の自前計算**: 参照実装(Stan公式ケーススタディ)の値をそのまま使わず、Riebler et al. (2016)のオリジナル定義通りグラフラプラシアンの一般化逆行列(Moore-Penrose逆行列)から計算した(`scaling_factor ≈ 0.4853`)。アルゴリズムはStanケーススタディの`nb_data_funs.R`(`get_scaling_factor`)と同一。
* **事前分布のデータ駆動決定**: 参照実装の`beta0~N(0,5)`等をそのまま使うと、prior predictive checkでシミュレーションされる観測件数が実測(合計536件)の数百倍のオーダーに暴走する。このデータの実際のスケール(`E`・`x`の範囲)から`beta0~N(0,0.3)`程度まで事前分布を引き締めることで、prior predictive checkの分布が現実的な範囲に収まることを確認した。

---

## Part 2: 空間時系列BYM(オハイオ州COVID-19)

Knorr-Held (2000)の空間時系列BYMは、$\eta_{it} = \beta_0 + S_i(\text{空間,BYM2}) + \delta_t(\text{時間RW}) + \psi_{it}(\text{交互作用})$ という分解を通じて、「時間とともに空間パターンがどう変化するか」を表現する。交互作用$\psi_{it}$の構造化の仕方でType I〜IVに分かれ、本プロジェクトではその両極端(Type I: 完全に非構造、Type IV: 空間・時間ともに構造化)を対比実装した。

### データ

* 当初予定していたKnorr-Held自身のケーススタディ(オハイオ州肺がん、88郡×1968-1988年)の一次ソース(`Paula-Moraga/SpatialEpiApp`)が現在アクセス不能(GitHub上で404)だったため、同じオハイオ州88郡の構造を保ちつつ、**JHU CSSEの郡別COVID-19データ**に切り替えた。
* **出典**: [JHU CSSE COVID-19 time series](https://github.com/CSSEGISandData/COVID-19)(`time_series_covid19_confirmed_US.csv`、人口は`UID_ISO_FIPS_LookUp_Table.csv`)+ [米国国勢調査局の郡隣接ファイル](https://www2.census.gov/geo/docs/reference/county_adjacency.txt)。Rなしで取得可能。
* **対象**: オハイオ州88郡(隣接グラフは連結、次数3〜8)、2020年3/15〜6/21の第一波(15週)。週次新規件数、期待件数は「郡人口 × 全期間平均の週次発生率」。
* `data/ohio_covid_weekly.csv`(郡×週パネル、1,320行)、`data/ohio_adjacency.csv`(隣接エッジリスト、231エッジ)。

### モデルと結果

| モデル | 交互作用の構造 | 主要パラメータ(事後平均) |
|---|---|---|
| **Type I** | $\psi_{it}\sim N(0,\sigma_\psi)$、郡×週で完全に独立 | $\sigma_\psi \approx 0.67$ |
| **Type IV** | $\psi$の精度行列を空間ラプラシアン$\otimes$時間RW1構造行列(クロネッカー積)で構成 | $\sigma_\psi \approx 1.47$(強い平滑化制約により生の分散は圧縮される) |

いずれも divergence = 0。BYM2で確立した「データの実スケールからprior predictive checkで事前分布を決める」方針をそのまま踏襲。

`az.compare`によるLOO-CVでは、**Type IVがType Iに対して`elpd_diff = -70`(`dse = 16`、差は標準誤差の約4.4倍)で統計的に有意に優れる**という結果になった。Part 1のBYM2(予測性能では差がつかなかった)とは対照的に、この空間時系列データでは交互作用の構造化が実際に予測性能の向上につながっている。

![空間時系列モデル比較](img/st_model_comparison_loo.png)

小分割図では、事後平均相対リスクが初週(2020-03-15、ほぼ全郡が低リスク)から徐々に都市部を中心にホットスポットを形成していく様子が確認できる。

![空間時系列 小分割図](img/st_small_multiples_type4.png)

代表的な郡(最大都市部Cuyahoga、州都Franklin、最小人口郡Vinton)の交互作用項$\psi_{it}$をType I・IVで比較すると、点推定はほぼ一致する一方、データの少ない小規模郡(Vinton)では信用区間の広さがモデルによって異なる。

![郡別交互作用項の時系列](img/st_county_psi_timeseries.png)

### Part 2の技術的な発見

* **`pm.GaussianRandomWalk`は水準に不定性がある**: RW1の絶対水準は`beta0`と交絡するため、`time_raw - mean(time_raw)`で中心化してから使う必要がある。
* **クロネッカー積GMRFは行列演算で効率化できる**: Type IVの二次形式 $\text{vec}(\Psi)^\top(Q_{\text{space}}\otimes Q_{\text{time}})\text{vec}(\Psi)$ は、明示的に$1320\times1320$の精度行列を作らずとも `sum(Psi * (Q_space @ Psi @ Q_time))` という行列演算だけで計算できる。
* **`pm.Potential`と`observed=`の使い分け**: 他のRVに依存する式をsoft constraint(sum-to-zero制約)として加える場合、`pm.Normal(..., observed=expr)`は`TypeError: Variables that depend on other nodes cannot be used for observed data`で失敗する。`pm.Potential`で手動実装する必要がある。
* **LOOのPareto k̂診断への注意**: 1,320観測中500件超で$\hat{k}>0.7$の警告が出ており、重要度サンプリングの精度が多くの観測点で低下している可能性がある。`elpd_diff`の大きさ(標準誤差の4.4倍)自体は明確だが、個々の観測点レベルのLOO値の精度には留保が必要。

---

## Part 3: 空間点過程LGCP(能登半島地震)

`bayesian-analysis-index`の「点過程」カテゴリは、姉妹プロジェクト`bayesian-modeling-lab`の能登半島地震Hawkes/ETASモデル(**時間軸のみ**の自己励起点過程)のみでカバーされていた。同じ地震カタログの空間座標を使い、**空間点過程(Log-Gaussian Cox Process, LGCP)**として補完し、「時間・空間」の両輪を1つの地震データセットで埋めることが本パートの狙い。

### データ

* **出典**: [USGS地震カタログ](https://earthquake.usgs.gov/fdsnws/event/1/query)、能登半島周辺(北緯36.5-38.0度、東経136.0-137.5度)、2024年1-3月、M≥2.5、n=93件(本震M7.5含む)。
* 緯度経度をkm単位の平面座標に変換(領域中心を原点とした等長方形図法近似、領域が約80km四方のため十分な精度)。震源間の最近傍距離は中央値2.4km、本震からの距離は中央値26.6km・90%点59km。
* `data/noto_earthquakes.csv`(震源座標・マグニチュード等)。

### モデルと結果

8km格子(11×10=110セル)に離散化し、Matérn 5/2カーネルのガウス過程で対数強度場をモデル化。GPの長さスケール・分散の事前分布は、PyMC公式チュートリアル(イソギンチャクデータ、任意単位)の設定を流用せず、実際の震源分布のスケールからprior predictive checkでゼロから導出した。

* 事後: 長さスケール $\ell \approx 19.5$km、GP分散 $\eta \approx 1.86$(事前分布の中心12km/0.3から大きく上方修正 — データが事前の想定より強い空間集中を示した)。divergence=0、全パラメータr_hat=1.00。
* 事後平均強度場は、本震付近と南西側の余震クラスタという2つのホットスポットを明確に捉えている(事後平均レートの合計 ≈ 96.4件、実測93件とほぼ一致)。

![LGCP 事後平均強度場](img/lgcp_intensity_field.png)

### Part 3の技術的な発見

* **正確なGP(Cholesky分解)の数値的不安定性**: `pm.gp.Latent`による正確なGPでNUTSサンプリングを試みたところ、divergenceは出ないままサンプリングが実質的に停止した(1チェインが100分超・CPU使用率379%のまま完走せず)。長さスケールの事後がグリッド間隔(8km)に対して短い領域に迷い込むと共分散行列が悪条件化し、NUTSの木の深さが爆発的に増えることが原因と考えられる。**divergenceという形で現れないため気づきにくい病理**。
* **`pm.gp.HSGP`による解決**: Hilbert空間近似(Riutort-Mayol et al. 2020)は共分散行列そのものを構成しないため、長さスケールの値によらず数値的に安定する。モデル・事前分布は変えずに`pm.gp.Latent`→`pm.gp.HSGP`と置き換えるだけで、実行時間が100分超→**7秒**に短縮した。

---

## リポジトリ構成

```
data/         3データセット分のCSV(scotland_*, ohio_*, noto_*)・隣接/エッジリスト
notebooks/    bym_evolution.ipynb        (Part 1: ICAR→BYM→BYM2)
              spatiotemporal_bym.ipynb   (Part 2: Type I / Type IV)
              lgcp_noto.ipynb            (Part 3: LGCP)
img/          prior/posterior predictive check・診断・比較・可視化の図
```

## 実行方法

```
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
jupyter lab notebooks/bym_evolution.ipynb        # Part 1
jupyter lab notebooks/spatiotemporal_bym.ipynb   # Part 2
jupyter lab notebooks/lgcp_noto.ipynb            # Part 3
```
