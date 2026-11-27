# PRPBSDST ベンチマークインスタンス

段取り時間を伴う生産・配送統合計画問題（PRPBSDST）の数値実験で用いたインスタンス一式、その生成プログラム、および参考となる計算結果です。

> **TODO:** 問題の正式名称、論文の書誌情報（著者・題目・誌名・年・DOI）、このデータセットの DOI を追記してください。

[English README](README.md)

## 内容

| パス | 内容 |
|---|---|
| `instances/*.json` | インスタンス 625 個（1 インスタンス 1 ファイル） |
| `instances/index.csv` | インスタンスの一覧（名前・シード・規模・車両台数） |
| `results/results.csv` | 全インスタンスに対する 3段階解法（3 設定）と MIP 定式化の計算結果 |
| `results/best_known.csv` | インスタンスごとの最良上界・最良下界・相対誤差 |
| `generate_instances.py` | インスタンスの生成プログラム（NumPy と HiGHS のみで動作） |

## インスタンスの構成

5 つの乱数シード × 品目数 μ × 期間数 t × 顧客数 n の全組合せ、計 625 個です。

| 項目 | 値 |
|---|---|
| 乱数シード | 1, 2, 3, 4, 5 |
| 品目数 μ | 5, 10, 15, 20, 25 |
| 期間数 t | 5, 10, 15, 20, 25 |
| 顧客数 n | 10, 20, 30, 40, 50 |

ファイル名は `PRPBSDST_s{シード}_m{μ}_t{t}_n{n}.json` です（例: `PRPBSDST_s1_m5_t5_n10.json`）。

## ファイル形式

各ファイルは 1 つの JSON オブジェクトです。配列の添字は 0 始まりで、次の対応になっています。

- 品目 i = 1..μ → 配列の添字 i−1（`setup_cost` と `setup_time` のみ添字 0 が段取りのダミー品目、添字 i が品目 i）
- 期 j = 1..t → 添字 j−1
- 拠点 l = 0..n → 添字 l（0 が工場、1..n が顧客）。ただし `demand` の顧客の添字は l−1

| キー | 形 | 記号 | 内容 |
|---|---|---|---|
| `name` | 文字列 | | インスタンス名 |
| `generator_version` | 文字列 | | 生成プログラムの版 |
| `seed`, `num_items`, `num_periods`, `num_customers` | 整数 | | シード, μ, t, n |
| `num_vehicles` | 整数 | \|K\| | 車両台数 |
| `vehicle_capacity` | 整数 | Q | 車両 1 台の積載容量（全車両共通） |
| `production_capacity` | [t] | R_j | 期 j の生産能力（時間） |
| `production_cost` | [μ] | e_i | 品目 i の単位生産費用 |
| `unit_production_time` | [μ] | a_i | 品目 i の単位生産時間 |
| `unit_volume` | [μ] | r_i | 品目 i の単位体積（保管容量の制約に使用） |
| `unit_weight` | [μ] | w_i | 品目 i の単位重量（車両容量の制約に使用） |
| `holding_cost` | [μ][n+1] | h_il | 拠点 l（0 = 工場）での品目 i の単位在庫保管費用 |
| `backorder_cost` | [μ][n+1] | b_il | 顧客 l での品目 i の単位バックオーダー費用（添字 0 は使用しない） |
| `setup_cost` | [μ+1][μ+1] | c_ii' | 品目 i から i' への段取り費用（0 = ダミー品目） |
| `setup_time` | [μ+1][μ+1] | s_ii' | 品目 i から i' への段取り時間（0 = ダミー品目） |
| `demand` | [μ][t][n] | d_ijl | 期 j における顧客 l の品目 i の需要 |
| `storage_capacity` | [n+1] | U_l | 顧客 l の保管容量（添字 0 は使用しない） |
| `coordinates` | [n+1][2] | | 拠点の座標（0 = 工場、100×100 の正方形の中心） |
| `travel_cost` | [n+1][n+1] | C_lm | 拠点 l から m への配送費用（ユークリッド距離を整数に丸めた値、対称、対角 0） |
| `ap_optimal_value` | 数値 | z_AP | 生産能力 R の算出に使った割当問題の最適値（参考） |

### 読み込みの例（Python）

```python
import json

inst = json.load(open("instances/PRPBSDST_s1_m5_t5_n10.json"))
d = inst["demand"]                       # d[i-1][j-1][l-1]
C = inst["travel_cost"]                  # C[l][m], 0 = 工場
print(inst["num_vehicles"], inst["production_capacity"][0], d[0][0][0], C[0][1])
```

## 生成規則

乱数は Python 標準の `random`（メルセンヌ・ツイスタ）をシードで初期化し、次の順に引きます。
順番を変えると別のインスタンスになるので、再実装する場合は `generate_instances.py` の順番に従ってください。

1. 拠点 0..n の座標を [0, 100] の一様乱数で (x, y) の順に引く。その後、工場（拠点 0）の座標を中心 (50, 50) に置き換える
2. `C_lm` = 座標間のユークリッド距離を Python の `round`（偶数丸め）で整数にした値
3. `e_i` = randint(1, 10) × 0.01（品目順）
4. `h_il` = randint(1, 10) × 0.01（品目 i ごとに拠点 l = 0..n の順）
5. `b_il` = randint(1, 10) × 0.05（同上）
6. `c_ii'` = randint(1, 50) × 0.1（i, i' = 0..μ。i = i' のときは乱数を引かずに 0）
7. `s_ii'` = randint(1, 50)（同上）
8. `d_ijl` = randint(0, ⌊300 / n⌋)（品目 i → 期 j → 顧客 l の順）
9. `a_i = r_i = w_i = 1`, `Q = 1000`

乱数を使わない量は次のとおりです（φ = 0.8, θ = 0.8, ρ = 0.8）。

- 生産能力: `R_j = ⌈(Σ_ijl a_i·d_ijl + z_AP) / (t·φ)⌉`（全期で同じ値）。
  z_AP は、ノード (i, j)（i = 0..μ, j = 0..t）の間で段取り時間 s_ii' の合計が**最大**になる割当（各ノードから 1 本出て 1 本入る）の最適値。
  段取りに最悪どれだけ時間がかかるかを見込んで、生産能力に余裕を持たせるための値
- 保管容量: `U_l = Σ_ijl d_ijl / (t·n·θ)`（顧客 l = 1..n。1 期 1 顧客あたりの平均需要を θ で割った値）
- 車両台数: `|K| = ⌈Σ_ijl d_ijl / (t·Q·ρ)⌉`

小数のパラメータは、本来の値で保存しています（例: `3 × 0.1` は `0.30000000000000004` ではなく `0.3`）。

### 再生成

```bash
pip install -r requirements.txt
python generate_instances.py --jobs 20     # instances/ に 625 個を出力（20 プロセスで並列）
python generate_instances.py --seeds 7 --items 30 --periods 10 --customers 60 --out my_instances   # 別の規模
```

z_AP を求める割当問題は、オープンソースのソルバー [HiGHS](https://highs.dev/) で、0-1 変数と割当制約を持つモデルとして解きます。
数値実験では同じモデルを Gurobi で解いていました。使うのは最適値だけなので、どちらのソルバーでも同じインスタンスになります。
最大の規模（μ = t = 25）では変数が約 46 万個になり、1 インスタンスに約 25 秒かかります。
`generate_instances.py` の出力は、数値実験で用いたインスタンスと全 625 個・全パラメータで一致することを確認しています。

## 参考となる計算結果

`results/results.csv` は、インスタンスと手法の組ごとに 1 行です。

| 列 | 内容 |
|---|---|
| `instance`, `seed`, `num_items`, `num_periods`, `num_customers` | インスタンス |
| `method` | `TP-C1`, `TP-C2`, `TP-C3`: 第1段階の打ち切り条件 1〜3 による 3段階解法、`MIP`: 一括 MIP 定式化（Gurobi） |
| `upper_bound` | 得られた最良の実行可能解の目的関数値 |
| `lower_bound`, `mip_gap` | 最良の下界値と相対誤差（MIP のみ） |
| `status` | `feasible`（3段階解法）、`optimal` または `time_limit`（MIP） |
| `time_total` | 計算時間 [秒]。3段階解法は `time_hcp` + `time_stage1` + `time_stage2` + `time_stage3` |
| `time_hcp`, `time_stage1`〜`time_stage3` | 前処理（同次クラスタ問題 HCP）と各段階の計算時間（3段階解法のみ） |
| `production`, `inventory`, `backorder`, `setup`, `travel` | `upper_bound` の費用別の内訳 |

設定:

| 手法 | 打ち切り条件 |
|---|---|
| TP-C1 | 第1段階: 相対誤差 < 0.05 または 300 秒 |
| TP-C2 | 第1段階: 相対誤差 < 0.03 または 600 秒 |
| TP-C3 | 第1段階: 相対誤差 < 0.01 または 1200 秒 |
| （TP 共通） | 第2段階: 相対誤差 < 0.03 または 600 秒、第3段階: 最適まで |
| MIP | 最適解が得られるか 3600 秒 |

計算時間は、いずれもモデルの作成（ソルバー環境の作成を含む）から求解終了までの壁時計時間です。

`results/best_known.csv` は、インスタンスごとに、全手法の中の最良上界（`best_upper_bound`、`best_upper_bound_method`）、MIP の下界（`best_lower_bound`）、
`relative_gap = (best_upper_bound − best_lower_bound) / best_upper_bound`、`proven_optimal`（MIP で最適性が証明されたか）を示します。

計算環境: Intel Core Ultra 9 285K（24 コア）、60 GB RAM、Gurobi 13.0.3。1 実行あたり 4 スレッド、6 実行を並列。

## 含めていないもの

- 3段階解法が前処理で計算する近似配送費用 Δ（同次クラスタ問題 HCP の解）。解法側の量で、問題のデータではないため
- 定式化の中で作る集合（生産順序のネットワークの枝など）。μ と t から定まるため

## ライセンス

**TODO:** 確定してください。案: データ（`instances/`, `results/`）は CC BY 4.0、コード（`generate_instances.py`）は MIT ライセンス（`LICENSE` を参照）。
