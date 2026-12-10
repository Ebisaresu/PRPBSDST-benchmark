"""PRPBSDST ベンチマークインスタンスの生成。

論文に記載したパラメータの設定どおりにインスタンスを作り、
1 インスタンス 1 ファイルの JSON として書き出す。

  - 需要点の座標は一様整数乱数、配送費用はユークリッド距離の切り上げ
  - 段取り費用は段取り時間の 0.1 倍
  - 需要は 0 以上 ⌊300/μ⌋ 以下の一様整数乱数
  - 規定時間 (生産能力) R_j = ⌈(総生産時間 + z_AP) / (1.1 t)⌉
  - 倉庫容量 U_l は切り上げ

規定時間 R の算出に使う割当問題 (AP) は、オープンソースのソルバー HiGHS で解く。
AP は最適値だけを使うので、最適解が複数あっても R は変わらない。

使い方:
    python generate_instances.py                      # 既定の 625 インスタンスを instances/ に出力
    python generate_instances.py --jobs 6             # 6 プロセスで並列に生成
    python generate_instances.py --seeds 1 --items 5 --periods 5 --customers 10
    python generate_instances.py --out my_dir

必要なもの: Python 3.8 以上, numpy, highspy (HiGHS の Python インターフェース)
"""
from __future__ import annotations

import argparse
import json
import math
import random
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
from typing import Dict, List

import highspy
import numpy as np

GENERATOR_VERSION = "1.0"

# 既定のインスタンス設定 (5 シード × 5^3 規模 = 625 個)
DEFAULT_SEEDS = [1, 2, 3, 4, 5]
DEFAULT_ITEMS = [5, 10, 15, 20, 25]        # μ: 品目数
DEFAULT_PERIODS = [5, 10, 15, 20, 25]      # t: 期間数
DEFAULT_CUSTOMERS = [10, 20, 30, 40, 50]   # n: 顧客数

# 生成の定数 (論文の設定)。切り上げを 2 進誤差なく行うため、比率は有理数で持つ
GRID_SIZE = 100            # 需要点を配置する正方形の一辺 (座標は 0..100 の整数)
DEMAND_SUM = 300           # 需要の上限 ⌊300/μ⌋ の分子
SETUP_COST_RATE = Fraction(1, 10)   # 段取り費用 = 段取り時間 × 0.1
PHI = Fraction(11, 10)     # 規定時間 R の分母の係数 (R = ⌈(総生産時間 + z_AP) / (1.1 t)⌉)
RHO = Fraction(4, 5)       # 積載効率 0.8 (車両台数 K の算出に使用)
THETA = Fraction(4, 5)     # 倉庫の容量利用率 0.8 (倉庫容量 U の算出に使用)
Q = 1000                   # 車両 1 台の積載容量


def solve_ap(s: List[List[int]], m: int, t: int) -> int:
    """規定時間 R の算出に使う割当問題 (AP) を HiGHS で解き、最適値を返す。

    ノード (i, j) (品目 i = 0..m, 期 j = 0..t) の各組 (u, v) に 0-1 変数 y_uv を置き、
    各ノードから 1 本出て 1 本入る (割当制約) 条件の下で、段取り時間 s の合計を最大化する。
    u = v (自己ループ) も変数に含む。
    """
    V = [(i, j) for i in range(m + 1) for j in range(t + 1)]
    nV = len(V)
    S = np.array([[s[u[0]][v[0]] for v in V] for u in V], dtype=float)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)                # 並列化はプロセス単位 (--jobs) で行う。結果には影響しない
    y = h.addBinaries(nV, nV)                     # y[u, v] = 1: ノード u からノード v へ
    for u in range(nV):
        h.addConstr(y[u, :].sum() == 1)           # 各ノードから 1 本出る
    for v in range(nV):
        h.addConstr(y[:, v].sum() == 1)           # 各ノードに 1 本入る
    h.maximize((S * y).sum())
    status = h.getModelStatus()
    if status != highspy.HighsModelStatus.kOptimal:
        raise RuntimeError(f"AP の最適解が得られませんでした (m={m}, t={t}, status={status})")
    z = h.getObjectiveValue()
    if abs(z - round(z)) > 1e-6:      # s が整数なので最適値も整数
        raise RuntimeError(f"AP の最適値が整数になりません (m={m}, t={t}, z={z})")
    return int(round(z))


def ceil_dist(p, q) -> int:
    """整数座標 p, q のユークリッド距離の切り上げ (平方根を浮動小数点で取らずに厳密に求める)。"""
    sq = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
    r = math.isqrt(sq)
    return r if r * r == sq else r + 1


def generate(num_items: int, num_periods: int, num_customers: int, seed: int) -> Dict:
    """1 インスタンスを生成する。乱数を引く順番を変えると別のインスタンスになる。"""
    m, t, n = num_items, num_periods, num_customers
    rng = random.Random(seed)            # random.seed(seed) と同じ乱数列
    M = range(1, m + 1)                  # 品目 1..m
    T = range(1, t + 1)                  # 期 1..t
    N = range(1, n + 1)                  # 顧客 1..n
    N0 = range(0, n + 1)                 # 0 = 工場 (デポ)
    M0 = range(0, m + 1)                 # 0 = 段取りのダミー品目

    # 1. 拠点の座標 (一様整数乱数) と配送費用 (距離の切り上げ)。工場の座標は乱数を引いた後で中心に置き換える
    coords = [(rng.randint(0, GRID_SIZE), rng.randint(0, GRID_SIZE)) for _ in N0]
    coords[0] = (GRID_SIZE // 2, GRID_SIZE // 2)
    C = [[0 if l == k else ceil_dist(coords[l], coords[k]) for k in N0] for l in N0]

    # 2. 費用・時間・需要 (この順番で乱数を引く)
    e = [rng.randint(1, 10) * 0.01 for i in M]                                  # 生産費用
    h = [[rng.randint(1, 10) * 0.01 for k in N0] for i in M]                     # 在庫保管費用
    b = [[rng.randint(1, 10) * 0.05 for k in N0] for i in M]                     # バックオーダー費用
    s = [[0 if i == ip else rng.randint(1, 50) for ip in M0] for i in M0]        # 段取り時間
    c = [[0 if i == ip else float(SETUP_COST_RATE * s[i][ip]) for ip in M0] for i in M0]  # 段取り費用 (乱数は引かない)
    d_max = DEMAND_SUM // m                                                      # 需要の上限 ⌊300/μ⌋
    d = [[[rng.randint(0, d_max) for l in N] for j in T] for i in M]             # 需要 d[i][j][l]
    a = [1] * m   # 単位生産時間
    r = [1] * m   # 単位体積
    w = [1] * m   # 単位重量

    # 3. 規定時間 R: 段取り時間が最大になる割当問題 (AP) の最適値 z_AP を使う
    z_ap = solve_ap(s, m, t)
    total_demand = sum(d[i][j][l] for i in range(m) for j in range(t) for l in range(n))
    total_prod_time = sum(d[i][j][l] * a[i] for i in range(m) for j in range(t) for l in range(n))
    R = [math.ceil((total_prod_time + z_ap) / (t * PHI)) for _ in T]

    # 4. 倉庫容量 U (切り上げ。添字 0 は工場で、モデルでは需要点 1..n の値のみ使用)
    U = [math.ceil(total_demand / (t * THETA)) if l == 0 else math.ceil(total_demand / (t * n * THETA)) for l in N0]

    # 5. 車両台数 K: 1 期あたりの平均需要を積載効率 ρ で割り、Q で割って切り上げ
    K = math.ceil(total_demand / (t * Q * RHO))

    def clean(x):  # 0.30000000000000004 のような 2 進誤差を除く (値は小数第 2 位までの倍数)
        return round(x, 10)

    assert all(isinstance(v, int) for v in R + U + [K, z_ap]) and all(isinstance(v, int) for row_ in C for v in row_)

    return {
        "name": f"PRPBSDST_s{seed}_m{m}_t{t}_n{n}",
        "generator_version": GENERATOR_VERSION,
        "seed": seed,
        "num_items": m,
        "num_periods": t,
        "num_customers": n,
        "num_vehicles": K,
        "vehicle_capacity": Q,
        "production_capacity": R,
        "production_cost": [clean(x) for x in e],
        "unit_production_time": a,
        "unit_volume": r,
        "unit_weight": w,
        "holding_cost": [[clean(x) for x in row_] for row_ in h],
        "backorder_cost": [[clean(x) for x in row_] for row_ in b],
        "setup_cost": [[clean(x) for x in row_] for row_ in c],
        "setup_time": s,
        "demand": d,
        "storage_capacity": U,
        "coordinates": [list(p) for p in coords],
        "travel_cost": C,
        "ap_optimal_value": z_ap,
    }


def _generate_task(task):
    return generate(*task)


def main(argv: List[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="PRPBSDST ベンチマークインスタンスを生成する")
    p.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    p.add_argument("--items", type=int, nargs="+", default=DEFAULT_ITEMS)
    p.add_argument("--periods", type=int, nargs="+", default=DEFAULT_PERIODS)
    p.add_argument("--customers", type=int, nargs="+", default=DEFAULT_CUSTOMERS)
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "instances")
    p.add_argument("--jobs", type=int, default=1, help="並列に生成するプロセス数 (HiGHS は各プロセス 1 スレッドで動く)")
    args = p.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    tasks = [(m, t, n, seed) for seed in args.seeds for m in args.items for t in args.periods for n in args.customers]
    rows = []
    with ProcessPoolExecutor(args.jobs) as ex:
        for inst in ex.map(_generate_task, tasks):
            (args.out / f"{inst['name']}.json").write_text(json.dumps(inst, separators=(",", ":")), encoding="utf-8")
            rows.append(f"{inst['name']},{inst['seed']},{inst['num_items']},{inst['num_periods']},"
                        f"{inst['num_customers']},{inst['num_vehicles']}")
    (args.out / "index.csv").write_text("name,seed,num_items,num_periods,num_customers,num_vehicles\n" + "\n".join(rows) + "\n",
                                        encoding="utf-8")
    print(f"{len(rows)} インスタンスを {args.out} に出力しました")


if __name__ == "__main__":
    main()
