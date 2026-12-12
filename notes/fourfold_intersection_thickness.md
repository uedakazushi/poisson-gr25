# 四様体の三次九次元成分で起こる二つの交叉

2026-12-12 / v0.64

[全商の正規形](fourfold_cubic_nine_orbits.md) の `sJ≠0` に対応する開集合 U9 を扱う。証明は [主原稿の該当節](../papers/sections/fourfold_intersection_thickness.tex) の `thm:fourfold-u9-incidence` と `prop:fourfold-e9-embedded` を参照。C は三次九次元成分、D は四次十次元成分、E は四次九次元成分 E9,4 とする。全点で H 軌道は八次元である。

| 商変数 r | 全通過成分 | 八軌道を除く被約全完成環 | 全 Poisson 環の次元・接次元・重複度 |
|---|---|---|---|
| 0 | C, D | C[[v,t,w]]/(vw,tw) | 10, 14, 4 |
| −1/2 | C, E | C[[u,w]]/(uw) | 9, 13, 11 |
| その他 | C | C[[w]] | 9, 12, 10 |

二交叉とも各被約成分は正則で、その素イデアルの和で定まる通常交叉は八次元の正則な H 軌道である。全 Poisson 環は両交叉で非 CM となる。既知の全被約成分数33は変わらない。

## 判定の要点

- r=0 では Euler 三ベクトルの一次因子と五次元支持の旗を復元する。並進 (A,B,1/x,0) と回転を使う旗のグラフが x=0 でも正則であり、D はその上の階数六束で局所表示できる。[七次初期台](fourfold_cubic_nine_intersection.md) の二平面は完成環の枝そのものではない。
- E の代表 β の対称二乗が生成する 1023 次元部分加群を M とする。正規形の二乗を M で割った剰余は r+1/2 に比例し、零点での全微分は階数47。実際の退化曲線は商変数と独立な方向を持ち、全56係数で七次以下の多項式になる。M の消滅二次式は交点で E の局所素イデアルを生成する。
- [三十三成分](fourfold_full_classification.md) と軌道次元、三次商の重みから他の通過成分を除ける。二交叉以外では [一般相対環](fourfold_cubic_nine_local.md) の除外因子のうち35個を再検証し、法環の Hilbert 関数 (1,3,3,3)、相対自由階数10、CM 型3、nil 四乗零を全域で得る。一般式の分母の零点では新しい pivot を用いる。
- r=−1/2 の全完成環から八平滑因子を除くと、両枝で一位の変数 λ 上で加群として自由階数11と長さ1の捩れの直和になる。埋込部分はこの捩れであり、軌道上自由階数1。法環 R とその極大イデアル m、E の素イデアル P に対して零イデアルの準素分解は `(0:P^4) ∩ P ∩ m^4`。nil は四乗零で三乗非零である。

## 残る問いと再現

r=0 では [九次元境界の一般埋込長32](fourfold_ten_boundary.md) と [八次元軌道の埋込長22と全準素分解](fourfold_closed_torsion.md) を決定した。全環の nil 指数は6である。sJ=0 と最高次数低下の境界、法代数自体の相互同型判定が残る。

[検証器](../scripts/verify_fourfold_intersection_thickness.py) と [証明書](../certificates/fourfold_intersection_thickness.json) は、[一般局所環の証明書](../certificates/fourfold_cubic_nine_local.json) の既約因子リストを入力にする。実行方法と確認範囲は [四様体の再現手順](../docs/reproduction/fourfold.md) に記す。
