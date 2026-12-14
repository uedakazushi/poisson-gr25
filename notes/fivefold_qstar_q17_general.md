# 第三 pencil 由来の十七次元成分の一般評価と形式枝

2026-12-14 / v0.71

[一般評価の定理と証明](../papers/sections/fivefold-qstar-q17-general.tex) により、$C^q_{17}$ の原点評価 $C^q_{17}\to\Omega_8$ の幾何一般ファイバーは整な九次元単有理多様体である。$\Omega_8$ 上の任意の定数閉点で、$C^q_{17}$ の完成局所環は整域となる。特に $q_*$ でこの大域成分が与える形式枝は一つである。

[表示二平面](fivefold_qstar_new17.md) に自己同型と非零倍率を加えた支配族を使う。評価を標準形 $P_\kappa$ に固定し、水平二元形式の二つの零直線を順序付きで取る。直線の傾き $p,q$ は $8(ap+b)(aq+b)=1$ を満たすので、一つの変数 $t=ap+b$ で両方を復元できる。残りの評価条件を線形に解くと、支配族の幾何一般ファイバーが有理十次元となる。大域成分への射影を経て単有理性を得る。完成の主張には [非負次数と定数点での完成の補題](../papers/sections/fivefold-qstar-top-branches.tex) を用いる。

[$q_*$ の特殊評価ファイバー](fivefold_qstar_p113_graph.md) には四つの被約既約成分がある。評価を固定する前の大域成分の完成と、評価固定後のファイバーの完成で枝数が違う例である。幾何一般ファイバー自身の有理性や全特殊ファイバーの分類はこの証明の範囲外である。

[一般評価でのグラフ表示と降下](fivefold_omega8_graphs.md) により、成分の一般ファイバー自身が底の関数体上有理であることも分かった。

## 再現

```sh
python scripts/verify_fivefold_qstar_q17_general.py
```

[検証器](../scripts/verify_fivefold_qstar_q17_general.py) は全126方向の Euler 基底から表示二平面を復元し、[既存の表示族の証明書](../certificates/fivefold_qstar_new17.json) と照合する。次に水平変換と、二つの零直線の関係を使った混合六式および垂直一式の解を有理数係数で検査する。[証明書](../certificates/fivefold_qstar_q17_general.json) には $c=apq$ の代入後の各恒等式の差を $8(ap+b)(aq+b)-1$ で割った商、非零行列式、復元後の十係数を収めた。`--write` で再生成できる。
