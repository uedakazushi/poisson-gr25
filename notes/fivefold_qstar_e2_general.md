# 第二の十六次元 E 型成分の一般評価と形式枝

2026-12-14 / v0.71

[主原稿の定理](../papers/sections/fivefold-qstar-e2-general.tex) により、$C^{E,2}_{16}$ の原点評価の一般ファイバーは $\mathbb C(\Omega_8)$ 上単有理で、幾何整な八次元多様体である。$\Omega_8$ 上の全ての定数閉点で、この成分の完成局所環は整域である。特に $q_*$ での十六次元形式枝はこの成分からは一つである。

[四変数の表示族](../papers/sections/fivefold-e-zero-constants.tex) を原点からの並進と群作用で動かす。並進点を $b_0(a,1,c,d,e)$ と書くと、評価の十係数に $D-a(E+F)+a^2G=0$ が現れる。$a$ を自由変数に取り、混合 shear の一変数を線形に解くと、支配族の十二次元一般ファイバーが有理となる。完成環の整性には [非負次数と一般ファイバーの補題](../papers/sections/fivefold-qstar-top-branches.tex) を使う。全特殊ファイバーの整性や成分の一般ファイバー自身の有理性はこの定理の範囲外である。

[一般評価でのグラフ表示と降下](fivefold_omega8_graphs.md) により、成分の一般ファイバー自身が底の関数体上有理であることも分かった。

## 再現

```sh
python scripts/verify_fivefold_qstar_e2_general.py
```

[検証器](../scripts/verify_fivefold_qstar_e2_general.py) は全126方向の Euler 基底から四変数族の括弧を復元し、[通常定数交叉の証明書](../certificates/fivefold_e_zero_constants.json) と照合する。座標の規格化、混合 shear に関する一次式、七変数の復元、二つの Pfaffian 関係を使った十係数への再代入を検証する。[証明書](../certificates/fivefold_qstar_e2_general.json) は `--write` で再生成できる。
