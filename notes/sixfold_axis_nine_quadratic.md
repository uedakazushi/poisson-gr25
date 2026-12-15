# 第九軸での二次因子と先頭項

2026-12-15 / v0.87

一般階数六で、対数的標準な退化因子が二つの素因子からなる場合を扱う。
重みを $(-1,1,0,0,0)$ とし、$p_{01}=1$ で双ベクトルを定数部分 $M$、二次部分 $P$、四次部分 $N$ に分ける。
$M$ の階数は $F_{i0}\wedge F_{j1}$ に関する三行三列の係数行列で測る。

- $M$ の階数が一以下、または $N=0$ なら、軸を保つ基底変換により非零ウェイトを全て開半空間に移せる。
- この正性があれば次数分割 $(2,3)$ の解はない。巡回境界の相異なる二辺を選び、モジュラー方程式と三つの独立な先頭方向を共通に許す場合を調べると、零ウェイト部分の Pfaffian が必ず消える。

階数一では、$M$ の二つのベクトルの比例・独立による二場合で $[M,P]=0$ の核は31、20次元である。重み零の括弧の階数を比較すると、両場合で $N$ の特定の部分行列が消え、対数的標準性を保つ極限が得られる。

[原稿](../papers/sections/sixfold-axis-nine-quadratic.tex) と [検証器](../scripts/verify_sixfold_axis_nine_quadratic.py)、[証明書](../certificates/sixfold_axis_nine_quadratic.json) を参照。再現には次を使う。

```bash
python scripts/verify_sixfold_axis_nine_quadratic.py
```

残る $M$ の階数が二以上で $N\ne0$ の場合は [合同標準形による消去](../papers/sections/sixfold-axis-nine-both.tex) が扱う。
