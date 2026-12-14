# 五様体の一般評価値 Pκ からの復元

2026-12-14 / v0.74

[定数軌道の分類](fivefold_e_zero_constants.md) により、評価像 Ω₈ の幾何一般点は $P_\kappa=E_{125}+E_{122}+E_{109}-\kappa E_{103}$ に移る。パラメータ $\kappa$ を不定元として全 Jacobi 式と二つの垂直 Pfaffian を調べる。切片は [原稿の命題](../papers/sections/fivefold-omega8-model.tex) で定義した。$q_*$ を固定した正模型とは座標も必要条件も異なる。

## 正模型

Euler 係数 107,119,121 は三つの加法群で一意に零にできる。残る重み一の十五座標 $a,c,d,u,v,A,B,n,t,h,s,e,f,q,z$ と重み二の $y$ を指定し、重み 1,2,3,4 の順に 17,44,31,5 個の残る Euler 係数を解く。独立行を選ぶときだけ $\kappa=2$ を用い、逆行列の恒等式は $\mathbb Q(\kappa)$ 上で検査する。

[検証器](../scripts/verify_fivefold_omega8_model.py) の `model()` は重み二の十式と重み三の158式、復元した126個の分子、その共通分母を返す。これらの残余式は必要条件である。[中央部分](fivefold_omega8_central.md) では高次の自己括弧から追加の条件が出る。実在を主張する族では常に全式を検査する。

## 切片の被覆

- $q,z$ の一方が非零なら、対合と Euler 倍率で [q=1](fivefold_omega8_polar.md) に帰着する。
- $q=z=0$ で $h,s$ の一方が非零なら [h=1](fivefold_omega8_rankone.md) とする。関係 $ns=ht$ がある。
- $q=z=h=s=0$ なら [中央部分](fivefold_omega8_central.md) に入る。

残余作用では、水平二次形式の二零直線の交換が $h,s$ および $q,z$ を交換する。二直線を個別に保つ元は重み一の各座標の零と非零を保つ。[成分の尽性と枝数](fivefold_omega8_exhaustion.md) でこの区別を使う。

## 再現

    python scripts/verify_fivefold_omega8_model.py

[証明書](../certificates/fivefold_omega8_model.json) は指定する Euler 番号、逆変換、各段の本数、分母と多項式の SHA256 を収める。
