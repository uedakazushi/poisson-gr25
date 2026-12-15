# 階数二の曲線 B(−4) の全完成環と通過四成分

2026-12-15 / v0.78

[曲線上の接次元と二次障害](fivefold_b_local.md)で全接次元が18となった点 $Q=B(-4)$ の全局所次元は15である。[定理と証明](../papers/sections/fivefold-b-minus-four.tex)では、既知の七つの二次初期式に独立な二つの三次初期式を加え、全関係式を求めた。

## 全形式枝の帰属

十二個の平滑変数を除くと、被約形式枝は四つの座標部分空間である。各行で自由変数以外を零にする。全て異なる大域成分に属する。

| 自由変数 | 全 Poisson 既約成分 | 次元 | 一般長 | 一般階数 |
| --- | --- | ---: | ---: | ---: |
| $u,e$ | [曲線の飽和閉包](fivefold_nonvertical_e5.md) $C^{\mathsf B}_{14}$ | 14 | 2 | 2 |
| $b,d,e$ | [第六 P 曲面を含む成分](fivefold_nonvertical_p6.md) $C^{\mathsf P_6}_{15}$ | 15 | 1 | 4 |
| $b,c$ | [三次曲線の開軌道の閉包](fivefold_qstar_open_rays.md) $C^{q,3}_{14}$ | 14 | 1 | 4 |
| $c,e$ | [第八行の混合点の閉包](fivefold_mixed_smooth.md) $D_{8,0}$ | 14 | 1 | 2 |

第一の枝は曲線に行列単位 $e_{24}$ の指数を作用させて得る。残り三枝では実際の多項式族を与え、自由変数を全て一にした正則点の同型を検査した。第二の標本の直線パラメータは $R/x=-1/10$、第四の標本の射影パラメータは $[34:35]$ である。

## 完成環と埋め込まれた素イデアル

$A=\mathbb C[[u,s,b,c,d,e]]$ 上、全関係式のイデアル $J$ は次の九式で生成される。

$$
\begin{aligned}
 &ub-3es+ce(6b-5d)/42,\quad ud+2es+2cde/21,\quad uc,\quad sc,\quad s^2,\\
 &sb-2cd^2/7,\quad sd+cd(5d-2b)/42,\quad cd(2b+7d),\quad c^2d.
\end{aligned}
$$

$J+(u^2,us)$ を法として八次多項式の双ベクトルを構成し、自己括弧の全係数が消えることを検査した。さらに $u$ を反転した曲線の一次変形を使うと $(u^2,us)(A/J)$ 上で単射となる。これで残余式が全て $J$ に入ることが分かる。逆包含は三次までの線形代数による。準素分解の六項から、埋め込まれた素イデアルは $(u,s,c,d)$ と $(u,s,c,b,d)$ の二つに確定する。

[検証器](../scripts/verify_fivefold_b_minus_four.py)は有理数上で法方向の選択、像の消去、多項式族、軌道の同定と準素分解の共通部分を再計算し、[証明書](../certificates/fivefold_b_minus_four.json)と照合する。証明書の coefficients にある二十七項に定数項 $Q$ を加えると、上記の八次多項式が復元できる。

    python scripts/verify_fivefold_b_minus_four.py
