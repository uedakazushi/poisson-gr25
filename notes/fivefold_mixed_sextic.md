# 六次の評価像を持つ十四次元二成分の形式枝

2026-12-15 / v0.78

[第十七行の一般長二の成分](fivefold_mixed_double.md) $D_{17,5}$ と [B 型第四の一般正則成分](fivefold_b_constants.md) は、同じ六次超曲面 $Y=V(\Psi)$ を通常定数交叉に持つ。[命題と証明](../papers/sections/fivefold-mixed-sextic.tex) で両被約成分の全定数点での形式枝数を確定した。

- $q\in\Omega_8$ かつ $(p_1^2-4p_0p_2)(q)\ne0$ なら二枝。$q_*$ はこの場合に属する。
- その他の $q\in Y$ では一枝。

$D_{17,5}$ では表示の三変数と群の十五変数を使う。水平二次形式の根の選択を表す $s$ は、変換行列の第一行から一意に戻る。評価を幾何一般点に固定すると表示側は九変数で有理であり、成分の一般評価ファイバーは幾何整である。従って [六次超曲面の正規化](fivefold_brho_constants.md) による判定が使える。同じ超曲面を持つ既知の十五次元成分と合わせ、三成分はそれぞれ $q_*$ で二枝を持つ。

[検証器](../scripts/verify_fivefold_mixed_sextic.py) は Euler 表示からの評価、正規化、逆算に使う行列式を検査し、[証明書](../certificates/fivefold_mixed_sextic.json) と照合する。

    python scripts/verify_fivefold_mixed_sextic.py
