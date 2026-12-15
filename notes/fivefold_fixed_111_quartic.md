# 第19固定平面の非正の層と二元四次式

2026-12-15 / v0.100

[第19固定平面の正の層](fivefold_fixed_111.md) に続き、第三ウェイトが正の8座標が全て零のときを扱う。第三ウェイト零の部分 U に現れる二元四次式を Q(t) = (exp(tL₁₀)P)₆₆ とする。

**Q が零でない場合には新しい全成分は生じない。** ここでの対象は、一般点の直線安定化群の最大トーラスが第19行の S に共役で、点自体を固定する成分である。Q が零でなければ x33 = 2x20 + x60 が必要である。この条件は第三ウェイト零の Jacobi 式に水平変換を施すことで得られる。

根の重複度に応じて三切片を選ぶ。先に U 上の式を分解して12個の閉集合で被覆し、その上で全解を34個の有理グラフの閉包で覆う。追加トーラスで26件、横断曲線で2件を除外した。残る6件は二つの二重根が合流する退化で、より大きな既約閉集合に含まれる。Q が恒等的に零の場合は別の計算が必要となる。

[原稿](../papers/sections/fivefold-fixed-111-quartic.tex)・[検証器](../scripts/verify_fivefold_fixed_111_quartic.py)・[証明書](../certificates/fivefold_fixed_111_quartic.json)

    python scripts/verify_fivefold_fixed_111_quartic.py

SymPy、python-flint、Singular を用いる。通常実行で照合し、--write で再生成する。
