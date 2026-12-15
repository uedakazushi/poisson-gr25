# 二重ウェイトが二つの一次元トーラスの除外

2026-12-15 / v0.86

$X=\operatorname{Gr}(2,5)$ 上の一般階数六の Poisson 構造で、退化因子が二成分、対が対数的標準なら、[一次元トーラスの表](../certificates/sixfold_torus_weights.json) の第5行は連結安定化群にならない。次数分割 $(1,4),(2,3)$ の両方を [同じ証明](../papers/sections/sixfold-axis-five.tex) で扱う。

重みを $(-1,-1,1,1,0)$ に並べる。最後の座標だけを動かす一次元トーラスで不変双ベクトルの空間を分けると、正・零・負の次元は $4,44,4$ である。

- **正負が共存する場合**は対数的標準性を仮定する前に、Jacobi 式だけで射影安定化群の次元が二以上になる。正負の成分は二つの二次正方行列で表せる。ブロックの基底変換と倍率により、十組と一つの一変数族に帰着する。可換な零ウェイト部分の括弧の線形包を調べると、十組のうち八組と一変数族を除外できる。残る二組の軌道微分の最大小行列式は Jacobi イデアルに入る。
- **一方だけが現れる場合**は、[アフィン軌道閉包で対数的標準性が保たれること](../papers/sections/sixfold-lc-affine.tex) を使う。零ウェイト部分の退化因子は四成分か五成分である。連結安定化群の次元を一に下げるのに必要なウェイトの組を [四成分の七軌道](../papers/sections/sixfold-torus-three.tex) と最大トーラス不変の全解で検査する。必要な可換性を課すと零ウェイト部分の Pfaffian が消える。

[検証器](../scripts/verify_sixfold_axis_five.py) には SymPy、python-flint、Singular を使う。`python scripts/verify_sixfold_axis_five.py` で [証明書](../certificates/sixfold_axis_five.json) と照合できる。`--write` は再生成用。証明書は十組の核と括弧の階数、一変数族の十二次小行列式、および極限の標準項が非零となり得る十八個の線形条件を記録する。
