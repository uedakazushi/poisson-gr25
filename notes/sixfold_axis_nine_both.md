# 第九軸で正負のウェイトが共存する場合

2026-12-15 / v0.87

$X=\operatorname{Gr}(2,5)$ 上の一般階数六、退化因子が二成分で対数的標準な Poisson 構造について、第九軸 $(-1,1,0,0,0)$ が固定する全解を決定する。[第九軸の標準形](../papers/sections/sixfold-axis-nine.tex) の $p_1,p_2$ が同型と非零倍を除く全解である。いずれも次数分割は $(1,4)$ であり、$(2,3)$ は現れない。

## 行列の合同による消去

[証明](../papers/sections/sixfold-axis-nine-both.tex) では二次因子の候補を選ぶ作業を省ける。大セルで係数次数により $\pi=M+P+N$ と分けると、定数項 $M$ と四次項 $N$ は三次正方行列で表示できる。[前段の定理](../papers/sections/sixfold-axis-nine-quadratic.tex) により、両方が非零で $M$ の係数行列の階数が二以上の場合を調べる。

四次項の行列 $A$ を合同変換で整理する。$K_A$ を $N$ と可換な二次項の空間とすると、Jacobi 式から $[M,N]$ は $K_A$ 内の二元の括弧の線形包に入る。これで $M$ の候補が絞られる。

- 二つの一変数族は多項式の核と小行列式を用い、例外値を含めて全て消去する。
- 定数十一組のうち、六組で $M$ の係数行列の階数が一以下となる。三組で非零ウェイトが全て正になる表示に移せる。
- 最後の二組では七変数五式の Jacobi イデアルを得る。軌道微分から選んだ三列の全三次小行列式がこのイデアルに入り、連結安定化群が一次元という条件に反する。

## 照合

[検証器](../scripts/verify_sixfold_axis_nine_both.py) は SymPy、python-flint、Singular を用いる。`python scripts/verify_sixfold_axis_nine_both.py` で [証明書](../certificates/sixfold_axis_nine_both.json) と照合し、`--write` で再生成する。証明書には十一組の核次元と定数項の許容空間、二つの一変数族のピボットと小行列式、例外値での階数を記録した。
