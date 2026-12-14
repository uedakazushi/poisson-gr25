# 三つの六次元グラフの因子上での垂直条件付き局所環

2026-12-14 / v0.72

[三つの十六次元成分](fivefold_qstar_unipotent.md) に対応する [正模型の三グラフ](fivefold_qstar_rank_one.md) を B₁、B₂、B₃ とする。全 Jacobi 式に垂直二 Pfaffian の全係数を加えたスキームを調べ、**他の全 Poisson 成分が垂直条件を満たすなら、x₁₈ 非零開で各 Bᵢ との交叉は正模型上で次元四以下** と証明した。

x₁₈ = 1 に規格化して (a,b,c,d,e,f) = (x₀,x₉,x₁₅,x₁₇,x₁₉,x₂₀) とする。g₁ = 2a+b+f²、g₂ = e−f、g₃ = c とおけば規格化された各グラフの式は gᵢ = 0 である。

| グラフ | 垂直条件を加えた全微分の一般階数 | 110次小行列式の最大公約元 | 重み付き次数 |
| --- | ---: | --- | ---: |
| B₁ | 110 | g₂g₃ | 5 |
| B₂ | 110 | g₁g₃ | 7 |
| B₃ | 110 | g₁g₂ | 6 |

[原稿の定理と証明](../papers/sections/fivefold-qstar-u-divisors.tex) では、二つのグラフの交叉上で接次元が増えることから表示の二因子を得る。逆に、各自由変数をその重みに応じた次数の一変数多項式で置き換え、法31の多項式行列を簡約する。最高次係数の点で階数110を検査しているので、上表の次数が標数零での上界になる。

交叉に対応する各因子は一乗である。これを使い、その復元像の一般閉点で垂直条件付きスキームの完成局所環は C[[z₁,…,z₁₅,x,y]]/(xy) となる。垂直条件を外した全 Poisson 環では第二グラフの一般点に既に二重構造がある。今回の結論は x₁₈ 非零開の各因子の一般点を扱う。

[検証器](../scripts/verify_fivefold_qstar_u_divisors.py) は [Jacobi と Pfaffian の双線形形式](../scripts/fivefold_vertical_jacobian.py) を構成して、各グラフの Pfaffian 恒等式、重みと法31の曲線上の計算を [証明書](../certificates/fivefold_qstar_u_divisors.json) と照合する。

    OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_u_divisors.py
