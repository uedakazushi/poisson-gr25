# Ω₈ の一般評価で q を 1 に固定した切片の十六曲面

2026-12-15 / v0.75

[主原稿の命題と証明](../papers/sections/fivefold-omega8-surfaces.tex) は [正模型](fivefold_omega8_model.md) の幾何一般ファイバーを扱う。$q=1$ の切片の被約既約成分は [三次元のグラフ](fivefold_omega8_polar.md) と **十六個の有理曲面** で尽きる。座標 $e$ を $e=(\kappa-1)\varepsilon$ と書くと各曲面の一般点は次のように分かれる。

| 一般点の条件 | 曲面 | 個数 |
| --- | --- | ---: |
| $z=0$ | Z2, Z3, Z4, Z6, Z9 | 5 |
| $z\varepsilon\ne0$ | P1, P2, P3, P6 | 4 |
| $z\ne0,\ \varepsilon=0,\ n=t=0$ | E1, E2, E3 | 3 |
| $znt\ne0,\ \varepsilon=0$ | E4, E5, E7, E8 | 4 |

Euler 倍率を戻すと各次元が一増える。位数三の元は各閉包を保つ。鏡映 $\iota$ は P, E の十一曲面の閉包と $P_{\rm pol}$ を保ち、Z の五曲面からは $q=0,\ z\ne0$ に一般点を持つ五成分が加わる。従って正模型で二つの端の座標がともには消えない部分に会う成分は四次元が一つ、三次元が二十一個ある。この数え上げは評価を固定した正模型での結果である。全 Poisson スキームの既約成分への帰属や重複度は別途判定する。

## 網羅性の証明

[端の座標の消去](../scripts/verify_fivefold_omega8_polar.py) で得る有理数係数の二十六式を使う。$z\varepsilon\ne0$ では $z=nt$ であり、$H=h/n=s/t$ が $-1/2$ なら三次元のグラフに属する。$z\ne0,\ \varepsilon=0$ で $n,t$ の一方だけが消える場合は単元の剰余が零となって排除できる。$znt\ne0,\ \varepsilon=0$ では $(2H+3)(n^2-zt^2)$ の剰余が零になる。

これらの分割から残る五つの場合で、代入後の必要式が生成するイデアルを $I$ とし、その場合に使う各グラフの閉包イデアルの共通部分を $J'$ とする。各行の開条件を $g\ne0$ と書く。$I\subset J'$ と、$J'$ の各標準基底元 $F$ について $(gF)^b\in I$ を厳密に検査すると、開集合上で両イデアルの幾何的零点集合は一致する。

| 場合 | 条件 | $g$ | $b$ | グラフ |
| --- | --- | --- | ---: | --- |
| Z | $z=0$ | $1$ | 3 | Z1 から Z9 |
| P | $z=nt$ | $nt\varepsilon(2H+1)$ | 1 | P1, P2, P3, P6 |
| J | $\varepsilon=n=t=0$ | $z$ | 1 | E1, E2, E3 |
| K0 | $\varepsilon=0,\ H=-3/2$ | $ntz$ | 1 | E4 |
| K1 | $\varepsilon=0,\ n=rt,\ z=r^2$ | $rt$ | 2 | E5, E6, E7, E8 |

補助グラフ Z1, Z8, E6 は三次元のグラフの閉包に含まれる。Z5 は E4 の、Z7 は P2 の特殊化である。これら五つも含めた全二十二グラフで、Euler 倍率による分母の消去後に全百六十八式を検査し、復元した百二十六係数から自己括弧と垂直条件の二つの Pfaffian が多項式として零になることも検査する。開集合で成立するこれらの恒等式は閉包上でも成立する。

## 再現

    OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_omega8_surfaces.py

[検証器](../scripts/verify_fivefold_omega8_surfaces.py) は共通模型の再生成から始め、Singular で閉包イデアルの消去と共通部分、剰余を計算し、SymPy と python-flint で有理式の置換と多項式恒等式を検査する。[証明書](../certificates/fivefold_omega8_surfaces.json) に変数順、各グラフの自由変数と分母、剰余検査の結果、復元に使う Euler 倍率と全係数のハッシュ値を記録した。通常実行は再計算と照合を行う。

他の検証器から利用する関数について、`families()` は記号と $(A,B,n,t,h,s,\varepsilon,z)$ の組を返す。記号 POL が三次元のグラフを指す。式中の変数名 `e` は $\varepsilon$ を表す。`param(coords)` の第四返り値は倍率を掛ける前の $(a,c,d,u,v,A,B,n,t,h,s,e,f,q,z,y,\kappa)$ で、この $e$ は元の座標 $(\kappa-1)\varepsilon$ である。
