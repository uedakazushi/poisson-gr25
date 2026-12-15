# 第90平面の Lie 代数の三型と第89平面の複体

2026-12-15 / v0.96

[九十一平面](fivefold_projective_planes.md)のうち最後の二枚について、一般点の直線安定化群の極大トーラスが一次元で、その直線への作用が非自明となる全 Poisson 既約成分を考える。二組のシンプレクティック対を交換したチャートで扱う。

## 第90平面

この平面に支持を持つ双ベクトルはチャートで一次斉次である。一次関数の Lie 代数を $\mathfrak l$ とすると、一般点で必ず

$$
H^2(\mathfrak l,\mathbb C)=0,\qquad
\dim[\mathfrak l,\mathfrak l]=4
$$

となる。定数方向のコサイクルで実際に Poisson 直線ができ、軌道の定数方向はコバウンダリだけなので、極大なら二次コホモロジーが消える。

可換化が二次元以上あれば、独立な指標 $\chi,\eta_0$ から $d\eta_{j+1}=\chi\wedge\eta_j$ を帰納的に解ける。$\chi(t)=1$ とすると、$\mathcal L_t$ が $\mathfrak l^*/\mathbb C\chi$ 上に任意の長さの鎖を生じるため矛盾する。残る完全 Lie 代数も二次コホモロジーが消えない。

導来代数が可換な場合は、その消滅指標の四つの軌道に分ける。最初の二つではより大きなトーラスがあり、最後の二つでは二次の大域双ベクトルを加えた横断直線がある。

従って一般 Poisson 階数は4であり、次の三型のみが残る。

| 型 | 導来代数 | 条件 |
|---|---|---|
| 非可解 | $\mathfrak{sl}_2\oplus\mathbb C$ | 全体は $\mathfrak{sl}_2\oplus\mathfrak{aff}_1$ |
| 二段冪零の拡大 | $[u,v]=z$ と中心の元 $h$ | $\alpha\beta\gamma(2\alpha+\beta)(\alpha+2\beta)(\alpha+\gamma)(\beta+\gamma)\ne0$ |
| 三段冪零の拡大 | $[u,v]=z,\ [u,z]=h$ | $\alpha\beta(3\alpha+\beta)(\alpha+2\beta)\ne0$ |

可解な場合は導来代数に一元を加え、その随伴作用が可換化上に誘導する固有値を使う。二段冪零の場合は中心を法とした二次元商上の固有値を $\alpha,\beta$、中心を括弧の像で割った直線上の固有値を $\gamma$ とする。三段冪零の場合は $u,v$ の順で対角成分を $\alpha,\beta$ とする。

これら三型と指標の四軌道による十二系に絞った。一次係数の50成分に課す十五線形式と基底変換の条件を[原稿](../papers/sections/fivefold-plane-ninety.tex)と[証明書](../certificates/fivefold_plane_ninety.json)に記した。基底変換は表示を作るための変数であり、自己同型での同一視には [中央化群による判定](fivefold_plane_seventeen.md) を使う。

## 第89平面

チャートの $(d,e)$ 平面上の階数3の Lie algebroid となり、アンカーが零のものを除ける。また、三方向の並進、五つの重み4の双ベクトル、三方向の三ベクトルからなる複体が中央で完全になる必要がある。二つの微分の階数は $(2,3)$ または $(3,2)$ である。

以上は一般点に対する必要条件である。第90平面は後続の [指標 p₀・p₁](fivefold_plane_open.md) と [指標 p₂・p₃](fivefold_plane_closed.md) で決定した。第89平面も [三次の例外](fivefold_plane_fermat_fibers.md)、[二次](fivefold_plane_quadratic.md)、[高々一次](fivefold_plane_affine.md) を合わせて確定した。

## 再現

リポジトリ直下で次を実行する。

~~~sh
python scripts/verify_fivefold_plane_ninety.py
~~~

[検証器](../scripts/verify_fivefold_plane_ninety.py)はチャート変換、十五線形式、可換導来代数の四つの場合の階数、複体の第二微分を再計算する。
