# 直線と平面の座標支持から全成分の候補を減らす

2026-12-15 / v0.81

[証明](../papers/sections/fivefold-projective-planes.tex) の対象は、一般点で $\mathbb Cx$ の安定化群の最大トーラスがこの直線に非自明に作用する全既約成分である。$\tau$ はそのトーラスの次元とする。

- $\tau=2$ で [二元形式型](fivefold_projective_roots.md) ならば、解を持つ十本のうち第0行と第2行だけが残る。両者は根基の拡大縮小で固定される。[二直線の判定](fivefold_projective_roots.md) から全成分となるのは第0行の一つである。残る表現はそれぞれ $V_4+3V_2+2V_0$ と $V_3+5V_1$。
- $\tau=1$ では非零切片のウェイト平面592枚のうち、初めに220枚、Jacobi 式を用いた分割を経て281枚を除外した。残る91枚のうち [中央化群が対角トーラスの40枚](fivefold_plane_regular.md) を調べ、全成分を34個に確定した。根部分群を含む中央化群の51枚は [平面の統一番号](fivefold_plane_seventeen.md) で整理した。[残る型と条件](topics/fivefold.md) を参照する。

## 証明書の読み方

[JSON](../certificates/fivefold_projective_planes.json) の binary は各直線で使う横断方向の添字集合。remaining は残った平面の一覧、planes は全平面の記録である。plane の四整数は $iu+jv+kw=m$ の係数 $i,j,k,m$。indices は対応する Euler 添字の全体で零始まり。tree を次の規則で読む。

| 記号 | 判定 |
| --- | --- |
| E | 指定された各方向に Poisson 直線を引けるが、これらの行への無限小作用の射影は全射になり得ない |
| S | 指定された二係数の積は Jacobi 式から零。左の添字、右の添字の順に各々を落とした枝を付す。同一なら一枝 |
| L | 支持のウェイトが共線なので $\tau\ge2$ |
| U | この方法では未決 |

[検証器](../scripts/verify_fivefold_projective_planes.py) は平面を列挙し、内在的な全括弧と十五本の作用行列を使って全ての木を再計算する。各 E の集合にある方向は別々に使える。互いに適合する必要はない。

    python scripts/verify_fivefold_projective_planes.py
