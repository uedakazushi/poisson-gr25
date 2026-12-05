# Gr(2,5) の Poisson 構造：現行研究ノート

2026-12-06 / v0.1

本文に証明のある内容は `papers/poisson-gr25.tex` のラベルを参照する。本書は未解決の核心、今後有効な構成、誤った尽性を避けるための障害をまとめる。

## 1. 分類対象を分ける

- 全 Poisson スキーム：W=H⁰(∧²T), dim252 上の Jacobi 零点スキーム。
- 固定最大トーラスTの固定点スキーム：12個のA⁷の被約和。
- 最大トーラスを一つでも安定化群に持つ構造：G·L。閉包が27次元成分C_st。
- 同型分類：PGL5軌道。スカラー倍を割る場合は別途G_mを明示する。
- 一般階数2/4/6の層：成分と同じ分割ではない。C_st自身に階数2と4がある。

現時点の四成分を全成分と呼ばない。有限次元の方程式を与えることと、既約分解を決めることを区別する。

## 2. 二つの全候補表示

`prop:action` と `prop:phi-isom` より

- W≅∧²sl5/δ(sl5)。dim∧²sl5=276、核24。Jacobiの標的H⁰(∧³T)は1248次元、∧³sl5からの核は776。
- W≅∧⁵H⁰(O1)、dimH⁰(O1)=10。後者はEuler contractionをPlücker埋込へ制限して得る。

前者はr-matrix、Lie作用、weight分解に適する。後者は線形系、葉、楕円曲線の基底軌跡に適する。全rank2の尽性を後者の可分解元だけで主張してはいけない。

## 3. 全階数2＝線形系の錐、は偽

純Cartanの非零可分解元ρ(H1∧H2)はrank2 Poissonだが、C_ratに属さない。C_ratの非零T固定元は5頂点のHamiltonian cycleに対応する12直線だけであり、純Cartan部分との交わりは0である（本文 `prop:intersection` の証明）。

より幾何的には、一般の複素2平面a⊂hで、非零整数characterがa上恒等的に零にならないものを取ると、葉は一般4次元T軌道にZariski稠密となる。C_ratでは4個の有理Casimirがあり葉の閉包は2次元。代数可積分性が区別する。

## 4. 標準成分と有理写像成分の接点

`prop:intersection` のπ_*は5個のcyclic Plücker座標による線形系の点で、Φ(cycle)=π_*/2。C_rat∩G·LはG·Cπ_*、次元21。閉包C_stとの交わり全体は未確定。

cycle基底曲線は、残る座標(A,B,C,D,E)=(p13,p14,p24,p25,p35)において

```
AC=AD=BD=BE=CE=0
```

で表される。5本の座標直線が円状に接続するKodaira I5型の五角形である。一方、一般の5次元線形系では滑らかな楕円normal quinticが基底となる。一般fiberの閉包は次数5del Pezzo面で、その反標準楕円曲線を除いたものが一般葉。

この記述をHua–PolishchukのFO構造と自動的に同一視しない。FO側のmiddle termはrank3, degree5であり、Poisson tensorの構成そのものが異なる。

## 5. 単矢印型とその先

本文 `def:arrow-families` はQ_adj=ρ(E21)∧ρ(E23)、Q_dis=ρ(E21)∧ρ(E34)による二つの5次元線形族を明示する。全self/mixed Jacobiを整数で確認し、全252方向の接空間から25次元成分性を得た。

一般安定化群の連結成分は、それぞれcharacter

```
(-1,2,-1,0,0),   (-1,1,1,-1,0)
```

のkernelである。原典のr-matrix自体のstabilizerが、そのままGrassmannian上の像のstabilizerになるとは限らない。本稿は像のLie微分を直接計算している。

次はA4のnilpotent isometric partial mapsを列挙し、Cartan制約と根の列を生成する。通常のBD分類は非退化対称部分を持つr∈g⊗gについての分類で、Grassmannianの全Poisson構造の分類ではない。像の核δgを忘れない。詳細な正規化は文献ノートに記す。

## 6. 最小twistと除数因子付きの構造

Cauchy分解から∧²T(-1)の一方の直和因子はSym²Qであり、H⁰(Sym²Q)≅Sym²V。rank1のq=v²は、直線Cvに沿う有理写像Gr(2,V)⇢Gr(2,V/Cv)のrank2分布を与える。そのdeterminantはO1なので、任意のs∈H⁰(O1)により全局rank2 Poisson tensorが得られる。

これはBenedetti–Kuster–Muniz2026 Theorem5.1の最小次数foliationと比較する。係数の射影像、C_st/C_ratへの包含、全体での成分性は未決定。最小twistはΩ⁴(4)でありΩ⁴(5)ではない。

## 7. 成分性の判定法と証明の限界

既約なd次元族の像の閉包Z⊂Pois(X)について、ある点で

1. 族＋G軌道の微分に非零d次小行列式がある。
2. 全252方向のJacobi微分に非零(252−d)次小行列式がある。

なら、その点で局所次元＝接空間次元＝dとなりZは全Poisson schemeの既約成分である。非零mod pの小行列式はQ上の非零性を証明する。有限体でのrank値だけからQ上のrank上界を推論しない。

`certificates/components.json` は全入力と行列添字を保持する。本文の明示族・次元上界・Jacobi恒等式と一緒に用いる。計算証明書だけで族の尽性・全成分数・形式化済みを主張しない。

## 8. 次の研究で優先する比較

- 楕円FO構造を具体的に表示し、一般rank、stabilizer、全Jacobi tangentを計算する。
- generic stabilizerの違い、generic rankの違い、明示的な退化因子を使って候補成分を区別する。同じ不変量であることは同じ成分の証明ではない。
- C_stの境界・C_ratとの交点を、pentagonの平滑化と退化曲面から説明する。
- `notes/literature.md` のBFM23、BKM26、HP25訂正、LM26、LV26と照合し、既知一般論からの帰結と本稿固有の成分性を分ける。
