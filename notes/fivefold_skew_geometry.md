# 非対称二トーラス八成分の有理Poisson幾何

2026-12-08 / v0.43

## 確定した範囲

族は [T*型8成分](fivefold_skew_torus.md) の `Qj(u,v,w)` を使う。
全一般族で有理中心、明示した稠密開上の葉、有理Darboux対の有無を決定した。
第六・第七族については全複素パラメータを被覆する。
これらは全126 Euler方向で認証済みの族の幾何であり、全成分尽性や射影境界の全葉とは別の結果である。

以下 `β=v−2w`、標準チャートの三つのminorを

```text
Δ=ac−b², Γ=ae−bd, Ξ=be−cd; bΓ−dΔ=aΞ
```

と書く。七成分は指定開が正確に対数PoissonトーラスGm5となる。

| j | パラメータ範囲 | 全有理中心 | 指定開の葉 | 有理Darboux対 |
| --- | --- | --- | --- | --- |
| 1 | uv≠0 | w≠0ならC、w=0ならC(X) | 指数ファイバー、解析的C²×C*×(C\{0,1}) | 可換な二組あり |
| 2 | w(v+3w)≠0 | C((uΔ−(v+3w)d)²/(bΓ)) | Gm4 | なし |
| 3 | β≠0 | θ=(v+2w)/βの算術による | 下記 | なし |
| 4 | β≠0 | θ=v/βの算術による | 下記 | なし |
| 5 | wβ≠0 | C((uΔ−βd)²/(aΞ)) | Gm4 | なし |
| 6,7 | β≠0 | θ=2v/βの算術による | 下記 | なし |
| 8 | vw(u−w)≠0 | C((vd+(u−w)Δ)³/Γ²) | Gm4 | なし |

算術的な四族では、θ∉Qなら中心はC、全ての開上の葉はZariski稠密で、
葉の内在的な解析多様体はC×(C*)³。
θ=m/n（既約、n>0）なら原始単項式の中心C(h)を持ち、各非零ファイバーがGm4となる。

## 再開用の対数座標

j=2,3,4,5は `N=uΔ−δd` と置き、共通に

```text
(A,B,X,H,L)=(N/c, b, ac/b², N/(ac), N²/P)
```

を用いる。定義域は `abcNP≠0`。

| j | δ | P |
| --- | --- | --- |
| 2 | v+3w | bΓ |
| 3 | β | uΔ²−βbΓ |
| 4 | β | ΔN+βbΓ |
| 5 | β | aΞ |

j=3,4の中心は、θ=m/nのとき `C(A^n L^m)`。

j=6,7は `N=uΔ−βd`、`P6=ucΔ+βΞ`、`P7=ucΔ−βbe` とし、

```text
(A,B,X,H,L)=(a,b,Δ/b²,N/Δ,aPj/(ΔN))
```

を使う。定義域は `abΔNPj≠0`。θ=m/nなら中心は `C(A^n H^m/L^n)`。

j=8は `γ=u−w, N=vd+γΔ` とし、

```text
(A,B,X,H,L)=(a,Γ/d,Γ/(ae),vd/N,d²N/(γa²e²))
```

を使う。定義域は `adeΓN≠0`。中心は `C(L/(X²H²))`。
全逆写像と全括弧表は原稿・証明書に置き、ここでは重複させない。

## 加法・対数混合型

j=1、uv≠0では `abcΔ≠0` 上で

```text
X=Δ/c, B=Δ/b, S=ac/b²,
L=2d/Δ−(u+2v)bΓ/(vΔ²), Y=−2vaΞ/(uΔ²)
```

と置く。標的は `Gm_X×Gm_B×(A1\{0,1})_S×A1_L×A1_Y`。
非零括弧は `{X,B}=4wXB, {B,L}=uB, {S,Y}=−2vS` のみ。
全葉は `X exp(4wL/u)=κ≠0` の連結ファイバーであり、w≠0ならY5にZariski稠密。
`(−L/(uB),B)` と `(Y/(2vS),S)` が可換な二Darboux対となる。
標的でS=1を除く必要があるため、この開を全Gm3×A2としない。

## 第六・第七族の全パラメータ

両族に対して次表が全複素パラメータを尽くす。

| 条件 | 一般階数 | 全中心 | 有理Darboux対 |
| --- | --- | --- | --- |
| β≠0 | 4 | 上記の算術的中心 | なし |
| β=0,u≠0,w≠0 | 4 | C | 二組あり |
| β=w=0,u≠0 | 4 | C(Δ/c) | 二組あり |
| β=u=0,w≠0 | 2 | C(ac/b²,d/b²,ae/b³) | なし |
| u=v=w=0 | 0 | 全有理関数体 | なし |

β=0,u≠0では同じ `X,B,S` に `L=d/Δ, Y=aΞ/Δ²` を取り、
非零括弧は `{X,B}=4wXB, {B,L}=−uB, {S,Y}=−2uS`。
葉は `X exp(−4wL/u)=κ` のファイバー。
β=u=0,w≠0では `(a,b,ac/b²,d/b²,ae/b³)` の非零括弧が `{a,b}=4wab` のみで、
`abcde≠0` の葉はGm2となる。
したがって v=2w でDarboux有無が変わることは、安定化群が同時に跳ぶことを意味しない。

第七族の β=0 には、全 Euler テンソルの恒等式

```
Q7(u,2w,w) = Q6(u,2w,w) = Q1(-2u,u,w)
```

を用いる。共通係数は
`u(-2E11+E21)+w(E19−2E45−5E52−E62−E77−3E82+2E93+E95)`。
全126係数を Q[u,w] 上で比較し、パラメータの除外・群作用・スカラー補正は不要である。
従って中心・葉・Darboux対の第六族 β=0 の全分類を、同じ座標のまま第七族へ移せる。
第七族の β≠0 は既存の対数座標で被覆されているため、全パラメータが尽くされる。

## 証明の所在・未決点

正本は [主原稿の該当節](../papers/sections/fivefold-skew-geometry.tex)。

- `prop:fivefold-skew-log-charts`：全逆写像付きの七トーラス開。
- `lem:fivefold-log-torus-centre`：整数核による中心と、Laurent定数項によるDarboux障害。
- `thm:fivefold-skew-log-centres-leaves`：七族の全中心と指定開の葉。
- `prop:fivefold-skew-additive-charts`：j1とj6の例外層の混合型。
- `thm:fivefold-skew-six-all-parameters`：j6の全パラメータ。
- `cor:fivefold-skew-seven-all-parameters`：全Euler境界恒等式によるj7の全パラメータ。

有理中心の尽性は対数行列の整数核、または `η∂L−4wX∂X` の有理定数体の証明による。
有限次数のCasimir探索で尽性を代用していない。
対数Poisson体のDarboux障害は既知の一般結果であり、Goodearl--Launois (2011)
§5、Proposition 5.2(a)、Corollary 5.3を引用する。
[一次資料](https://www.numdam.org/item/BSMF_2011__139_1_1_0.pdf) の該当命題・系を2026-12-08に確認した。
中心の整数核の一般論やこのDarboux障害自体を、本研究の新しい結果として扱わない。
射影境界の全葉、第六・第七族以外の六族の除外パラメータの全分類、成分境界の全局所環は未決。
G/H表示族同型は別の担当節へ接続し、Poisson有理同型と大域同型を混同しない。

## 再現

```sh
python3 scripts/verify_fivefold_skew_geometry.py --write
python3 scripts/verify_fivefold_skew_geometry.py
```

[検証器](../scripts/verify_fivefold_skew_geometry.py) と
[証明書](../certificates/fivefold_skew_geometry.json) は全八族の全十括弧、全逆写像、
定数対数行列の核・非零小行列式、三Casimir、二混合型の第一積分とDarboux対、
第六・第七族の共通境界の全126 Euler恒等式を厳密に照合する。
中心の尽性、葉の解析的同型型・稠密性、Darboux対の不存在には本文の証明を用いる。
