# 加法群固定十七次元成分の全同型と有限商

2026-12-07 / v0.27。
証明の正本は `papers/sections/fivefold-affine-moduli.tex`、
`thm:fivefold-affine-full-moduli` と `prop:fivefold-affine-zero-t-center`。
対象の五パラメータ族と全成分性は `notes/fivefold_affine_nonintegrable.md` にある。

## 全同型を決定した範囲

`kappa=q−p` として **p q t kappa≠0** の全点を扱う。
五族のパラメータ変更だけでなく、全 `G=Aut(Y5)` および `H=G×Gm` による同型を尽くした。
全Poissonスキームの局所環や他成分との特殊交叉がこの開集合で一様であるとは主張しない。

| 同型群 | 完全不変量 | 正規形の残余作用 |
|---|---|---|
| H | D=(q−p)/t、Z=(p+q)²/t² | pi(P,Q,0,1,0)、(P,Q)↦(−Q,−P) |
| G | D=(q−p)/t、A=t(p+q)、B=t⁴ | pi(p,q,0,t,0)、(p,q,t)↦(i q,i p,−i t) |

H同型類は `{D≠0, Z≠D²}`、G同型類は `{DB≠0, A²≠D²B}` でパラメータ化される。
H正規形への変換は有理的で、平方根の選択を必要としない。

**全G安定化群はこの開全体でGa。**
全H安定化群は `p+q≠0` でGa、`p+q=0` で `Ga⋊mu2` である。
後者のmu2はGaに反転で作用し、Hのスカラー因子への射影は `{1,−1}`。
一般の有限安定化商は自明となる。

## 必要性を与える幾何

根基線を割る全G同変な射影 `Y5 ⇢ Q3` 上で、全族は
`sigma=∂a∧∂c` を誘導する。Q3を `FZ=AC−B²` と書く。
`A≠0` の座標 `(u,v,w)=(B/A,Z/A,F/A)` では

`sigma=−v(u∂u+v∂v)∧∂w`。

従って `Z=0` が唯一の一次零因子であり、全同型は標準big cellを保つ。
全自己同型群の大域行列表示から、その作用は

`S' = P S P^T + R0, v' = rho v P^T + eta S' + zeta`

で尽くされる。bがCasimirなのでPは対角または反対角。
`{b,d}={b,e}=1` の両係数を合わせると対角二値が等しくなる。
`p q≠0` と四つの混合括弧から、a,cの平行移動とfiberの線形平行移動が消える。
この必要性は、一般安定化群の単位成分がGaであるという一般性を仮定しない。

残る全作用は

```
Phi+ : (a,b,c,d,e) -> (h a,h b+beta,h c,h d+delta,h e+epsilon)
Phi− : (a,b,c,d,e) -> (h c,h b+beta,h a,−h e+delta,−h d+epsilon)
```

で、Poisson倍率は `h²`、`−h²`。全て実際の大域自己同型である。
パラメータ作用は

```
(p',q')=(p/h,q/h) または (−q/h,−p/h),  t'=t/h,
s'=s/h+2t kappa beta/h²,
gamma'=gamma−s beta/h−t kappa beta²/h²−t(epsilon−delta)/h.
```

H正規形には `h=t, beta=−s/(2kappa), delta=0,
epsilon=gamma+s²/(4kappa t)` を取る。
G正規形には `h=1, beta=−s/(2t kappa), delta=0,
epsilon=gamma/t+s²/(4kappa t²)` を取る。

## t=0 境界

全p,q,s,gammaで

`f0=e−d+(q−p)ac+s b²/2+gamma b`

が多項式座標Casimirとなり、**全有理中心はC(f0)**。
`D=d+pac` とすると `(a,c,b,D,f0)` は多項式座標で、
非零括弧は `{a,c}={b,D}=1` だけである。
各チャートfiberはA4で一枚の葉となる。
この中心の主張にはp q(q−p)非零条件は不要。
t≠0での中心Cと、t=0での中心C(f0)を区別する。

## 再現と残る範囲

```sh
python scripts/verify_fivefold_affine_moduli.py
```

`--write` で証明書を再生成する。SymPyのみを使い、通常照合でも全恒等式を再計算する。
証明書は `certificates/fivefold_affine_moduli.json`。

一般重複度15とHilbert関数(1,4,7,3)は `fivefold_affine_thickness.md` による。
除外した `p q t(q−p)=0` の全同型・有限商、特殊パラメータの全局所層、
境界の全通過成分はここでは未決として残す。
