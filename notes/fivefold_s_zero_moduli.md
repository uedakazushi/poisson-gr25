# 十八次元成分の大域同型・全安定化群・有理商体

2026-12-12 / v0.62

証明の正本は [公表用原稿](../papers/sections/fivefold-s-zero-moduli.tex)。
[六パラメータ族](fivefold_s_zero_component.md) の二点を比較する。
G は全自己同型群、H は非零スカラーも許す群。葉と有理中心は [幾何](fivefold_s_zero_geometry.md) を参照する。

## 全ての同型行列

両点で次を仮定する。Δ=t-cu の非消失や Lie 核の仮定は要らない。

~~~text
k=d/(t+1), (t²−1)(1+ku)(t+ku)≠0.
~~~

根基に沿う射影 Y5 ⇢ LG(2,4) の各 fiber 上で、水平三括弧の線形部分が階数二未満となる基底点は、e0,e3,e4 をそれぞれ含む三直線の和になる。e4 の直線だけが他の双方に交わる。従って e4 の方向を保ち e0,e3 を置換する行列だけを比較すればよい。残る根基への shear は {X′,Y′} で制限できる。

g∗Π=λΠ′ を満たす全ての行列は以下で尽くされる。行列添字は 0 始まり、w は e0,e3 上で行列 [[0,1],[−1,0]]、他で恒等とする。

~~~text
g = diag(L,1,ρ,O,LO) U41(v) (I+s e21) w^ε,     LOρ≠0, v 任意,
(f,h,A,B)=(1,t,a,b) if ε=0,  (t,1,−b,a) if ε=1,
n=f−us≠0, (k+s)n=(−1)^ε k,
t′=(h−us)/n, k′=ρ(k+s), c′=ρ(c−(t+1)s+us²)/n,
u′=u/(ρn), a′=ρOA/n, b′=ρLB/n, d′=(1+t′)k′, λ=nLO/ρ.
~~~

G 同型ではさらに λ=1。安定化群では常に ε=s=0 で、(u,k,c)≠0 なら ρ=1、a≠0 なら ρO=1、b≠0 なら ρL=1 が全条件。特に ab≠0,(u,k,c)≠0 なら全 G/H 群は U41、ab≠0,u=k=c=0 なら G 群の対角部分は μ3 となる。

## 一般商体

さらに abu≠0 として次を置く。

~~~text
T=(1+t+2ku)/(1−t), B=ku/(1−t)², C=(t−cu)/(1−t)², D=abu³/(1−t)⁶.
~~~

H 同型は C の一致かつ (T,B) の同時符号を除いた一致、G 同型は C の一致かつ (T,B,D) の同時符号を除いた一致に同値。T=0 もこの判定に含む。商体は H で ℂ(T²,B/T,C)、G で ℂ(T²,B/T,C,D/T) となる。

## 再現と範囲

[検証器](../scripts/verify_fivefold_s_zero_moduli.py) は [Euler 由来の十括弧](../certificates/fivefold_s_zero_geometry.json) と照合し、四チャートの水平係数・両向きの残差・不変量の変換則と [全葉](../papers/sections/fivefold-s-zero-leaves.tex) の主要恒等式を記号的に確認する。Python 3 と SymPy を用いる。

~~~sh
python scripts/verify_fivefold_s_zero_moduli.py --write
python scripts/verify_fivefold_s_zero_moduli.py
~~~

[証明書](../certificates/fivefold_s_zero_moduli.json) の生成と通常照合を実行済み。全群の尽性・商体への降下は本文の証明による。除外パラメータは [全表示族の同型と全群](fivefold_s_zero_full.md) で解決した。表示族の飽和外の全特殊軌道は未決である。
