# 元E/F交点の全七法環・全枝・全primary構造

2026-12-08 / v0.44

証明の正本は [fivefold-ef-full-local.tex](../papers/sections/fivefold-ef-full-local.tex)、
主定理 `thm:fivefold-ef-entire-completion`。
原点q、Euler基底、七法N₀,…,N₆と零重み四族Ψは
[既存交点模型](fivefold_ef_intersection_local.md)のものを使う。

## 全完成環

適切な形式座標で、全百二十六方向の完成局所環は

\[
\widehat{\mathcal O}_{\mathcal P_5,q}
\simeq \mathbb C[[s_1,\ldots,s_{12},w,a,c,d,u,v,t]]/J,
\]

\[
J=(cu-av,cv,dv,d^2u,v^2,uv-du^2,dt-du^2,ct,ut,vt).
\]

wは追加の平滑因子である。全次元16、接次元19、HS重複度1、深さ14。
全環は非被約・非Cohen–Macaulayである。
以下のB自由加群の記述では十二軌道因子を除き、B=C[[a,w]]とする。

## 全枝とprimary分解

| 素ideal | 全次元 | 帰属と被約完成環 |
| --- | ---: | --- |
| PZ=(u,v,t) | 16 | 既知Z1、正則 |
| PE=(c,d,v,t) | 15 | 既知E、単枝かつ正則 |
| PF=(c,d,u,v) | 15 | 既知F、単枝かつ正則 |

この三つが全最小素・全通過大域成分である。新しい成分の加算はない。
既存の二実三族の帰属に、今回の全形式枝の尽性と被約完備化の純次元性を合わせることで、
E/Fの被約完成**全体**の単枝性も確定した。

全primary分解は

\[
J=P_Z\cap P_E\cap P_F\cap Q,
\qquad Q=J+(c^2,cd,d^2,u^3,t^2).
\]

QはP=(c,d,u,v,t)-primaryであり、唯一の埋込成分である。
その商のB自由基底は

\[
1,c,d,u,u^2,t,v,du,du^2
\]

の9本。三被約枝の任意の二枝交叉と三枝交叉は同じPで、全次元14の正則部分となる。
これは旧実族B(a,w)=q+aN₀+4wN₁の十二軌道飽和に対応する。

## 全nilradical

N=(v,du)は平方零で、B自由基底はv,du,du²の3本である。
c,d,t,vはNを消し、u·v=du²=u·du、u·du²=0だから

\[
N\simeq B[u]/(u^2)\cdot(du)\oplus B\cdot(v-du).
\]

零化idealは

\[
\operatorname{Ann}(v)=\operatorname{Ann}(du)=(c,d,t,v,u^2),\qquad
\operatorname{Ann}(du^2)=(c,d,t,v,u).
\]

全nilの支持は三枝共通交叉であり、十二平滑因子を戻すと14次元。
既存の閉制限c=d=0で得たnil支持13次元とは対象が異なる。
閉制限の全ideal `(ut,uv,tv,v²,av)` も今回の全idealから再現される。

全法環の標準単項式展開はa,wを係数に一意である。無限形式級数を含むので、
これを有限B自由加群とは呼ばない。a,wが正則列であることと、
次元2の埋込随伴素Pがあることから法環の深さは2、全環の深さは14となる。
nilとQ商はそれぞれ**有限**B自由であり、階数3と9は文字どおりの階数である。

## 全式消去の再開に必要な構造

最終正規化前の七座標を(a,c,d,w,u,v,t)とする。
四零重み族Ψにより37像変数を消去した後、第一重み2/4の像は28/9方向。
第二重みは(−1,0,1,0,1,2,2)である。

全Jacobi係数行は各行そのものが第二重みについて同次であり、
h=adを用いて係数を三変数h,c,wへ圧縮できる。
これはdの反転ではない。検証器は復元後のd指数が非負であることを逐次確認する。
消去pivotは第二重み0、かつh=c=w=0で非零のものに限定する。
共通因子も原点単元だけを除き、a,c,dやwそのものを逆にしない。

重み2の全272係数行を消去すると、全残余は

\[
I_2=\left(cu-\frac{adu}{w+2}-\frac{av}{w-2},cv,dv,d^2u\right).
\]

対応する加群はB上の基底u,du,vを持つ。c,dはdu,vを消し、
c·u=a·du/(w+2)+a·v/(w−2)、d·u=duである。
この有限な加群作用を使って全28像を逆代入すると、重み2テンソルは15 Euler支持に収まる。
本文にはその全係数表を置いた。

重み4の全142係数行から得る全追加残余は

\[
v^2,\quad uv-kdu^2,\quad dt-\ell du^2,\quad ct-ma du^2,
\]

\[
k=-\frac{2(w-2)}{3(w-3)(w+2)},\quad
\ell=-\frac{w-2}{12(w-1)},\quad
m=\frac{w-2}{12(w-3)(w-1)(w+2)}.
\]

9像の逆代入後、重み4テンソルは5 Euler支持になる。
重み6の全17係数はut,vt,du³の三項を生成し、原点の3次小行列式は9/4。
重み8のSchoutenテンソルは恒等的に零である。
du³はdt−ℓdu²とutから従うため、全idealは10生成で足りる。

## w依存を除く座標変換

旧座標で

\[
B_0=1/(w-2),\quad
\gamma=-1/((w-3)(w+2)),\quad
\delta=(w-2)^2/((w-3)(w+2)),
\]

\[
K=(w-2)(3w-8)/(3(w-3)(w+2))
\]

と置き、新座標を

\[
a'=B_0Ka,\quad c'=c-\gamma ad,\quad
v'=(v+\delta du)/K,\quad t'=t/\ell
\]

で定め、d,u,wを保つ。原点のJacobian行列式は3。
全idealが冒頭の定数係数Jへ移り、三つの既知枝の素idealも個別に保たれる。
座標変換の全分母は原点単元である。

## 初期形式だけでは不足した理由

二・三次の初期生成式だけではE側に一般二重構造が残り、既知の正則標本と一致しない。
全式の `dt−du²` と `ut` の相乗的消去が `du³` を生む。
u可逆ではd=0となるためEは一般に被約で、nilは共通交叉へ支持される。
一方du自体は二次初期空間に属さず非零であり、d²u=0からその平方は零になる。
このため全非被約性は枝尽性より先に独立に確認できる。
有限jetの初期行の線形包を、全初期idealや全primary構造と同一視しない。

## 再現と適用範囲

```sh
python scripts/verify_fivefold_ef_full_local.py
```

証明書再生成時だけ `--write` を付ける。
入力は現行Euler/Lie/Schouten計算コードと既存Ψの式であり、探索pickle、Singular、
ネットワーク、過去のチャットは不要。証明書は
`certificates/fivefold_ef_full_local.json`。

検証器は全係数行、全単元消去、残余idealの両包含、正規化、primary交叉、
nilと零化idealを有理数上で照合する。原稿には形式的な一意消去、Nakayama、
準素性、深さ、既知Z1/E/Fへの帰属の証明を置く。
この結果は元E/F交点の全完成局所環を決定する。
他のE/F境界点、全正fiber、五様体の全大域成分の尽性は別の未解決課題である。
