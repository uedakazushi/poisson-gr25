# L/V の被約定数交叉の行列式幾何

2026-12-08 / v0.34

## 確定した内容

[定数交叉の同定](fivefold_constant_intersection.md) の Xi8 を、
七変数の5次元行列式多様体Xと自由なA3の積として記述する。
U=A ξ²+B ξη+C η²、T=t0 ξ³+t1 ξ²η+t2 ξη²+t3 η³に対し、
Xのidealは4×3行列 `[[A,0,t0],[B,A,t1],[C,B,t2],[0,C,t3]]` の全最大小行列式。

- idealは高さ2の素ideal。Xi8は8次元・Cohen–Macaulay・次数6・有理。
- 七変数環上の最小分解は `0→R(-4)^3→R(-3)^4→R→R/J→0`。
- Hilbert級数はXで `(1+2t+3t²)/(1-t)^5`、Xi8では分母 `(1-t)^8`。
- 被約特異集合は U=0 のA7。余次元1なので非正規。
- U≠0上はT=U×一次式を表す階数2ベクトル束。
- U=0でもT任意の点が閉包に入る。ここを文字通りの「UがTを割る」条件から除かない。

## 全正規化と導手

Xの全正規化は、三列を `U=(A,B,C), b=(b0,b1,b2), c=(c0,c1,c2)` とする
3×3階数一行列錐である。写像は

`t0=b0, t1=b1+c0, t2=b2+c1, t3=c2`。

したがってXi8の全正規化は、この行列錐とA3の積となる。
階数一行列環は六変数多項式環の、重み(+1,+1,+1,-1,-1,-1)のGm不変環であり正規。
U≠0では商一次式を一意に復元できるため写像は双有理である。
全正規化環をB、元の環をA、RT=C[t0,t1,t2,t3]と書くと、

```
b1² = t1 b1 - t0 t2 + t0 b2
b1 b2 = t1 b2 - t0 t3
b2² = t2 b2 - t3 b1
```

によりBはA加群として1,b1,b2で有限生成となる。
Uの三係数とb1,b2との六積は全て(U)Aに入る。
従って `(U)B=(U)A` であり、`A=RT+(U)B`。
B/(U)の上の三積式は、b1,b2次数を先に比較すると先頭項b1²,b1b2,b2²を持つモニックGBとなる。
三つのS多項式が零に簡約されるので、B/(U)はRT自由加群で基底1,b1,b2を持つ。
これより

- `B/A ≅ RT(-1)²`。
- 全導手は正確に `(A,B_coordinate,C)`。
- 正規化のHilbert級数はXに対して `(1+4t+t²)/(1-t)^5`。

U=T=0も全記述に含まれる。その上の正規化写像の有限ファイバーは
`Spec C[b1,b2]/(b1,b2)²`、支持は行列錐の頂点一つ、長さ3である。
この長さを全Poisson schemeの一般重複度や形式枝数に流用しない。

## 非零三次式領域の具体座標と三重枝

t3≠0としてR0=C[t0,t1,t2,t3,t3^-1]、T(z)=t0+t1 z+t2 z²+t3 z³。
正規化は `B_local=R0[r,h]/(T(r))`、写像は

`A=h(t1+r t2+r²t3), B_coordinate=h(t2+r t3), C=h t3`。

元の局所化環は `R0+h B_local`。
全正規化環からは `r=-b2/t3, h=C/t3` でこの表示に移る。
逆に `b2=-r t3, b1=-r(t2+r t3)` で全行列成分を復元できる。
t0を消すとこの開部分の正規化は正則環になる。
導手はh B_local、元の環では(A,B_coordinate,C)。
一次座標を変えることでT≠0全体を覆う。
U=T=0は前項の全行列錐表示で扱われる。

U=0、Tが三単根を持つ点では、Xi8の全完成環は

`C[[s1,...,s7,u1,u2,u3]]/(u1u2,u1u3,u2u3)`。

三つの正則8次元形式枝がA7に沿って交わり、Hilbert–Samuel重複度3。
これは**被約定数交叉**の環と重複度であり、全Poisson局所環・L/Vの一般重複度ではない。

## 証明・再現・文献

主原稿 `sec:fivefold-constant-determinantal`、
`thm:fivefold-constant-determinantal-geometry`、`thm:fivefold-constant-global-normalization`、
`thm:fivefold-constant-normalization`、
`cor:fivefold-constant-three-branches` が証明の正本。

```sh
python scripts/verify_fivefold_constant_determinantal.py
```

`--write` で証明書を再生成する。SymPyを用い、Singularは不要。
四minor、三syzygy、全rank1写像、三積式とS多項式、導手の六積式、
非零三次式上の具体座標、三単根標本のideal一致をQ上で確認する。
整性・全正規化・導手・三単根領域の完成環は原稿の証明を併用する。
形式証明器の検証ではない。

既知のHilbert–Burch理論の入力は Winfried Bruns and Udo Vetter,
*Determinantal Rings*, Lecture Notes in Mathematics 1327, Springer-Verlag, 1988,
§16.F, pp.217–218（完全性判定と定理16.36）。
[著者公開本文](https://www.home.uni-osnabrueck.de/wbruns/brunsw/detrings.pdf) の
書誌と該当箇所を2026-12-08に確認した。
行列式理論そのものを本研究の新規結果とはしない。
L/Vの定数交叉との具体的同定・応用の包括的新規性は未確認。
