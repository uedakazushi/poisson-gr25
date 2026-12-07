# 新17次元成分の有理同型と一パラメータ表示

2026-12-07 / v0.26。
証明の正本は `papers/sections/fivefold-kernel-stabilizers.tex`、
`prop:fivefold-kernel-isotrivial-action` と `cor:fivefold-kernel-normal-family`。
本ノートは明示的な有理同型の構成を扱う。c*r*s≠0での全同型条件と全有限安定化群は
[全同型分類](fivefold_kernel_moduli.md)で決定した。境界と他の二つの新16次元成分の全有限群は未決である。

## 決定した有理同型

[新二成分のノート](fivefold_radical_direction.md) の17次元族を

`Ptilde(r,s,c)=P17((r-c)/2,(c-s)/2,c)`

と書く。`c*r*s!=0` 上で

\[
 J=\frac{(8c-r)(8c-s)}{rs}
\]

と置く。本ノートの有理作用はJの一致から同型を構成する。全H同型に対する
必要性は[全同型分類](fivefold_kernel_moduli.md)の基底二点復元と二元三次式不変量による。

`u!=0` に対し、分母が零でない範囲で

\[
 r_u=\frac{8cur}{8c+(u-1)r},\qquad
 s_u=\frac{8cs}{8cu+(1-u)s}
\]

を定める。`U(c)` は単位行列の第2行（添字零始まり）に
`U20=-1,U21=1,U23=2/c,U24=-2/c` を加えた行列とする。
行列

\[
 g_u=U(c)\operatorname{diag}(r_u/r,s_u/s,1,s_u/s,r_u/r)U(c)^{-1}
\]

は元の奇数次元交代形式をスカラー倍で保ち、Y5の実際の自己同型を定める。
全双ベクトルについて

\[
 g_u^*\widetilde P(r,s,c)=\widetilde P(r_u,s_u,c)
\]

が成立する。`J(r_u,s_u,c)=J(r,s,c)`。
一つの部分族だけに定義した形式座標変更ではなく、Y5の大域自己同型である。

## パラメータの正規化

開集合 `c*r*s*(8c-r)*(J+1)!=0` では `u=(8c-r)/r` と取れて、

\[
 (r_u,s_u,c)=\left(4c,\frac{8c}{J+1},c\right).
\]

従ってこの範囲で **同じ(J,c)を持つ元はG同型**。
全族の重み付き斉次性から、チャートの拡大 `d_t:x↦t*x` について

`Ptilde(tr,ts,tc)=t² d_t^* Ptilde(r,s,c)`

である。従ってH=G×Gmではcを1に正規化でき、**同じJならH同型**となる。
新17次元成分の稠密部分は、実際の一パラメータ族

\[
 P_{17}\left(\frac32,\frac{J-7}{2(J+1)},1\right)
\]

のH飽和で記述できる。Gでは同じ式をc倍した二パラメータ族を使う。
一般G/H軌道15/16と成分次元17に整合する。

c*r*s≠0全体では、[全同型分類](fivefold_kernel_moduli.md)によりH同型はJ一致、
G同型は(J,c⁴)一致が必要十分で、全G/H安定化群はμ3/S3となる。
J=−1は上の有理正規形の分母による除外値であり、同型分類では(2,12,1)を代表に使える。
c=0やrs=0の境界と、他の二つの新16次元成分の全有限群は残る。

## 証明の入力と再現

次のパラメータベクトル場を使う。

\[
 W=r(8c-r)\partial_r-s(8c-s)\partial_s.
\]

`D=diag(8c-r,s-8c,0,s-8c,8c-r)`、`B=U D U^-1` とすると

`dPtilde(W)=Lie_B(Ptilde)`

を全Euler係数で恒等的に確認できる。既存15 Lie基底の順で、非零係数は
添字8,9,10,11,12,13,14に対し

`r-8c, s-8c, 2(s-8c)/c, 2(r-8c)/c,
(16c-r-s)/2, -(16c-r-s)/2, (s-r)/10`。

射影スカラー行列の差はチャートベクトル場に寄与しない。
`8cu*d/du` を使うと(r_u,s_u)とg_uがこのLie方程式を満たし、u=1で初期値が一致する。
線形微分方程式の形式解の一意性から全有理恒等式を得る。
Jについては

\[
 -\frac{r^2s^2}{8}dJ
 =cs(8c-s)\,dr+cr(8c-r)\,ds+rs(r+s-16c)\,dc
\]

を直接確認できる。

```sh
python scripts/verify_fivefold_kernel_stabilizers.py
```

`--write` で証明書を再生成する。通常実行でも全126Euler方向、像88、軌道10、
法28からP17を有限消去で再構成し、全Jacobi恒等式、全パラメータでのLie恒等式、
有理行列微分方程式と初期条件、奇数次元交代形式の保存、正規化公式を照合する。
三つの有理パラメータ標本では全チャート多項式の引戻し恒等式も直接確認する。
標本だけから一般恒等式を推論せず、一般の証明は記載した有理ODEの一意性を使う。
必要な依存はSymPy、python-flintと本repoのEuler・Schouten実装。Singularは不要。
形式証明器による検証は行っていない。
