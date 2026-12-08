# F型の零定数共鳴点

2026-12-08 / v0.45

## 負共鳴の全結果

q=Π_F(0,−2) の全完成環を

`C[[s1,…,s13,x0,x1,x2,x3]]/(x0x2,x0x3,x1x3)`

と決定した。全接17・局所次元15・重複度3。被約Cohen–Macaulayで完全交叉ではなく、埋込随伴素なし。正確に三つの滑らかな十五次元形式枝があり、三素idealは `(x2,x3)`, `(x0,x3)`, `(x0,x1)`。二枝交叉の次元は順に14,14,13、三枝交叉は13。

証明は主原稿 `thm:fivefold-F-zero-negative-entire-local`。全二次障害と三つの実曲面の共有軸を用い、三曲面を同時に座標平面へ移す補題 `lem:fivefold-clean-chain-three-surfaces` とNakayamaにより全idealを得る。有限jetの安定性には依存しない。

実曲面は、既知負共鳴曲線 Γ(w) の次数一/零部分 L(w),K(w) を使い、

- A(u,v)=Π_F(u,−2+v)：F枝。
- B(u,w)=L(w)+uK(w)：E′枝。
- C(w,z)=L(w)+zQ2(w)+z²Q3(w)+z³Q4(w)：第三枝。

A(u,0)=B(u,0)、B(0,w)=C(w,0) が全Euler係数で恒等的に成り立つ。各分母は w²≠1 で可逆。Q2,Q3,Q4の表は主原稿と検証器を正本とする。

第三枝の標本 (w,z)=(1/2,1) は全接15・G/H軌道14/15である。明示したω保存行列gにより g* C(1/2,1)=(144/√13)V_can を全126 Euler係数で確認し、第三枝を既知V成分へ同定した。従って同点を通る大域成分も正確にF/E′/Vの三つであり、新しい大域成分として重ねて加算しない。安定化Lie型の一致だけによる帰属ではない。証明は `prop:fivefold-F-zero-third-is-V`、共役はQ(i,√2,√13)上の厳密計算である。

## 正共鳴の確定した有限次数障害

Π_F(0,−3/2) は全接18・H軌道13。検証器の五法基底では、二次初期式は

`x0x2, x0x3, x1x3, x3²+(3/2)x3x4, x0x4`。

四次までの全像消去から、それらのidealに属さない `x1x2x4²` が現れる。この同次idealの次元は2なので、十三軌道因子を戻した上界は15となり、既知F成分による下界と一致する。従って正共鳴u=0の全局所次元も15と確定した。二次式だけで全局所環を決める方法の具体的障害である。[正共鳴零点の全環](fivefold_f_positive_zero.md) では、五実曲面と平方零ribbonを共通sliceへ置き、全idealを(ac−bd,ad,ae,bd−bce,d²+de)と決定した。五枝はF/T*6/L′/L/F+、全環はCM・Gorenstein・重複度6、埋込素なし。上記の四次障害はこの五生成元の相殺から生じる。u≠0の三枝環への形式的代入で得た結果ではない。

## 再現と依存

- [検証器](../scripts/verify_fivefold_f_zero_resonance.py)
- [証明書](../certificates/fivefold_f_zero_resonance.json)
- [主原稿節](../papers/sections/fivefold-f-zero-resonance.tex)
- 既知曲線は [負共鳴成分検証器](../scripts/verify_fivefold_f_minus_component.py)。正側の有限像消去は既存E/F局所検証器の `minimal_jets` を再利用する。

`python scripts/verify_fivefold_f_zero_resonance.py` で証明書を照合する。Python、SymPy、python-flintを使う。全126Jacobi列、全H方向、三族の恒等式、共有軸、法微分、二次残余、第三族正則標本とV標準形への全Euler共役を厳密検証する。V標準形の入力は既存 `fivefold_one_stabilizers.json` で、SHA256を記録する。形式証明器は使用していない。三曲面認識と大域成分性には原稿の論理的証明を併用する。
